#!/usr/bin/env python3
"""A/B comparison: allele-level RNA evidence (arm A) vs isoform-specific (arm B).

The scientific question is narrow: when a mutant read comes from one isoform,
should the peptides of the other isoform be credited with it?  Arm A keeps the
deployed behaviour (one count per genomic allele, inherited by every
transcript).  Arm B uses scripts/rna_isoform_evidence_pysam.py, which restricts
the counts to reads whose splice chain is compatible with the peptide's own
transcript.

Nothing about the decision machinery is re-implemented or re-tuned:

  * the RNA state comes from neoag.evidence_states.derive_rna_support, the
    production ladder, with thresholds from the production ranking profile;
  * the downstream verdict comes from neoag.evidence_consensus._normalized_row,
    the function that builds every production ranking row (its caps, grades,
    hard failures and action).  Both arms call it with the same peptide row;
    only the rna_* fields differ.

So a grade or cap difference below is a production-path difference, not this
script's opinion.

Inputs
  --peptides       NeoAG peptide table (needs chrom/pos/ref/alt/transcript_id;
                   transcript version suffixes are optional)
  --isoform-counts arm B counts from scripts/rna_isoform_evidence_pysam.py
  --allele-counts  arm A counts from scripts/rna_allele_counts_pysam.py
                   (optional: without it, the peptide table's own rna_* columns
                   are arm A, which is what the Exp1 join used)
  --rules          production ranking TOML
  --reads          optional arm B --reads-tsv, for read-level assignment counts
  --outdir         output directory

Outputs
  per_peptide_ab.tsv        one row per peptide, both arms side by side
  variant_transcript_ab.tsv one row per (variant, transcript) locus
  ab_summary.json           counts, transition matrix, cost, read classes
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from neoag.evidence_states import derive_rna_support  # noqa: E402
from neoag.evidence_consensus import _normalized_row  # noqa: E402

RNA_CAP = "CAP_RNA_"


def bare(tx: str) -> str:
    return (tx or "").split(".")[0]


def load_rules(path: Path) -> dict:
    try:
        import tomllib
    except ModuleNotFoundError:  # pragma: no cover - py3.10
        import tomli as tomllib  # type: ignore
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def vkey(row: dict) -> tuple:
    return (row["chrom"], str(row["pos"]), row["ref"], row["alt"])


def arm_a_count_row(row: dict) -> dict:
    """Counter row -> the mapping derive_rna_support reads."""
    return {
        "rna_alt_reads": row.get("rna_alt_reads", ""),
        "rna_ref_reads": row.get("rna_ref_reads", ""),
        "rna_depth": row.get("rna_depth", ""),
        "rna_vaf": row.get("rna_vaf", ""),
        "rna_count_status": row.get("count_status", ""),
    }


def arm_b_count_row(row: dict) -> dict:
    """Isoform row -> the same mapping, restricted to one transcript.

    tx_error carries TRANSCRIPT_NO_COVERAGE; it is passed through verbatim so
    the ladder's depth<=0 branch decides, rather than this script inventing a
    state.
    """
    status = row.get("tx_error") or row.get("count_status", "")
    return {
        "rna_alt_reads": row.get("rna_alt_reads_tx", ""),
        "rna_ref_reads": row.get("rna_ref_reads_tx", ""),
        "rna_depth": row.get("rna_depth_tx", ""),
        "rna_vaf": row.get("rna_vaf_tx", ""),
        "rna_count_status": status,
    }


def rna_caps(row: dict) -> set[str]:
    reasons = str(row.get("evidence_grade_cap_reasons", ""))
    return {c for c in reasons.split(",") if c.startswith(RNA_CAP)}


def with_rna(peptide: dict, counts: dict) -> dict:
    out = {k: str(v) for k, v in peptide.items()}
    out.update({k: str(v) for k, v in counts.items()})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peptides", required=True, type=Path)
    ap.add_argument("--isoform-counts", required=True, type=Path)
    ap.add_argument("--allele-counts", type=Path)
    ap.add_argument("--rules", required=True, type=Path)
    ap.add_argument("--reads", type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--limit", type=int, default=0, help="debug: first N peptides")
    a = ap.parse_args(argv)

    started = time.time()
    rules = load_rules(a.rules)
    thresholds = dict(rules.get("rna", {}))

    peptides = read_tsv(a.peptides)
    if a.limit:
        peptides = peptides[:a.limit]

    iso: dict[tuple, dict] = {}
    for r in read_tsv(a.isoform_counts):
        iso[(r["chrom"], str(r["pos"]), r["ref"], r["alt"], bare(r["transcript"]))] = r
    iso_variants = {(k[0], k[1], k[2], k[3]) for k in iso}

    allele: dict[tuple, dict] = {}
    allele_source = "peptide_row_rna_fields"
    if a.allele_counts:
        allele_source = str(a.allele_counts)
        for r in read_tsv(a.allele_counts):
            allele[vkey(r)] = r

    n_tx_exonic: dict[tuple, int] = {}
    for r in iso.values():
        try:
            n_tx_exonic[(r["chrom"], str(r["pos"]), r["ref"], r["alt"])] = int(r["n_tx_exonic_at_anchor"])
        except (KeyError, ValueError):
            pass

    per_peptide: list[dict] = []
    vt_rows: dict[tuple, dict] = {}
    transitions: Counter = Counter()
    grade_moves: Counter = Counter()
    b_status: Counter = Counter()
    caps_added: Counter = Counter()
    caps_removed: Counter = Counter()

    for i, p in enumerate(peptides, 1):
        key = vkey(p)
        tx = bare(p.get("transcript_id", ""))

        a_counts = arm_a_count_row(allele[key]) if key in allele else arm_a_count_row(p)
        a_state = derive_rna_support(a_counts, rules)

        b_row = iso.get(key + (tx,))
        if b_row is not None:
            b_counts, status = arm_b_count_row(b_row), "OK"
        elif key not in iso_variants:
            b_counts, status = None, "ARM_B_NO_VARIANT"
        else:
            b_counts, status = None, "ARM_B_TX_NOT_EXONIC"
        b_state = (derive_rna_support(b_counts, rules) if b_counts is not None
                   else {"state": "RNA_UNASSESSED", "grade": 1, "assessed": False,
                         "reason_code": status, "reason": status})
        b_status[status] += 1

        # Only a measured arm-B candidate can count as a change; TX_NOT_EXONIC
        # and NO_VARIANT are "arm B did not measure this peptide", never a zero
        # masquerading as a downgrade.
        measured = status == "OK"

        # downstream: identical peptide row, only the RNA fields differ
        src_a = with_rna(p, a_counts)
        src_b = with_rna(p, b_counts if b_counts is not None
                         else {"rna_alt_reads": "", "rna_depth": "", "rna_vaf": "",
                               "rna_count_status": status})
        row_a, _ = _normalized_row(src_a, rules, i)
        row_b, _ = _normalized_row(src_b, rules, i)

        a_caps, b_caps = rna_caps(row_a), rna_caps(row_b)
        for c in b_caps - a_caps:
            caps_added[c] += 1
        for c in a_caps - b_caps:
            caps_removed[c] += 1
        transitions[f"{a_state['state']} -> "
                    + (b_state["state"] if measured else status)] += 1
        ga, gb = row_a.get("evidence_grade", ""), row_b.get("evidence_grade", "")
        if ga == gb:
            grade_moves["same"] += 1
        else:
            grade_moves["worse" if gb > ga else "better"] += 1

        per_peptide.append({
            "peptide_id": p.get("peptide_id", ""),
            "gene": p.get("gene", ""),
            "transcript_id": tx,
            "variant_key": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
            "arm_b_status": status,
            "a_state": a_state["state"],
            "a_rna_grade": a_state.get("grade", ""),
            "b_state": b_state["state"],
            "b_rna_grade": b_state.get("grade", ""),
            "state_changed": "yes" if a_state["state"] != b_state["state"] else "no",
            "a_alt": a_counts.get("rna_alt_reads", ""),
            "a_depth": a_counts.get("rna_depth", ""),
            "b_alt": (b_counts or {}).get("rna_alt_reads", ""),
            "b_depth": (b_counts or {}).get("rna_depth", ""),
            "a_final_grade": ga,
            "b_final_grade": gb,
            "grade_changed": "no" if ga == gb else ("worse" if gb > ga else "better"),
            "rna_caps_a": ";".join(sorted(a_caps)),
            "rna_caps_b": ";".join(sorted(b_caps)),
        })
        vt_rows.setdefault(key + (tx,), {
            "chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
            "transcript": tx, "arm_b_status": status,
            "a_state": a_state["state"], "b_state": b_state["state"],
            "a_alt": a_counts.get("rna_alt_reads", ""),
            "a_depth": a_counts.get("rna_depth", ""),
            "b_alt": (b_counts or {}).get("rna_alt_reads", ""),
            "b_depth": (b_counts or {}).get("rna_depth", ""),
            "n_tx_exonic_at_anchor": n_tx_exonic.get(key, ""),
        })

    read_level = {}
    if a.reads:
        reads = read_tsv(a.reads)
        alts = [r for r in reads if r.get("allele") == "ALT"]
        uni = [r for r in alts if r.get("assignment") == "unique"]
        read_level = {
            "alt_reads": len(alts),
            "unique": len(uni),
            "unique_with_junction": sum(1 for r in uni
                                        if int(r.get("n_junctions") or r.get("n_gaps") or 0) >= 1),
            "unique_without_junction": sum(1 for r in uni
                                           if int(r.get("n_junctions") or r.get("n_gaps") or 0) == 0),
            "multi_isoform": sum(1 for r in alts if r.get("assignment") == "multi_isoform"),
            "unassignable": sum(1 for r in alts if r.get("assignment") == "unassignable"),
            # arm A credits each mutant read to every transcript exonic at the
            # anchor; arm B to exactly one when the read is uniquely assignable.
            "arm_a_credits_per_unique_read": sorted(
                {n_tx_exonic.get((r["chrom"], str(r["pos"]), r["ref"], r["alt"]), "")
                 for r in uni}),
        }

    a.outdir.mkdir(parents=True, exist_ok=True)
    for name, rows in (("per_peptide_ab.tsv", per_peptide),
                       ("variant_transcript_ab.tsv", list(vt_rows.values()))):
        if rows:
            with open(a.outdir / name, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                                   lineterminator="\n")
                w.writeheader()
                w.writerows(rows)

    summary = {
        "arm_a_source": allele_source,
        "rules": str(a.rules),
        "rna_thresholds": thresholds,
        "peptides": len(per_peptide),
        "distinct_variants": len({r["variant_key"] for r in per_peptide}),
        "distinct_transcripts": len({r["transcript_id"] for r in per_peptide}),
        "arm_b_status": dict(b_status),
        "state_transitions": dict(transitions),
        "state_changed_peptides": sum(1 for r in per_peptide if r["state_changed"] == "yes"),
        "supported_withdrawn": sum(1 for r in per_peptide
                                   if r["a_state"] == "RNA_CONFIRMED"
                                   and r["b_state"] != "RNA_CONFIRMED"
                                   and r["arm_b_status"] == "OK"),
        "supported_gained": sum(1 for r in per_peptide
                                if r["b_state"] == "RNA_CONFIRMED"
                                and r["a_state"] != "RNA_CONFIRMED"
                                and r["arm_b_status"] == "OK"),
        "final_grade_moves": dict(grade_moves),
        "rna_caps_added": dict(caps_added),
        "rna_caps_removed": dict(caps_removed),
        "read_level": read_level,
        "runtime_s": round(time.time() - started, 1),
        "rows_per_s": round(len(per_peptide) / max(time.time() - started, 1e-9), 1),
    }
    (a.outdir / "ab_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
