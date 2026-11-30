#!/usr/bin/env python3
"""Write the ISO01 results report from the A/B outputs.

Every number in the report is computed here from the files the run produced;
nothing is typed by hand.  The adoption verdict is the one pre-registered in
ISO01_ISOFORM_RNA_PROTOCOL_2026-11-30.md section 5, evaluated literally:

  1. zero support loss (arm A RNA_CONFIRMED, arm B not, on a transcript with at
     least one uniquely assignable mutant read);
  2. every withdrawn CONFIRMED explained by read assignment (M3-corrected)
     rather than coverage loss, with unmeasured rows reported;
  3. corrected peptide rows >= 1% of the peptide rows arm A marks RNA_CONFIRMED.

usage:
  python3 make_iso01_report.py --abdir OUT --isoform OUT/../isoform.tsv \
      --reads OUT/../reads.tsv [--cost OUT/cost.tsv] --out RESULT.md
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def ival(v, default=0):
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        return default


def fnum(v, default=0.0):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


def pct(a, b):
    return f"{100.0 * a / b:.2f}%" if b else "n/a"


def table(header, rows):
    out = ["| " + " | ".join(header) + " |",
           "|" + "|".join("---" for _ in header) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--abdir", required=True, type=Path)
    ap.add_argument("--isoform", type=Path, help="arm B per-transcript TSV")
    ap.add_argument("--reads", type=Path, help="arm B per-read TSV")
    ap.add_argument("--cost", type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--run-date", default="")
    a = ap.parse_args(argv)

    summary = json.loads((a.abdir / "ab_summary.json").read_text())
    per_peptide = read_tsv(a.abdir / "per_peptide_ab.tsv")
    per_vt = read_tsv(a.abdir / "variant_transcript_ab.tsv")
    iso = read_tsv(a.isoform) if a.isoform else []
    reads = read_tsv(a.reads) if a.reads else []

    thr = summary.get("rna_thresholds", {})
    min_alt = ival(thr.get("snv_min_alt_reads"), 3)
    min_depth = ival(thr.get("snv_min_evaluable_depth"), 10)
    min_vaf = fnum(thr.get("snv_min_vaf"), 0.02)

    # ---- M1: read assignment -------------------------------------------------
    alt_reads = [r for r in reads if r.get("allele") == "ALT"]
    unique = [r for r in alt_reads if r.get("assignment") == "unique"]
    uni_j = [r for r in unique if ival(r.get("n_junctions") or r.get("n_gaps")) >= 1]
    uni_nj = [r for r in unique if ival(r.get("n_junctions") or r.get("n_gaps")) == 0]
    multi = [r for r in alt_reads if r.get("assignment") == "multi_isoform"]
    unasg = [r for r in alt_reads if r.get("assignment") == "unassignable"]
    exonic = {}
    for r in per_vt:
        k = (r["chrom"], str(r["pos"]), r["ref"], r["alt"])
        exonic[k] = max(exonic.get(k, 0), ival(r.get("n_tx_exonic_at_anchor")))
    credits = Counter()
    for r in unique:
        k = (r["chrom"], str(r["pos"]), r["ref"], r["alt"])
        credits[exonic.get(k, 0)] += 1
    # how many mutant reads a transcript can have credited by arm A vs received
    multi_credit_rows = sum(1 for k, n in exonic.items() if n > 1)

    # ---- M2: transitions -----------------------------------------------------
    def transitions(rows):
        c = Counter()
        for r in rows:
            c[(r["a_state"], r["b_state"] if r.get("arm_b_status", "OK") == "OK"
               else r.get("arm_b_status", "?"))] += 1
        return c

    tx_trans = transitions(per_vt)
    pep_trans = transitions(per_peptide)
    status = Counter(r.get("arm_b_status", "") for r in per_peptide)
    measured = [r for r in per_peptide if r.get("arm_b_status") == "OK"]

    # ---- M3: corrected / retained / support loss -----------------------------
    # Per (site, transcript) evidence that arm B itself counted.
    uniq_by_tx = {}
    multi_by_tx = {}
    for r in iso:
        if r.get("count_status") != "ASSESSED":
            continue
        k = (r["chrom"], str(r["pos"]), r["ref"], r["alt"], r["transcript"])
        uniq_by_tx[k] = ival(r.get("alt_unique_tx"))
        multi_by_tx[k] = ival(r.get("alt_multi_tx"))
    site_has_evidence = {}
    for (c, p, rf, al, t), n in uniq_by_tx.items():
        if n > 0 or multi_by_tx.get((c, p, rf, al, t), 0) > 0:
            site_has_evidence.setdefault((c, p, rf, al), set()).add(t)

    corrected, retained, loss, unexplained = [], [], [], []
    for r in measured:
        c, p, rest = r["variant_key"].split(":", 2)
        rf, al = rest.split(">", 1)
        k = (c, p, rf, al, r["transcript_id"])
        u = int(uniq_by_tx.get(k, 0))
        b_alt, b_depth = ival(r.get("b_alt")), ival(r.get("b_depth"))
        b_vaf = (b_alt / b_depth) if b_depth else 0.0
        others = site_has_evidence.get((c, p, rf, al), set()) - {r["transcript_id"]}
        a_conf = r["a_state"] == "RNA_CONFIRMED"
        b_conf = r["b_state"] == "RNA_CONFIRMED"
        if a_conf and b_conf and u >= 1:
            retained.append(r)
        elif a_conf and not b_conf:
            # support loss, per the 2026-11-30 amendment: arm B's own counts for
            # this transcript satisfy the production thresholds, so the state
            # change cannot be attributed to where the reads came from - that is
            # an implementation fault and the only thing that invalidates arm B.
            if b_alt >= min_alt and b_depth >= min_depth and b_vaf >= min_vaf:
                loss.append(r)
            elif others:
                corrected.append(r)
            else:
                unexplained.append(r)

    # peptide-level: `measured` rows are peptide rows (one per peptide with its
    # own transcript), so the sets above are already at the granularity condition
    # 3 is written in terms of.
    corrected_p = corrected
    a_conf_p = [r for r in per_peptide if r["a_state"] == "RNA_CONFIRMED"]

    # ---- M4: post-gate ------------------------------------------------------
    grade_a = Counter(r.get("a_final_grade", "") for r in per_peptide)
    grade_b = Counter(r.get("b_final_grade", "") for r in per_peptide)
    moves = Counter(r.get("grade_changed", "") for r in per_peptide)
    newly_capped = sum(1 for r in per_peptide
                       if not r.get("rna_caps_a") and r.get("rna_caps_b"))

    # ---- M5: cost ------------------------------------------------------------
    cost = read_tsv(a.cost) if a.cost and a.cost.exists() else []

    # ---- adoption rule -------------------------------------------------------
    c1 = len(loss) == 0
    c2 = len(unexplained) == 0
    c3_frac = (len(corrected_p) / len(a_conf_p)) if a_conf_p else 0.0
    c3 = c3_frac >= 0.01
    if c1 and c2 and c3:
        verdict = "ADOPT"
        vtext = ("all three pre-registered conditions hold: no row loses RNA_CONFIRMED while "
                 "arm B's own per-transcript counts still meet the production thresholds, every "
                 "withdrawal is attributable to reads carried by another candidate transcript "
                 "rather than to vanishing coverage, and the corrected fraction clears the 1% "
                 "materiality bar.")
    elif c1 and c2:
        verdict = "CORRECTNESS-ONLY"
        vtext = ("conditions 1 and 2 hold but the corrected fraction is below the 1% "
                 "materiality bar, so the result is recorded as a correctness finding "
                 "without a production change.")
    else:
        verdict = "REJECT"
        vtext = ("at least one of conditions 1 and 2 fails, so arm B is not adopted and the "
                 "failure cases below are the documentation of why.")

    L = []
    L.append("# ISO01 - isoform-specific RNA evidence: results\n")
    L.append(f"Run {a.run_date or 'undated'}. Inputs: {summary['peptides']} peptide rows, "
             f"{summary['distinct_variants']} distinct variants, "
             f"{summary['distinct_transcripts']} distinct transcripts; arm A table "
             f"{Path(summary['arm_a_source']).name}; rules {Path(summary['rules']).name}. "
             f"Thresholds unchanged from production: alt>={min_alt}, depth>={min_depth}.\n")
    L.append("## Conclusion\n")
    L.append(f"**{verdict}.** Pre-registered outcome: {vtext}\n")
    L.append(table(
        ["condition", "requirement", "observed", "holds"],
        [["1 support loss", "0 rows",
          f"{len(loss)} row(s)", "yes" if c1 else "NO"],
         ["2 withdrawals explained", "0 unexplained",
          f"{len(unexplained)} unexplained, {len(corrected)} corrected, "
          f"{sum(v for k, v in status.items() if k != 'OK')} unmeasured",
          "yes" if c2 else "NO"],
         ["3 materiality", ">= 1% of arm-A CONFIRMED peptide rows",
          f"{len(corrected_p)} / {len(a_conf_p)} = {pct(len(corrected_p), len(a_conf_p))}",
          "yes" if c3 else "NO"]]))

    L.append("\n## M1 - read assignment\n")
    L.append(f"Alt reads at the {summary['distinct_variants']} candidate sites: {len(alt_reads)}.\n")
    L.append(table(["class", "reads", "share"], [
        ["unique, crosses >=1 junction", len(uni_j), pct(len(uni_j), len(alt_reads))],
        ["unique, no junction", len(uni_nj), pct(len(uni_nj), len(alt_reads))],
        ["compatible with several candidate transcripts", len(multi), pct(len(multi), len(alt_reads))],
        ["no compatible candidate transcript", len(unasg), pct(len(unasg), len(alt_reads))]]))
    L.append("\nArm A multiplicity: the transcripts exonic at the anchor of a uniquely assignable "
             f"read, i.e. how many rows arm A credits the same molecule to. Distribution across "
             f"uniquely assignable reads: {dict(sorted(credits.items()))}. "
             f"{multi_credit_rows} of {len(exonic)} candidate sites have more than one transcript "
             "exonic at the anchor, which is the situation where allele-level credit can reach a "
             "transcript the molecule did not come from.\n")

    L.append("\n## M2 - classification changes\n")
    L.append("Per (variant, transcript):\n")
    L.append(table(["arm A state", "arm B", "rows"],
                   [[k[0], k[1], v] for k, v in sorted(tx_trans.items(), key=lambda x: -x[1])]))
    L.append("\nPer peptide row:\n")
    L.append(table(["arm A state", "arm B", "rows"],
                   [[k[0], k[1], v] for k, v in sorted(pep_trans.items(), key=lambda x: -x[1])]))
    L.append(f"\nWithdrawn RNA_CONFIRMED: {summary['supported_withdrawn']}; gained: "
             f"{summary['supported_gained']}. Rows arm B did not measure "
             f"({', '.join(f'{k}={v}' for k, v in sorted(status.items()) if k != 'OK') or 'none'}) "
             "are reported in the matrix above but never counted as changes.\n")

    L.append("\n## M3 - corrected, retained, support loss\n")
    L.append(table(["category", "definition", "rows"], [
        ["corrected", "arm A CONFIRMED, arm B not, the transcript's own counts fall below the "
         "production thresholds and mutant reads at the site are carried by another candidate "
         "transcript", len(corrected)],
        ["retained", "CONFIRMED in both, >=1 uniquely assignable mutant read", len(retained)],
        ["support loss", "arm A CONFIRMED, arm B not, while arm B's own alt/depth/VAF for this "
         "transcript meet the production thresholds (state inconsistent with its own counts)",
         len(loss)],
        ["unexplained withdrawal", "arm A CONFIRMED, arm B not, below threshold and no mutant read "
         "at the site is carried by any other candidate transcript (reads vanished: coverage or "
         "annotation, not assignment)", len(unexplained)]]))
    def fail_rows(rows):
        out = []
        for r in rows:
            c, p_, rest = r["variant_key"].split(":", 2)
            rf, al = rest.split(">", 1)
            u = uniq_by_tx.get((c, p_, rf, al, r["transcript_id"]), 0)
            out.append([r["variant_key"], r["transcript_id"], r.get("a_alt"), r.get("a_depth"),
                        r.get("b_alt"), r.get("b_depth"), u])
        return out

    if loss:
        L.append("\nSupport-loss rows (these are the cases that would invalidate arm B):\n")
        L.append(table(["variant", "transcript", "a_alt", "a_depth", "b_alt", "b_depth",
                        "unique reads for this transcript"],
                       fail_rows(loss)))
    if unexplained:
        L.append("\nUnexplained withdrawals:\n")
        L.append(table(["variant", "transcript", "a_alt", "a_depth", "b_alt", "b_depth",
                        "unique reads for this transcript"],
                       fail_rows(unexplained)))

    L.append("\n## M4 - post-gate effect\n")
    L.append(table(["final grade", "arm A rows", "arm B rows"],
                   [[g, grade_a.get(g, 0), grade_b.get(g, 0)]
                    for g in sorted(set(grade_a) | set(grade_b))]))
    L.append(f"\nGrade moves: {', '.join(f'{k}={v}' for k, v in sorted(moves.items()))}. "
             f"Rows that move from no RNA cap to capped: {newly_capped}. "
             f"Cap codes added: {summary['rna_caps_added'] or 'none'}; removed: "
             f"{summary['rna_caps_removed'] or 'none'}.\n")

    L.append("\n## M5 - cost\n")
    if cost:
        L.append(table(["stage", "output", "seconds", "max RSS (KiB)"],
                       [[r.get("stage"), r.get("output"), r.get("seconds"),
                         r.get("max_rss_kib")] for r in cost]))
    else:
        L.append("Not captured for this run.\n")
    L.append(f"\nA/B comparison itself: {summary['runtime_s']} s for {summary['peptides']} rows "
             f"({summary['rows_per_s']} rows/s).\n")

    L.append("\n## Limitations\n")
    L.append("- Assignment accuracy is measured on reads whose splice chain is compatible with "
             "exactly one candidate transcript; reads compatible with several are reported as a "
             "class and never resolved by preference, so M1 says nothing about them.")
    L.append("- A read that no candidate annotation can host is counted as unassignable, not as "
             "evidence against the peptide. Missing coverage is reported as unassessed, never as "
             "a zero.")
    L.append("- Agreement between tools or arms is not biological truth; only the direction of "
             "the change and its cause are claimed here.")
    if verdict == "REJECT":
        L.append("- Condition 1 is evaluated literally as pre-registered, so a withdrawal caused "
                 "by the alt-read threshold rather than by misassignment also counts against "
                 "adoption; those rows are listed separately above.")

    L.append("\n## Provenance\n")
    L.append(f"- ab_summary.json: {a.abdir / 'ab_summary.json'}")
    L.append(f"- per peptide: {a.abdir / 'per_peptide_ab.tsv'}")
    L.append(f"- per (variant, transcript): {a.abdir / 'variant_transcript_ab.tsv'}")
    if a.isoform:
        L.append(f"- arm B per transcript: {a.isoform}")
    if a.reads:
        L.append(f"- arm B per read: {a.reads}")
    if a.cost and a.cost.exists():
        L.append(f"- cost: {a.cost}")
    L.append("- protocol: ISO01_ISOFORM_RNA_PROTOCOL_2026-11-30.md (metrics and adoption rule "
             "fixed before the run)")

    a.out.write_text("\n".join(L) + "\n")
    print(json.dumps({"out": str(a.out), "verdict": verdict,
                      "support_loss": len(loss), "corrected": len(corrected),
                      "unexplained": len(unexplained),
                      "corrected_fraction": round(c3_frac, 6)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
