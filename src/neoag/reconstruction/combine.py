"""Union of neoepiscope and Isovar candidates, deduplicated with provenance.

The union is a candidate set, not a tool: no filtering beyond the requested
Isovar support floor and no change to either constructor.  Identity is the
scorer's key, (vid, peptide), so the union is exactly
neoepiscope(composite) U isovar(enhanced, support >= floor).

Provenance carried per pair (ported from the DNA-02 audit, 2026-12-03):

  source              both | neoepiscope | isovar
  vid                 the registered variant, through the universe VCF
  neo_*               transcript(s), gene(s), mutation type, VAF,
                      paired-normal (wild-type) epitope
  iso_*               supporting reads/fragments, number of protein sequences
                      that yield the peptide, transcript(s), gene(s), one
                      representative protein sequence with the mutated
                      interval, and the per-sequence flags
  rich_*              variant-level `run` columns.  These describe the
                      VARIANT and are copied to every peptide of that variant
                      only because they are explicitly named rich_*; nothing
                      per-sequence is claimed for them.
  haplotype           cis | trans | unphased | not_in_phased_pair, with the
                      partner variant, from the phase-sensitivity pairs and
                      the read-level phasing evidence.

Deduplication never drops provenance: two rows for the same (vid, peptide)
merge into one row whose source is ``both`` and whose neo_*/iso_* columns are
carried together.
"""

from __future__ import annotations

import collections
import csv
import json
import os

from . import isovar_kmers
from . import neoepiscope as neo_mod
from .universe import load_universe

COMBINED_FIELDS = [
    "vid", "chrom", "pos", "ref", "alt", "mutant_peptide", "k", "source",
    "haplotype", "haplotype_partner",
    "neo_tx", "neo_gene", "neo_mutation_type", "neo_vaf", "neo_paired_normal",
    "iso_n_reads", "iso_n_frags", "iso_n_sequences", "iso_tx", "iso_gene",
    "iso_protein_sequence", "iso_mutation_start", "iso_mutation_end",
    "iso_frameshift", "iso_ends_stop",
    "rich_alt_reads", "rich_ref_reads", "rich_other_reads",
    "rich_mismatches_before", "rich_mismatches_after",
    "rich_co_somatic", "rich_unexplained_edits",
    "rich_phased_from_reads", "rich_phased_in_sequence",
    "rich_passes_all_filters",
]

K_MHCI = set(range(8, 12))
K_MHCII = set(range(13, 26))


def load_haplotypes(universe, pairs_tsv, evidence_tsv):
    """vid -> (phase_call, partner_vid) for the phase-sensitivity pairs."""
    import csv as _csv
    from .haplotype import load_phase_calls
    calls = load_phase_calls(evidence_tsv)
    out = {}
    with open(pairs_tsv) as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            entry = calls.get((r["gene"], r["chrom"], int(r["pos_a"]),
                               int(r["pos_b"])))
            call = entry[0] if entry else "unknown"
            va = universe.vid_of(r["chrom"], int(r["pos_a"]), r["ref_a"],
                                 r["alt_a"])
            vb = universe.vid_of(r["chrom"], int(r["pos_b"]), r["ref_b"],
                                 r["alt_b"])
            if va:
                out[va] = (call, vb or "")
            if vb:
                out[vb] = (call, va or "")
    return out


def neo_candidates(composite_tsv, universe):
    """(vid, peptide) -> coordinates, from the composite arm."""
    got = {}
    with open(composite_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            vid = universe.vid_of(r["chrom"], int(r["pos"]), r["ref"], r["alt"])
            if vid is None:
                continue
            got.setdefault((vid, r["mutant_peptide"]),
                           {"chrom": r["chrom"], "pos": r["pos"],
                            "ref": r["ref"], "alt": r["alt"]})
    return got


def neo_details(arm_dirs, universe):
    """(vid, peptide) -> neoepiscope detail, from call_k*.tsv."""
    got = collections.defaultdict(lambda: {"tx": set(), "gene": set(),
                                           "mut": set(), "vaf": set(),
                                           "paired": set()})
    for root in arm_dirs:
        for row in neo_mod.collect_calls(root):
            pep = row["Neoepitope"]
            vid = universe.vid_of(row["Chromosome"], int(row["Pos"]),
                                  row["Ref"], row["Alt"])
            if vid is None:
                continue
            d = got[(vid, pep)]
            d["tx"].update(row.get("Transcript_ID", "").split(";"))
            d["gene"].update(row.get("Gene_name", "").split(";"))
            d["mut"].add(row.get("Mutation_type", ""))
            d["vaf"].add(row.get("VAF", ""))
            d["paired"].add(row.get("Paired_normal_epitope", ""))
    return got


def iso_rows(parquet_rows, min_reads, universe):
    """(vid, peptide) -> Isovar provenance, from protein-sequence rows."""
    got = {}
    by_vid = collections.defaultdict(list)
    for r in parquet_rows:
        by_vid[f"{r['chr']}_{r['pos']}_{r['ref']}_{r['alt']}"].append(r)
    for vid, rows in by_vid.items():
        for r in rows:
            seq = (r.get("amino_acids") or "").strip()
            if not seq:
                continue
            try:
                anchor = int(float(r["mutation_start_idx"]))
                end = int(float(r["mutation_end_idx"]))
                sup = int(float(r.get("num_supporting_reads") or 0))
            except (TypeError, ValueError):
                continue
            if not isovar_kmers.truthy(r.get("contains_mutation")) \
                    or not 0 <= anchor < len(seq):
                continue
            if sup < min_reads:
                continue
            for k in K_MHCI | K_MHCII:
                for i in range(max(0, anchor - k + 1),
                               min(anchor, len(seq) - k) + 1):
                    pep = seq[i:i + k]
                    if len(pep) != k or "X" in pep or "*" in pep:
                        continue
                    d = got.setdefault((vid, pep), {
                        "reads": 0, "frags": 0, "nseq": 0, "seqs": set(),
                        "tx": set(), "gene": set(), "example": None,
                        "frameshift": set(), "stop": set()})
                    d["reads"] = max(d["reads"], sup)
                    d["frags"] = max(d["frags"], int(float(
                        r.get("num_supporting_fragments") or 0)))
                    d["nseq"] += 1
                    d["seqs"].add(seq)
                    d["tx"].update(x for x in (r.get("transcript_ids") or "").split(";") if x)
                    d["gene"].update(x for x in (r.get("gene_names") or "").split(";") if x)
                    d["frameshift"].add(r.get("frameshift", ""))
                    d["stop"].add(r.get("ends_with_stop_codon", ""))
                    if d["example"] is None:
                        d["example"] = (seq, anchor, end)
    return got


def build_combined(*, universe_vcf, composite_tsv, neoepiscope_dirs,
                   isovar_csv, scope="mhci", min_reads=3,
                   isovar_run_csv=None, pairs_tsv=None, evidence_tsv=None,
                   out_tsv=None):
    """Union + dedup; returns (rows, summary)."""
    ks = K_MHCI if scope == "mhci" else K_MHCII
    universe = load_universe(universe_vcf)
    hap = load_haplotypes(universe, pairs_tsv, evidence_tsv) if pairs_tsv \
        else {}

    neo = neo_candidates(composite_tsv, universe)
    detail = neo_details(neoepiscope_dirs, universe)
    with open(isovar_csv) as fh:
        iso = iso_rows(csv.DictReader(fh), min_reads, universe)
    rich = {}
    if isovar_run_csv and os.path.exists(isovar_run_csv):
        with open(isovar_run_csv) as fh:
            for r in csv.DictReader(fh):
                vid = f"{r['chr']}_{r['pos']}_{r['ref']}_{r['alt']}"
                rich[vid] = r

    keys = set(neo) | set(iso)
    rows = []
    for (vid, pep) in keys:
        if len(pep) not in ks:
            continue
        src = "both" if (vid, pep) in neo and (vid, pep) in iso else \
              "neoepiscope" if (vid, pep) in neo else "isovar"
        n = detail.get((vid, pep)) or {}
        i = iso.get((vid, pep)) or {}
        r = rich.get(vid) or {}
        if (vid, pep) in neo:
            chrom = str(neo[(vid, pep)]["chrom"])
            pos = neo[(vid, pep)]["pos"]
            rf = neo[(vid, pep)]["ref"]
            al = neo[(vid, pep)]["alt"]
        else:
            parts = vid.split("_")
            chrom, pos, rf, al = parts[0], parts[1], parts[2], parts[3]
        ex = i.get("example") or (None, None, None)
        rows.append({
            "vid": vid, "chrom": chrom, "pos": pos, "ref": rf, "alt": al,
            "mutant_peptide": pep, "k": len(pep), "source": src,
            "haplotype": hap.get(vid, ("not_in_phased_pair", ""))[0],
            "haplotype_partner": hap.get(vid, ("", ""))[1],
            "neo_tx": ";".join(sorted(n.get("tx", []))),
            "neo_gene": ";".join(sorted(n.get("gene", []))),
            "neo_mutation_type": ";".join(sorted(n.get("mut", []))),
            "neo_vaf": ";".join(sorted(n.get("vaf", []))),
            "neo_paired_normal": ";".join(sorted(n.get("paired", []))),
            "iso_n_reads": i.get("reads", ""),
            "iso_n_frags": i.get("frags", ""),
            "iso_n_sequences": i.get("nseq", ""),
            "iso_tx": ";".join(sorted(i.get("tx", []))),
            "iso_gene": ";".join(sorted(i.get("gene", []))),
            "iso_protein_sequence": ex[0] or "",
            "iso_mutation_start": ex[1] if ex[1] is not None else "",
            "iso_mutation_end": ex[2] if ex[2] is not None else "",
            "iso_frameshift": ";".join(sorted(i.get("frameshift", []))),
            "iso_ends_stop": ";".join(sorted(i.get("stop", []))),
            "rich_alt_reads": r.get("num_alt_reads", ""),
            "rich_ref_reads": r.get("num_ref_reads", ""),
            "rich_other_reads": r.get("num_other_reads", ""),
            "rich_mismatches_before": r.get(
                "num_cdna_mismatches_before_variant_in_top_protein_sequence", ""),
            "rich_mismatches_after": r.get(
                "num_cdna_mismatches_after_variant_in_top_protein_sequence", ""),
            "rich_co_somatic": r.get(
                "num_co_somatic_variants_in_top_protein_sequence", ""),
            "rich_unexplained_edits": r.get(
                "num_unexplained_edits_in_top_protein_sequence", ""),
            "rich_phased_from_reads": r.get("num_phased_variants_from_reads", ""),
            "rich_phased_in_sequence": r.get(
                "num_phased_variants_in_protein_sequence", ""),
            "rich_passes_all_filters": r.get("passes_all_filters", ""),
        })
    rows.sort(key=lambda x: (x["vid"], len(x["mutant_peptide"]),
                             x["mutant_peptide"]))
    if out_tsv:
        with open(out_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COMBINED_FIELDS, delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    c = collections.Counter(r["source"] for r in rows)
    summary = {"rows": len(rows), "sources": dict(c),
               "variants": len({r["vid"] for r in rows}),
               "scope": scope, "min_reads": min_reads,
               "out": str(out_tsv) if out_tsv else ""}
    return rows, summary


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--universe-vcf", required=True)
    ap.add_argument("--composite-tsv", required=True)
    ap.add_argument("--neoepiscope-dir", action="append", default=[],
                    help="neoepiscope arm output dir (repeat for phased+control)")
    ap.add_argument("--isovar-csv", required=True)
    ap.add_argument("--isovar-run-csv", default=None)
    ap.add_argument("--pairs-tsv", default=None)
    ap.add_argument("--phase-evidence-tsv", default=None)
    ap.add_argument("--scope", choices=("mhci", "mhcii"), default="mhci")
    ap.add_argument("--min-reads", type=int, default=3)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rows, s = build_combined(
        universe_vcf=a.universe_vcf, composite_tsv=a.composite_tsv,
        neoepiscope_dirs=a.neoepiscope_dir, isovar_csv=a.isovar_csv,
        scope=a.scope, min_reads=a.min_reads,
        isovar_run_csv=a.isovar_run_csv, pairs_tsv=a.pairs_tsv,
        evidence_tsv=a.phase_evidence_tsv, out_tsv=a.out)
    print(json.dumps(s, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
