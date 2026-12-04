"""Combined DNA-02 candidate rows -> NeoAG raw_events / raw_peptides.

The reconstruction writes rows that carry the same peptide identity and the
same WT/ambiguity vocabulary as the original constructor's output, so
downstream scoring and reporting consume them unchanged.  Anything that
cannot be derived is a typed blank, never an implied value.

What is derived and what is marked unavailable:

  WT peptide          RNA evidence module's REF translation when exactly one
                      REF k-mer agrees across encoding transcripts
                      (``DERIVED_FROM_RNA``); else neoepiscope's paired-normal
                      epitope when it is single-valued (``DERIVED_FROM_PAIRED_NORMAL``);
                      else blank + ``WT_UNAVAILABLE``.
  mutation position   first differing residue against the derived WT (1-based),
                      only when that WT is available.
  multi_aa_flag       from allele shape: ``single_aa`` (1:1), ``multi_aa_substitution``
                      (n:n, n>1), ``frameshift`` (length change not a multiple
                      of 3), ``inframe_multi`` (other length changes).  This
                      is derived from the variant itself, not assumed.
  event context       fields the constructor measures (depth, VAF, normal
                      counts) stay blank when the constructor did not
                      measure them; DNA-02's Isovar rich_* columns are
                      carried on a provenance sidecar, never reinterpreted
                      as event statistics.

Scoring semantics are untouched: the rows enter through
``variant_peptide_rows_to_raw_tables`` exactly like the original
constructor's rows.
"""

from __future__ import annotations

import csv
from pathlib import Path

from ..schemas import EVENT_FIELDS, PEPTIDE_FIELDS
from ..utils import write_tsv
from ..adapters.variant_peptide_adapter import (
    event_from_variant_row,
    peptide_from_variant_row,
)

RECONSTRUCTION_SOURCE_TOOL = "reconstruction"

_WT_STATUS = "WT_AVAILABLE"
_WT_UNAVAILABLE = "WT_UNAVAILABLE"

# Provenance columns appended to the catalog (and therefore to
# raw_peptides.tsv, which is a superset of the standard contract: the
# standard fields stay first and byte-compatible).
RECONSTRUCTION_PROVENANCE_FIELDS = [
    "wildtype_peptide_source",
    "reconstruction_source",
    "reconstruction_haplotype",
    "reconstruction_haplotype_partner",
    "reconstruction_iso_reads",
    "reconstruction_iso_fragments",
    "reconstruction_iso_sequences",
    "reconstruction_neo_vaf",
    "reconstruction_neo_paired_normal",
    "reconstruction_rna_evidence",
    "reconstruction_wt_status",
    "reconstruction_multi_aa_flag",
]

# Standard-contract fields whose value the reconstruction derives and which
# therefore travel from the catalog row onto every peptide row, with the
# contract's own column name on the right.  Scoring inputs (ranks, scores,
# safety statuses) are deliberately absent: they stay whatever
# ``peptide_from_variant_row`` initialises them to.
_PEPTIDE_COPY_FIELDS = [
    ("wildtype_peptide", "wildtype_peptide"),
    ("mutation_position_in_peptide", "mutation_positions_in_peptide"),
] + [(f, f) for f in RECONSTRUCTION_PROVENANCE_FIELDS]


def load_rna_evidence(paths):
    """(vid, peptide) -> evidence profile from the evidence shard TSVs.

    The profile travels into the downstream record as one annotation field:
    the primary grade, every satisfied flag, and the explicit missing reason
    (``missing=none`` when nothing is missing).  The module's derived
    wild-type peptide is carried separately so the adapter can label its
    source as ``DERIVED_FROM_RNA``.  Never a score, rank or exclusion: a
    candidate with no evidence row stays ``UNASSESSED``.
    """
    if isinstance(paths, (str, Path)):
        paths = [paths]
    out = {}
    for path in paths:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                flags = r.get("evidence_flags", "")
                missing = r.get("missing_reason", "")
                out[(r["vid"], r["peptide"])] = {
                    "profile": (
                        f"grade={r.get('grade', '')}"
                        + (f";flags={flags}" if flags else "")
                        + f";missing={missing or 'none'}"),
                    "wildtype_peptide": r.get("wildtype_peptide", ""),
                    "wildtype_peptide_status": r.get(
                        "wildtype_peptide_status", ""),
                }
    return out


def _first(values):
    for v in values:
        if v and str(v) not in {"NA", "None", "nan"}:
            return str(v)
    return ""


def _single(values):
    got = {str(v) for v in values if str(v) and str(v) not in {"NA", "None", "nan"}}
    if len(got) == 1:
        return next(iter(got))
    return ""


def _mutation_position(mutant, wt):
    if not wt or len(mutant) != len(wt):
        return ""
    for i, (m, w) in enumerate(zip(mutant, wt)):
        if m != w:
            return str(i + 1)
    return ""


def _multi_aa_flag(ref, alt):
    if len(ref) == len(alt) == 1:
        return "single_aa"
    if len(ref) == len(alt):
        return "multi_aa_substitution"
    if (len(ref) - len(alt)) % 3:
        return "frameshift"
    return "inframe_multi"


def combined_row_to_catalog_row(row, *, sample_id, rna_evidence=None):
    """One combined row -> one catalog row in the original constructor's shape."""
    pep = row.get("mutant_peptide") or ""
    vid = row.get("vid") or ""

    ev = rna_evidence.get((vid, pep)) if rna_evidence else None
    if isinstance(ev, dict):
        rna_ev_txt = ev.get("profile") or "UNASSESSED"
        ev_wt = ev.get("wildtype_peptide") or ""
    else:
        rna_ev_txt = ev if ev is not None else "UNASSESSED"
        ev_wt = ""

    wt_row = _single([row.get("wildtype_peptide", "")]) if row.get("wildtype_peptide") else ""
    wt_neo = _single([row.get("neo_paired_normal", "")])
    if wt_row:
        wt, wt_source = wt_row, "DERIVED_FROM_RNA"
    elif ev_wt:
        # the evidence module's REF-translation k-mer, one agreeing k-mer
        wt, wt_source = ev_wt, "DERIVED_FROM_RNA"
    elif wt_neo:
        wt, wt_source = wt_neo, "DERIVED_FROM_PAIRED_NORMAL"
    else:
        wt, wt_source = "", "UNAVAILABLE"

    chrom = row.get("chrom") or ""
    pos = row.get("pos") or ""
    ref = row.get("ref") or ""
    alt = row.get("alt") or ""
    vkey = vid or f"{chrom}_{pos}_{ref}_{alt}"

    iso_start = row.get("iso_mutation_start") or ""
    mut_pos = _mutation_position(pep, wt) if wt else ""
    multi_aa = _multi_aa_flag(ref, alt)

    catalog = {
        "peptide_id": _peptide_id(sample_id, vkey, pep),
        "gene": _first([row.get("neo_gene"), row.get("iso_gene")]) or "UNKNOWN",
        "ensembl_gene_id": "",
        "transcript_id": _first([row.get("neo_tx"), row.get("iso_tx")]),
        "hgvsc": "",
        "hgvsp": "",
        "chrom": chrom,
        "pos": pos,
        "ref": ref,
        "alt": alt,
        "vaf": _single([row.get("neo_vaf")]),
        "tumor_depth": "",
        "tumor_alt_count": "",
        "normal_alt_vaf": "",
        "normal_depth": "",
        "normal_alt_count": "",
        "rna_vaf": "",
        "rna_alt_reads": "",
        "rna_depth": "",
        "consequence": "",
        "protein_position": "",
        "amino_acids": "",
        "multi_aa_flag": _multi_aa_flag(ref, alt),
        "peptide_length": str(len(pep)),
        "peptide_start_aa": "",
        "peptide_end_aa": "",
        "mutation_position_in_peptide": mut_pos,
        "mutant_peptide": pep,
        "wildtype_peptide": wt,
        "wt_peptide_status": _WT_STATUS if wt else _WT_UNAVAILABLE,
        "minigene": "",
        "minigene_nt": "",
        "in_normal_proteome": "UNASSESSED",
        "variant_key": vkey,
        "peptide_label": f"{vkey}|{len(pep)}aa|{pep}",
        "peptide_source": "reconstruction",
        "generation_method": "variant_peptide_extraction",
        "crosses_junction": "",
        "contains_novel_aa": "",
        "fusion_window_type": "",
        "fusion_breakpoint_position_raw": "",
        "fusion_generation_method": "",
        "junction_position_in_peptide_1based": "",
        "fusion_left_gene": "",
        "fusion_right_gene": "",
        "fusion_left_peptide": "",
        "fusion_right_peptide": "",
        "fusion_junction_display": "",
        "fusion_peptide_classification": "",
        "fusion_orf_comparison_status": "",
        "wildtype_peptide_source": wt_source,
        "reconstruction_source": row.get("source", ""),
        "reconstruction_haplotype": row.get("haplotype", ""),
        "reconstruction_haplotype_partner": row.get("haplotype_partner", ""),
        "reconstruction_iso_reads": row.get("iso_n_reads", ""),
        "reconstruction_iso_fragments": row.get("iso_n_frags", ""),
        "reconstruction_iso_sequences": row.get("iso_n_sequences", ""),
        "reconstruction_neo_vaf": row.get("neo_vaf", ""),
        "reconstruction_neo_paired_normal": row.get("neo_paired_normal", ""),
        "reconstruction_rna_evidence": rna_ev_txt,
        "reconstruction_wt_status": _WT_STATUS if wt else _WT_UNAVAILABLE,
        "reconstruction_multi_aa_flag": multi_aa,
    }
    return catalog


def _peptide_id(sample_id, vkey, pep):
    from ..utils import safe_id
    return safe_id(f"{sample_id}_{vkey}_{pep}")


def combined_rows_to_catalog(
    rows,
    *,
    sample_id,
    rna_evidence=None,
    extra_fields=None,
):
    """List of catalog rows, preserving the standard field order."""
    fields = list(PEPTIDE_FIELDS)
    for extra in extra_fields or []:
        if extra not in fields:
            fields.append(extra)
    out = []
    for row in rows:
        cat = combined_row_to_catalog_row(
            row, sample_id=sample_id, rna_evidence=rna_evidence)
        out.append(cat)
    return out, fields


def combined_rows_to_raw_tables(
    rows,
    *,
    sample_id,
    profile_name,
    hla_alleles,
    rna_evidence=None,
):
    """Reconstruction rows -> raw_events/raw_peptides.

    Same entry contract as the original constructor: the rows pass through
    ``event_from_variant_row`` and ``peptide_from_variant_row``, so scoring
    sees no new mechanism.  Fields the catalog derives (WT peptide and its
    status, mutation position, multi-aa flag) and the provenance sidecar
    (constructor provenance + RNA evidence annotation) are copied onto
    every peptide row; nothing is re-scored or re-filtered here.
    """
    events: dict[str, dict[str, str]] = {}
    peptides: list[dict[str, str]] = []
    for row in rows:
        cat = combined_row_to_catalog_row(
            row, sample_id=sample_id, rna_evidence=rna_evidence)
        ev = event_from_variant_row(cat, sample_id, profile_name)
        ev["source"] = RECONSTRUCTION_SOURCE_TOOL
        if ev["event_id"] not in events:
            events[ev["event_id"]] = ev
        event = events[ev["event_id"]]
        for hla in hla_alleles:
            pep = peptide_from_variant_row(row, sample_id, event, hla)
            pep["source_tool"] = RECONSTRUCTION_SOURCE_TOOL
            pep["peptide_source"] = "reconstruction"
            for src, dst in _PEPTIDE_COPY_FIELDS:
                pep[dst] = cat[src]
            peptides.append(pep)
    return list(events.values()), peptides


def write_reconstruction_tables(
    rows,
    *,
    sample_id,
    profile_name,
    hla_alleles,
    outdir,
    rna_evidence=None,
):
    """Write raw_events.tsv / raw_peptides.tsv and the provenance sidecar.

    Returns paths.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    events, peptides = combined_rows_to_raw_tables(
        rows, sample_id=sample_id, profile_name=profile_name,
        hla_alleles=hla_alleles, rna_evidence=rna_evidence)
    ev_path = outdir / "raw_events.tsv"
    pep_path = outdir / "raw_peptides.tsv"
    write_tsv(ev_path, events, list(EVENT_FIELDS))
    fields = list(PEPTIDE_FIELDS)
    for extra in RECONSTRUCTION_PROVENANCE_FIELDS:
        if extra not in fields:
            fields.append(extra)
    write_tsv(pep_path, peptides, fields)
    return {"raw_events": str(ev_path), "raw_peptides": str(pep_path)}


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--candidates", required=True,
                    help="combined candidate TSV")
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--profile", required=True)
    ap.add_argument("--hla-alleles", required=True,
                    help="comma-separated HLA alleles")
    ap.add_argument("--rna-evidence", action="append", default=[],
                    help="evidence shard TSV(s); annotation only")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    with open(a.candidates) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    paths = write_reconstruction_tables(
        rows, sample_id=a.sample_id, profile_name=a.profile,
        hla_alleles=[x for x in a.hla_alleles.split(",") if x],
        outdir=a.outdir,
        rna_evidence=load_rna_evidence(a.rna_evidence) if a.rna_evidence
        else None)
    import json
    print(json.dumps(paths, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
