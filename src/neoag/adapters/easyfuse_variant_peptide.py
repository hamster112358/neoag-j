"""Unified EasyFuse catalog builder: filter → isoform collapse → sliding-window peptides."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import re
from typing import Any, Literal

from ..utils import first, to_float, write_tsv
from .easyfuse_adapter import (
    EasyFuseFilterConfig,
    easyfuse_event_id,
    easyfuse_row_to_event,
    filter_easyfuse_row,
    read_easyfuse_table,
    _anchor_size,
    _gene_label,
    _gene_pair,
    _neo_peptide_sequence,
    _tool_junction_reads,
)

EasyFuseIsoformStrategy = Literal[
    "shortest_neo",
    "longest_neo",
    "max_junction_reads",
    "max_prediction_prob",
    "first_in_file",
]

ISOFORM_STRATEGIES: tuple[str, ...] = (
    "shortest_neo",
    "longest_neo",
    "max_junction_reads",
    "max_prediction_prob",
    "first_in_file",
)

FILTER_QC_FIELDS = [
    "sample_id",
    "row_index",
    "bpid",
    "ftid",
    "fusion_gene",
    "event_id",
    "filter_status",
    "filter_reason",
    "neo_peptide_length",
    "junction_reads",
    "anchor_size",
    "prediction_prob",
    "prediction_class",
    "frame",
]

COORDINATE_QC_FIELDS = [
    "sample_id",
    "row_index",
    "event_id",
    "fusion_gene",
    "neo_peptide_length",
    "neo_peptide_sequence_bp",
    "fusion_protein_length",
    "fusion_protein_sequence_bp",
    "peptide_context",
    "peptide_context_bp",
    "context_status",
    "context_detail",
    "junction_window_rows",
]

COLLAPSE_QC_FIELDS = [
    "sample_id",
    "event_id",
    "fusion_gene",
    "isoform_strategy",
    "dedup_per_event",
    "candidate_count",
    "selected_row_index",
    "selected_bpid",
    "selected_ftid",
    "selected_neo_length",
    "selected_junction_reads",
    "selected_prediction_prob",
    "rejected_row_indices",
    "rejected_ftids",
]

SUMMARY_QC_FIELDS = [
    "sample_id",
    "source_file",
    "isoform_strategy",
    "junction_only",
    "dedup_per_event",
    "peptide_lengths",
    "input_rows",
    "pipeline_pass_rows",
    "unique_events",
    "selected_isoforms",
    "catalog_peptide_rows",
    "peptide_context_fusion_protein_rows",
    "peptide_context_neo_fallback_rows",
    "peptide_context_invalid_rows",
    "generation_method",
    "generation_fingerprint",
]

# Peptide-level provenance that must survive into the merged
# variant_peptides.tsv whenever fusion rows are present (fusion audit
# requirement: preserve peptide-level provenance end to end).
FUSION_PEPTIDE_PROVENANCE_FIELDS = [
    "peptide_context",
    "peptide_context_bp",
    "peptide_context_status",
    "peptide_context_ambiguous_coordinates",
    "junction_eligibility",
    "junction_protein_position",
    "normal_proteome_source",
]


@dataclass
class EasyFusePeptideConfig:
    """Production defaults: strict sliding (junction-only + per-event collapse)."""

    junction_only: bool = True
    dedup_per_event: bool = True
    isoform_strategy: EasyFuseIsoformStrategy = "max_junction_reads"
    mini_len: int = 10
    minigene_total_len: int | None = None
    # Optional exact-match index of the pinned normal proteome (build it with
    # vep.extract_peptides.build_proteome_kmer_index). When absent,
    # in_normal_proteome/contains_novel_aa stay UNASSESSED - they are never
    # asserted without an actual comparison.
    normal_proteome_index: dict[int, set[str]] | None = None
    normal_proteome_source: str = ""


@dataclass
class EasyFuseCatalogResult:
    catalog_rows: list[dict[str, str]] = field(default_factory=list)
    events: list[dict[str, str]] = field(default_factory=list)
    fusion_evidence: list[dict[str, str]] = field(default_factory=list)
    filter_qc: list[dict[str, str]] = field(default_factory=list)
    collapse_qc: list[dict[str, str]] = field(default_factory=list)
    coordinate_qc: list[dict[str, str]] = field(default_factory=list)
    summary_qc: dict[str, str] = field(default_factory=dict)


def fusion_generation_method(
    lengths: tuple[int, ...],
    *,
    junction_only: bool,
    dedup_per_event: bool,
    isoform_strategy: str = "shortest_neo",
) -> str:
    k = ",".join(str(x) for x in lengths)
    parts = [f"easyfuse_neo_peptide_sliding_window;k={k}"]
    parts.append("fusion_minigene=peptide_centered")
    if junction_only:
        parts.append("junction_covering_only")
    if dedup_per_event:
        parts.append("dedup_per_event")
    parts.append(f"isoform={isoform_strategy}")
    return ";".join(parts)


def fusion_generation_fingerprint(
    lengths: tuple[int, ...],
    *,
    junction_only: bool,
    dedup_per_event: bool,
    isoform_strategy: str,
    normal_proteome_provided: bool = False,
    normal_proteome_source: str = "",
) -> str:
    """Deterministic digest of everything that changes fusion peptide output.

    The production runner reuses existing outputs purely on file existence,
    so a stale fusion catalog can outlive the code that produced it (2026-11
    fusion audit, mechanism F). Embedding this fingerprint in summary_qc makes
    stale reuse auditable: it changes whenever the generation parameters, the
    pinned normal-proteome identity behind the eligibility flags, or this
    module's own source changes, and any rerun can be diffed against it.
    """
    import hashlib
    import inspect

    module = inspect.getmodule(fusion_generation_fingerprint)
    try:
        module_source = inspect.getsource(module) if module is not None else ""
    except (OSError, TypeError):
        module_source = ""
    module_digest = hashlib.sha256(module_source.encode("utf-8")).hexdigest()[:16]
    parts = [
        "EFGEN1",
        "k=%s" % ",".join(str(x) for x in lengths),
        "junction_only=%d" % int(junction_only),
        "dedup_per_event=%d" % int(dedup_per_event),
        "isoform=%s" % isoform_strategy,
        "proteome_index=%s" % ("yes" if normal_proteome_provided else "no"),
        "proteome_source=%s" % normal_proteome_source,
        "module_sha256=%s" % module_digest,
    ]
    payload = ";".join(parts)
    return "EFGEN1-" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:24]


def build_fusion_centered_minigene(
    neo_sequence: str,
    *,
    peptide_start_aa: int | str,
    peptide_end_aa: int | str,
    mini_len: int = 10,
    minigene_total_len: int | None = None,
) -> str:
    neo = str(neo_sequence or "").strip().upper()
    if not neo or mini_len < 0:
        return ""
    try:
        start0 = max(0, int(peptide_start_aa) - 1)
        end0 = min(len(neo), int(peptide_end_aa))
    except (TypeError, ValueError):
        return neo
    if start0 >= end0:
        return neo
    if minigene_total_len is not None:
        from ..vep.extract_peptides import _centered_minigene_segments

        seq_f, center, seq_b = _centered_minigene_segments(
            neo, start0, end0, int(minigene_total_len)
        )
    else:
        seq_f = neo[max(0, start0 - mini_len):start0]
        center = neo[start0:end0]
        seq_b = neo[end0:end0 + mini_len]
    return f"{seq_f}|{center}|{seq_b}"


def select_fusion_peptide_context(row: dict[str, str]) -> dict[str, Any]:
    """Choose the sequence and junction coordinate to enumerate windows on.

    Each coordinate space must be validated against its own sequence before
    any peptide is generated:

    1. ``fusion_protein_sequence`` + ``fusion_protein_sequence_bp`` (preferred).
    2. Fallback: ``neo_peptide_sequence`` + ``neo_peptide_sequence_bp``, only
       when the neo breakpoint is explicitly present and valid for the neo
       sequence length.
    3. Neither validated -> status ``CONTEXT_INVALID``: no windows may be
       generated from mismatched coordinate spaces; the row is flagged in the
       coordinate QC table instead.
    """
    neo = _neo_peptide_sequence(row)
    fusion_protein = re.sub(
        r"[^ACDEFGHIKLMNPQRSTVWY]", "",
        first(row, ["fusion_protein_sequence"], "").upper(),
    )
    fp_bp_raw = first(row, ["fusion_protein_sequence_bp", "fusion_protein_bp"], "")
    neo_bp_raw = first(row, ["neo_peptide_sequence_bp"], "")

    def _bp_parts(raw: str) -> tuple[int, int] | None:
        """Split an EasyFuse breakpoint into (whole residues, base offset).

        Upstream EasyFuse writes ``((n_nt - frame) * 10 // 3) / 10``
        (fusionannotation/src/result_handler.py), i.e. x.0 when the junction
        falls between codons and x.3 / x.6 when it falls after the first /
        second base of codon x. The whole part is therefore the same seam
        residue index in all three cases; only the fractional digit says
        whether that residue is chimeric.
        """
        if not str(raw).strip():
            return None
        try:
            value = float(raw)
        except (TypeError, ValueError):
            return None
        whole = int(value)
        tenths = round((value - whole) * 10)
        return whole, (tenths if tenths in (3, 6) else 0)

    fp_parts = _bp_parts(fp_bp_raw)
    neo_parts = _bp_parts(neo_bp_raw)
    fp_bp = fp_parts[0] if fp_parts else None
    neo_bp = neo_parts[0] if neo_parts else None
    if fusion_protein and fp_bp is not None and 0 < fp_bp < len(fusion_protein):
        # Cross-check the two coordinate spaces when BOTH carry a valid
        # breakpoint: the neo window is by construction a slice of the fusion
        # protein centred on the junction, so its implied start
        # (fp_bp - neo_bp) must be non-negative. A negative implied start
        # means the two spaces disagree about where the junction sits; window
        # coordinates are then NOT eligible as junction evidence.
        ambiguous = bool(neo and neo_bp is not None and fp_bp - neo_bp < 0)
        return {
            "sequence": fusion_protein,
            "context": "fusion_protein",
            "bp_pos": fp_bp,
            "junction_in_codon": bool(fp_parts and fp_parts[1]),
            "status": "CONTEXT_FUSION_PROTEIN",
            "ambiguous_coordinates": "yes" if ambiguous else "no",
            "detail": (
                f"fusion_protein_sequence_bp={fp_bp_raw} valid for "
                f"fusion_protein length {len(fusion_protein)}"
                + (
                    f"; neo_peptide_sequence_bp={neo_bp} inconsistent "
                    f"(implied neo start {fp_bp - neo_bp} < 0)"
                    if ambiguous else ""
                )
            ),
        }
    if neo and neo_bp is not None and 0 < neo_bp < len(neo):
        return {
            "sequence": neo,
            "context": "neo_peptide",
            "bp_pos": neo_bp,
            "junction_in_codon": bool(neo_parts and neo_parts[1]),
            "status": "CONTEXT_NEO_FALLBACK",
            "ambiguous_coordinates": "no",
            "detail": (
                f"no valid fusion protein coordinate (fusion_protein length "
                f"{len(fusion_protein)}, fusion_protein_sequence_bp={fp_bp_raw or 'missing'}); "
                f"neo_peptide_sequence_bp={neo_bp_raw} valid for neo length {len(neo)}"
            ),
        }
    return {
        "sequence": "",
        "context": "",
        "bp_pos": 0,
        "junction_in_codon": False,
        "status": "CONTEXT_INVALID",
        "ambiguous_coordinates": "no",
        "detail": (
            f"no coordinate validated: fusion_protein length {len(fusion_protein)} "
            f"bp={fp_bp_raw or 'missing'}; neo length {len(neo)} "
            f"bp={neo_bp_raw or 'missing'}"
        ),
    }


def sliding_fusion_neo_peptides(
    neo_sequence: str,
    lengths: tuple[int, ...],
    *,
    bp_pos: int = 0,
    junction_in_codon: bool = False,
) -> list[dict[str, str]]:
    """8–11 aa windows on the selected fusion peptide context sequence.

    ``bp_pos`` is the 0-based index of the seam residue: the first residue at
    or after the nucleotide junction. A window straddles the junction when it
    holds at least one residue before the seam and at least one at or after
    it. When the junction falls *inside* a codon (``junction_in_codon``), the
    seam residue is chimeric — encoded by bases from both transcripts — so a
    window that begins with it already contains the junction even though it
    has no residue strictly 5' of the seam.
    """
    neo = str(neo_sequence or "").strip().upper()
    if not neo:
        return []
    min_len = min(lengths) if lengths else 8
    if len(neo) < min_len:
        return []

    windows: list[dict[str, str]] = []
    # Dedup on the peptide alone must not discard a junction-spanning
    # occurrence behind an earlier non-spanning duplicate of the same k-mer:
    # a junction k-mer frequently also occurs away from the junction.  The
    # first occurrence fixes the output order; a later spanning occurrence
    # upgrades the record's classification in place (N-17).
    position_of: dict[str, int] = {}
    for length in lengths:
        if length > len(neo):
            continue
        for start in range(0, len(neo) - length + 1):
            peptide = neo[start : start + length]
            mut_pos = ""
            if bp_pos > 0:
                rel = bp_pos - start
                min_five_prime = 0 if junction_in_codon else 1
                if min_five_prime <= rel < length:
                    mut_pos = str(rel)
            spanning = mut_pos != ""
            left = peptide[:int(mut_pos)] if spanning else ""
            right = peptide[int(mut_pos):] if spanning else ""
            rec = {
                "mutant_peptide": peptide,
                "wildtype_peptide": "",
                "peptide_length": str(length),
                "peptide_start_aa": str(start + 1),
                "peptide_end_aa": str(start + length),
                "mutation_position_in_peptide": mut_pos,
                "junction_position_in_peptide_1based": mut_pos,
                "fusion_left_peptide": left,
                "fusion_right_peptide": right,
                "fusion_junction_display": f"{left}|{right}" if spanning else "",
                "fusion_peptide_classification": "JUNCTION_SPANNING" if spanning else "NOT_JUNCTION_SPANNING",
                "crosses_junction": "yes" if spanning else "no",
                "contains_novel_aa": "yes" if spanning else "no",
            }
            idx = position_of.get(peptide)
            if idx is None:
                position_of[peptide] = len(windows)
                windows.append(rec)
            elif rec["mutation_position_in_peptide"] and not windows[idx]["mutation_position_in_peptide"]:
                windows[idx] = rec
    return windows


def _breakpoint_chrom_pos(bp: str) -> tuple[str, str]:
    bp = str(bp or "").strip()
    if not bp:
        return "", ""
    chrom = bp.split(":", 1)[0]
    pos = bp.split(":", 2)[1] if bp.count(":") >= 1 else ""
    return chrom, pos


def _isoform_sort_key(
    strategy: str,
    row_index: int,
    row: dict[str, str],
) -> tuple:
    neo_len = len(_neo_peptide_sequence(row))
    junc = _tool_junction_reads(row)
    prob = to_float(first(row, ["prediction_prob", "Prediction_prob"], "0"), 0.0)
    ftid = first(row, ["FTID", "ftid"], "")
    if strategy == "longest_neo":
        return (-neo_len, -junc, -prob, row_index, ftid)
    if strategy == "max_junction_reads":
        return (-junc, -prob, -neo_len, row_index, ftid)
    if strategy == "max_prediction_prob":
        return (-prob, -junc, -neo_len, row_index, ftid)
    if strategy == "first_in_file":
        return (row_index, ftid)
    return (neo_len, row_index, ftid)


def _filter_qc_row(
    row: dict[str, str],
    *,
    sample_id: str,
    row_index: int,
    filter_status: str,
    filter_reason: str,
) -> dict[str, str]:
    fusion_gene = first(row, ["Fusion_Gene", "fusion_gene"], "")
    return {
        "sample_id": sample_id,
        "row_index": str(row_index),
        "bpid": first(row, ["BPID", "bpid"], ""),
        "ftid": first(row, ["FTID", "ftid"], ""),
        "fusion_gene": fusion_gene,
        "event_id": easyfuse_event_id(row),
        "filter_status": filter_status,
        "filter_reason": filter_reason,
        "neo_peptide_length": str(len(_neo_peptide_sequence(row))),
        "junction_reads": str(_tool_junction_reads(row)),
        "anchor_size": str(_anchor_size(row)),
        "prediction_prob": f"{to_float(first(row, ['prediction_prob', 'Prediction_prob'], '0'), 0.0):.4f}",
        "prediction_class": first(row, ["prediction_class", "Prediction_class"], ""),
        "frame": first(row, ["frame", "Frame"], ""),
    }


def _collapse_qc_row(
    *,
    sample_id: str,
    event_id: str,
    fusion_gene: str,
    peptide_cfg: EasyFusePeptideConfig,
    candidates: list[tuple[int, dict[str, str], dict[str, str]]],
    selected: tuple[int, dict[str, str], dict[str, str]],
) -> dict[str, str]:
    sel_idx, sel_row, _sel_event = selected
    rejected = [item for item in candidates if item[0] != sel_idx]
    return {
        "sample_id": sample_id,
        "event_id": event_id,
        "fusion_gene": fusion_gene,
        "isoform_strategy": peptide_cfg.isoform_strategy,
        "dedup_per_event": "yes" if peptide_cfg.dedup_per_event else "no",
        "candidate_count": str(len(candidates)),
        "selected_row_index": str(sel_idx),
        "selected_bpid": first(sel_row, ["BPID", "bpid"], ""),
        "selected_ftid": first(sel_row, ["FTID", "ftid"], ""),
        "selected_neo_length": str(len(_neo_peptide_sequence(sel_row))),
        "selected_junction_reads": str(_tool_junction_reads(sel_row)),
        "selected_prediction_prob": (
            f"{to_float(first(sel_row, ['prediction_prob', 'Prediction_prob'], '0'), 0.0):.4f}"
        ),
        "rejected_row_indices": ",".join(str(item[0]) for item in rejected),
        "rejected_ftids": ",".join(first(item[1], ["FTID", "ftid"], "") for item in rejected),
    }


def easyfuse_row_to_variant_peptide_rows(
    row: dict[str, str],
    event: dict[str, str],
    *,
    sample_id: str,
    lengths: tuple[int, ...],
    row_index: int,
    peptide_cfg: EasyFusePeptideConfig | None = None,
) -> list[dict[str, str]]:
    peptide_cfg = peptide_cfg or EasyFusePeptideConfig()
    ctx = select_fusion_peptide_context(row)
    if ctx["status"] == "CONTEXT_INVALID":
        return []
    bp_pos = int(ctx["bp_pos"])
    peptide_context = str(ctx["sequence"])
    if ctx.get("ambiguous_coordinates") == "yes":
        junction_eligibility = "UNASSESSED_AMBIGUOUS_COORDINATES"
    else:
        junction_eligibility = "ELIGIBLE_JUNCTION_OVERLAP"
    proteome_index = peptide_cfg.normal_proteome_index
    proteome_source = (
        peptide_cfg.normal_proteome_source
        or ("provided" if proteome_index is not None else "not_provided")
    )
    g1, g2 = _gene_pair(row)
    gene = _gene_label(g1, g2)
    chrom, pos = _breakpoint_chrom_pos(first(row, ["Breakpoint1", "breakpoint1"], ""))
    frame = str(first(row, ["frame", "Frame"], "")).lower()
    fusion_gene = first(row, ["Fusion_Gene", "fusion_gene"], gene.replace("::", "_"))
    bp1 = first(row, ["Breakpoint1", "breakpoint1"], "")
    bp2 = first(row, ["Breakpoint2", "breakpoint2"], "")
    eid = event["event_id"]
    variant_key = eid

    generation_method = fusion_generation_method(
        lengths,
        junction_only=peptide_cfg.junction_only,
        dedup_per_event=peptide_cfg.dedup_per_event,
        isoform_strategy=peptide_cfg.isoform_strategy,
    )
    windows = sliding_fusion_neo_peptides(
        peptide_context, lengths, bp_pos=bp_pos,
        junction_in_codon=bool(ctx.get("junction_in_codon")),
    )
    if peptide_cfg.junction_only:
        windows = [w for w in windows if w.get("mutation_position_in_peptide", "") != ""]

    out: list[dict[str, str]] = []
    for win_idx, win in enumerate(windows, start=1):
        pid = f"{sample_id}.EF{row_index}.{win_idx}"
        peptide_seq = win["mutant_peptide"]
        if proteome_index is None:
            in_normal_proteome = "UNASSESSED"
            contains_novel_aa = "UNASSESSED"
        else:
            from ..vep.extract_peptides import peptide_in_normal_proteome
            hit = peptide_in_normal_proteome(peptide_seq, proteome_index)
            in_normal_proteome = "yes" if hit else "no"
            contains_novel_aa = "no" if hit else "yes"
        row_out = {
            "peptide_id": pid,
            "gene": gene,
            "ensembl_gene_id": "",
            "transcript_id": first(row, ["FTID", "ftid"], ""),
            "fusion_transcript_id": first(row, ["FTID", "ftid"], ""),
            "breakpoint1": bp1,
            "breakpoint2": bp2,
            "genome_build": "GRCh38",
            "hgvsc": "",
            "hgvsp": fusion_gene,
            "chrom": chrom,
            "pos": pos,
            "ref": "",
            "alt": "",
            "vaf": "",
            "consequence": frame or "fusion",
            "protein_position": "",
            "amino_acids": "",
            "multi_aa_flag": "fusion_neo",
            "minigene": build_fusion_centered_minigene(
                peptide_context,
                peptide_start_aa=win["peptide_start_aa"],
                peptide_end_aa=win["peptide_end_aa"],
                mini_len=peptide_cfg.mini_len,
                minigene_total_len=peptide_cfg.minigene_total_len,
            ),
            "minigene_nt": "",
            "in_normal_proteome": in_normal_proteome,
            "variant_key": variant_key,
            "candidate_union_source": event.get("candidate_union_source", ""),
            "internal_tool_count": event.get("internal_tool_count", ""),
            "internal_tools": event.get("internal_tools", ""),
            "internal_high_confidence_reason": event.get("internal_high_confidence_reason", ""),
            "peptide_source": "easyfuse",
            "peptide_context": ctx["context"],
            "peptide_context_bp": str(bp_pos),
            "peptide_context_status": ctx["status"],
            "peptide_context_ambiguous_coordinates": ctx.get("ambiguous_coordinates", "no"),
            "junction_eligibility": junction_eligibility,
            "junction_protein_position": str(bp_pos),
            "normal_proteome_source": proteome_source,
            "peptide_label": (
                f"GENE={gene}|FUSION={fusion_gene}|EF={eid}"
                f"|NEO={win['mutant_peptide']}|BP={bp_pos}"
            ),
            "generation_method": generation_method,
            "fusion_generation_method": generation_method,
            "fusion_left_gene": g1,
            "fusion_right_gene": g2,
            "fusion_orf_comparison_status": "TRACEABLE_TO_CALLER_TRANSCRIPT" if first(row, ["FTID", "ftid"], "") else "ORF_TRANSCRIPT_UNASSESSED",
            "rna_frame_status": frame or "UNASSESSED",
            "provided_rna_junction_reads": str(_tool_junction_reads(row)),
            "rna_junction_reads": "",
            "junction_match_status": "CALLER_REPORTED_UNVERIFIED",
            "source_file": str(first(row, ["source_file"], "")),
            "source_record_id": first(row, ["BPID", "bpid", "FTID", "ftid"], ""),
            **win,
        }
        # Novelty is a claim about sequence comparison, not about window
        # geometry: replace the per-window geometric value with the exact-match
        # verdict against the pinned normal proteome (UNASSESSED when absent).
        row_out["contains_novel_aa"] = contains_novel_aa
        out.append(row_out)
    return out


def build_easyfuse_catalog(
    path: str | Path,
    sample_id: str,
    profile_name: str,
    *,
    lengths: tuple[int, ...] = (8, 9, 10, 11),
    filter_cfg: EasyFuseFilterConfig | None = None,
    peptide_cfg: EasyFusePeptideConfig | None = None,
) -> EasyFuseCatalogResult:
    """Single production path: filter QC → isoform collapse QC → sliding-window catalog."""
    source_path = Path(path)
    filter_cfg = filter_cfg or EasyFuseFilterConfig()
    peptide_cfg = peptide_cfg or EasyFusePeptideConfig()
    if peptide_cfg.isoform_strategy not in ISOFORM_STRATEGIES:
        raise ValueError(
            f"Unknown easyfuse_isoform_strategy: {peptide_cfg.isoform_strategy!r}. "
            f"Choose from: {', '.join(ISOFORM_STRATEGIES)}"
        )

    generation_method = fusion_generation_method(
        lengths,
        junction_only=peptide_cfg.junction_only,
        dedup_per_event=peptide_cfg.dedup_per_event,
        isoform_strategy=peptide_cfg.isoform_strategy,
    )
    generation_fingerprint = fusion_generation_fingerprint(
        lengths,
        junction_only=peptide_cfg.junction_only,
        dedup_per_event=peptide_cfg.dedup_per_event,
        isoform_strategy=peptide_cfg.isoform_strategy,
        normal_proteome_provided=peptide_cfg.normal_proteome_index is not None,
        normal_proteome_source=peptide_cfg.normal_proteome_source,
    )

    catalog_rows: list[dict[str, str]] = []
    events: dict[str, dict[str, str]] = {}
    fusion_evidence: list[dict[str, str]] = []
    filter_qc: list[dict[str, str]] = []
    collapse_qc: list[dict[str, str]] = []
    by_event: dict[str, list[tuple[int, dict[str, str], dict[str, str]]]] = {}

    table_rows = read_easyfuse_table(source_path)
    pipeline_pass_rows = 0

    for row_index, row in enumerate(table_rows, start=1):
        passed, reason = filter_easyfuse_row(row, filter_cfg)
        event, evidence = easyfuse_row_to_event(
            row,
            sample_id=sample_id,
            profile_name=profile_name,
            source_path=source_path,
            filter_cfg=filter_cfg,
        )
        fusion_evidence.append(evidence)
        filter_qc.append(
            _filter_qc_row(
                row,
                sample_id=sample_id,
                row_index=row_index,
                filter_status=evidence["filter_status"],
                filter_reason=reason,
            )
        )
        if event is None:
            continue
        pipeline_pass_rows += 1
        by_event.setdefault(event["event_id"], []).append((row_index, row, event))

    selected_rows: list[tuple[int, dict[str, str], dict[str, str]]] = []
    for event_id, candidates in by_event.items():
        event_union_source = (
            "EASYFUSE_PASS"
            if any(item[2].get("candidate_union_source") == "EASYFUSE_PASS" for item in candidates)
            else "INTERNAL_CALLER_HIGH_CONFIDENCE"
        )
        for _, _, candidate_event in candidates:
            candidate_event["candidate_union_source"] = event_union_source
        fusion_gene = first(candidates[0][1], ["Fusion_Gene", "fusion_gene"], "")
        if peptide_cfg.dedup_per_event:
            best = (
                min(
                    candidates,
                    key=lambda item: _isoform_sort_key(peptide_cfg.isoform_strategy, item[0], item[1]),
                )
                if len(candidates) > 1
                else candidates[0]
            )
            selected_rows.append(best)
            collapse_qc.append(
                _collapse_qc_row(
                    sample_id=sample_id,
                    event_id=event_id,
                    fusion_gene=fusion_gene,
                    peptide_cfg=peptide_cfg,
                    candidates=candidates,
                    selected=best,
                )
            )
        else:
            selected_rows.extend(candidates)
            for candidate in candidates:
                collapse_qc.append(
                    _collapse_qc_row(
                        sample_id=sample_id,
                        event_id=event_id,
                        fusion_gene=fusion_gene,
                        peptide_cfg=peptide_cfg,
                        candidates=[candidate],
                        selected=candidate,
                    )
                )

    coordinate_qc: list[dict[str, str]] = []
    context_counts = {"CONTEXT_FUSION_PROTEIN": 0, "CONTEXT_NEO_FALLBACK": 0, "CONTEXT_INVALID": 0}
    for row_index, row, event in selected_rows:
        events[event["event_id"]] = event
        peptide_rows = easyfuse_row_to_variant_peptide_rows(
            row,
            event,
            sample_id=sample_id,
            lengths=lengths,
            row_index=row_index,
            peptide_cfg=peptide_cfg,
        )
        ctx = select_fusion_peptide_context(row)
        context_counts[ctx["status"]] = context_counts.get(ctx["status"], 0) + 1
        coordinate_qc.append({
            "sample_id": sample_id,
            "row_index": str(row_index),
            "event_id": event["event_id"],
            "fusion_gene": first(row, ["Fusion_Gene", "fusion_gene"], ""),
            "neo_peptide_length": str(len(_neo_peptide_sequence(row))),
            "neo_peptide_sequence_bp": first(row, ["neo_peptide_sequence_bp"], ""),
            "fusion_protein_length": str(len(re.sub(
                r"[^ACDEFGHIKLMNPQRSTVWY]", "",
                first(row, ["fusion_protein_sequence"], "").upper(),
            ))),
            "fusion_protein_sequence_bp": first(row, ["fusion_protein_sequence_bp", "fusion_protein_bp"], ""),
            "peptide_context": ctx["context"],
            "peptide_context_bp": str(ctx["bp_pos"]),
            "context_status": ctx["status"],
            "context_detail": ctx["detail"],
            "junction_window_rows": str(len(peptide_rows)),
        })
        catalog_rows.extend(peptide_rows)

    summary_qc = {
        "sample_id": sample_id,
        "source_file": str(source_path),
        "isoform_strategy": peptide_cfg.isoform_strategy,
        "junction_only": "yes" if peptide_cfg.junction_only else "no",
        "dedup_per_event": "yes" if peptide_cfg.dedup_per_event else "no",
        "peptide_lengths": ",".join(str(x) for x in lengths),
        "input_rows": str(len(table_rows)),
        "pipeline_pass_rows": str(pipeline_pass_rows),
        "unique_events": str(len(by_event)),
        "selected_isoforms": str(len(selected_rows)),
        "catalog_peptide_rows": str(len(catalog_rows)),
        "peptide_context_fusion_protein_rows": str(context_counts.get("CONTEXT_FUSION_PROTEIN", 0)),
        "peptide_context_neo_fallback_rows": str(context_counts.get("CONTEXT_NEO_FALLBACK", 0)),
        "peptide_context_invalid_rows": str(context_counts.get("CONTEXT_INVALID", 0)),
        "generation_method": generation_method,
        "generation_fingerprint": generation_fingerprint,
    }

    return EasyFuseCatalogResult(
        catalog_rows=catalog_rows,
        events=list(events.values()),
        fusion_evidence=fusion_evidence,
        filter_qc=filter_qc,
        collapse_qc=collapse_qc,
        coordinate_qc=coordinate_qc,
        summary_qc=summary_qc,
    )


def write_easyfuse_qc_tables(
    result: EasyFuseCatalogResult,
    out_dir: str | Path,
    *,
    prefix: str = "easyfuse",
) -> dict[str, str]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = {
        "filter_qc": str(out / f"{prefix}_filter_qc.tsv"),
        "collapse_qc": str(out / f"{prefix}_collapse_qc.tsv"),
        "coordinate_qc": str(out / f"{prefix}_coordinate_qc.tsv"),
        "summary_qc": str(out / f"{prefix}_summary_qc.tsv"),
    }
    write_tsv(paths["filter_qc"], result.filter_qc, FILTER_QC_FIELDS)
    write_tsv(paths["collapse_qc"], result.collapse_qc, COLLAPSE_QC_FIELDS)
    write_tsv(paths["coordinate_qc"], result.coordinate_qc, COORDINATE_QC_FIELDS)
    write_tsv(paths["summary_qc"], [result.summary_qc], SUMMARY_QC_FIELDS)
    return paths


def easyfuse_to_variant_peptide_rows(
    path: str | Path,
    sample_id: str,
    profile_name: str,
    *,
    lengths: tuple[int, ...] = (8, 9, 10, 11),
    filter_cfg: EasyFuseFilterConfig | None = None,
    peptide_cfg: EasyFusePeptideConfig | None = None,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    """Backward-compatible wrapper; legacy peptide list is always empty."""
    result = build_easyfuse_catalog(
        path,
        sample_id,
        profile_name,
        lengths=lengths,
        filter_cfg=filter_cfg,
        peptide_cfg=peptide_cfg,
    )
    return result.catalog_rows, result.events, []


def resolve_easyfuse_filter_config(cfg: dict[str, Any]) -> EasyFuseFilterConfig:
    inputs = cfg.get("inputs") or {}
    return EasyFuseFilterConfig(
        require_positive_class=bool(inputs.get("easyfuse_require_positive_class", True)),
        min_prediction_prob=float(inputs.get("easyfuse_min_prediction_prob", 0.5)),
        min_junction_reads=int(inputs.get("easyfuse_min_junction_reads", 3)),
        min_anchor_size=int(inputs.get("easyfuse_min_anchor_size", 10)),
        exclude_no_frame=bool(inputs.get("easyfuse_exclude_no_frame", True)),
        require_neo_peptide=bool(inputs.get("easyfuse_require_neo_peptide", True)),
        exclude_cis_near=bool(inputs.get("easyfuse_exclude_cis_near", True)),
    )


def resolve_easyfuse_peptide_config(cfg: dict[str, Any]) -> EasyFusePeptideConfig:
    inputs = cfg.get("inputs") or {}
    strategy = str(inputs.get("easyfuse_isoform_strategy", "max_junction_reads")).strip().lower()
    return EasyFusePeptideConfig(
        junction_only=bool(inputs.get("easyfuse_junction_only", True)),
        dedup_per_event=bool(inputs.get("easyfuse_dedup_per_event", True)),
        isoform_strategy=strategy,  # type: ignore[arg-type]
        mini_len=int(
            inputs.get("easyfuse_mini_len")
            or inputs.get("variant_peptide_mini_len")
            or inputs.get("mini_len")
            or 10
        ),
        minigene_total_len=(
            int(inputs.get("easyfuse_minigene_total_len") or inputs.get("variant_peptide_minigene_total_len"))
            if (inputs.get("easyfuse_minigene_total_len") or inputs.get("variant_peptide_minigene_total_len"))
            else None
        ),
    )
