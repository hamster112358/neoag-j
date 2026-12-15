"""Regression tests for N-17: fusion junction boundary eligibility.

Provenance: found by the E2E-01 scientific verification experiment
(2026-12-14) while comparing the P0 and D0 fusion peptide constructors on the
existing DNA-03 FUSIM synthetic constructs and their construct-derived truth.
Not an audit-campaign finding.

Two independent defects live in ``sliding_fusion_neo_peptides``:

1. Boundary.  Upstream EasyFuse reports the breakpoint as
   ``((n_nt - frame) * 10 // 3) / 10`` -- x.0 when the junction falls between
   codons, x.3 / x.6 when it falls after the first / second base of codon x
   (fusionannotation/src/result_handler.py).  The whole part is the seam
   residue index in every case; only the fractional digit says whether that
   residue is chimeric.  The constructor truncated the fraction and applied
   the between-codons rule (``1 <= rel < length``) to inside-codon junctions,
   which requires a residue strictly 5' of the seam.  A window that *begins*
   with the chimeric residue therefore had no 5' residue and was discarded,
   although its first codon is encoded by both transcripts.

2. Dedup ordering.  The function deduplicated on the peptide sequence alone
   *before* the junction test, so a k-mer that also occurs away from the
   junction was frozen at its first, non-spanning occurrence and never
   re-tested at its spanning one.
"""
from __future__ import annotations

import pytest

from neoag.adapters.easyfuse_variant_peptide import (
    EasyFusePeptideConfig,
    easyfuse_row_to_variant_peptide_rows,
    select_fusion_peptide_context,
    sliding_fusion_neo_peptides,
)

# 30 residues, each amino acid twice with a period of 20, so every 8-11 mer
# occurs exactly once: window geometry can be tested without dedup noise.
PROT = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKL"
B = 20  # seam residue index used throughout


def _wins(prot: str, bp: int, length: int, *, in_codon: bool) -> list[dict[str, str]]:
    return sliding_fusion_neo_peptides(
        prot, (length,), bp_pos=bp, junction_in_codon=in_codon
    )


def _starts(prot: str, bp: int, length: int, *, in_codon: bool) -> set[int]:
    """Starts of the windows the constructor labels junction-spanning."""
    return {int(w["peptide_start_aa"]) - 1
            for w in _wins(prot, bp, length, in_codon=in_codon)
            if w["crosses_junction"] == "yes"}


def _truth_starts(n: int, seam: int, length: int, fraction: int) -> set[int]:
    """Independent statement of the eligibility rule, in residue coordinates."""
    out = set()
    for s in range(0, n - length + 1):
        e = s + length - 1
        if fraction == 0:          # junction between residues seam-1 and seam
            ok = s <= seam - 1 and e >= seam
        else:                      # junction inside codon seam -> chimeric
            ok = s <= seam <= e
        out.add(s) if ok else None
    return out


@pytest.mark.parametrize("length", (8, 9, 10, 11))
@pytest.mark.parametrize("fraction", (0, 1, 2))
def test_emitted_starts_match_nucleotide_junction_truth(length, fraction):
    if fraction == 0:
        bp = f"{B}.0"
    else:
        bp = f"{B}.{fraction * 3}"
    ctx = select_fusion_peptide_context({
        "fusion_protein_sequence": PROT,
        "fusion_protein_sequence_bp": bp,
    })
    assert ctx["bp_pos"] == B
    assert ctx["junction_in_codon"] is (fraction != 0)
    assert _starts(PROT, ctx["bp_pos"], length,
                   in_codon=ctx["junction_in_codon"]) == _truth_starts(
        len(PROT), B, length, fraction)


def test_between_codon_junction_rejects_window_starting_at_seam():
    # junction between residues 19 and 20: a window starting at 20 is entirely
    # 3' of the junction and must not be emitted.
    assert 20 not in _starts(PROT, B, 8, in_codon=False)
    assert 19 in _starts(PROT, B, 8, in_codon=False)


def test_inside_codon_junction_keeps_window_starting_at_seam():
    wins = {int(w["peptide_start_aa"]) - 1: w
            for w in _wins(PROT, B, 8, in_codon=True)}
    assert 20 in wins                      # first codon is the chimeric one
    row = wins[20]
    assert row["mutant_peptide"] == PROT[20:28]
    assert row["mutation_position_in_peptide"] == "0"
    assert row["junction_position_in_peptide_1based"] == "0"
    assert row["fusion_left_peptide"] == ""
    assert row["fusion_right_peptide"] == PROT[20:28]
    assert row["crosses_junction"] == "yes"
    assert row["contains_novel_aa"] == "yes"
    assert row["fusion_peptide_classification"] == "JUNCTION_SPANNING"


def test_inside_codon_junction_still_requires_the_seam_residue():
    # residue 20 is the seam; a window starting at 21 contains only 3' residues
    assert 21 not in _starts(PROT, B, 8, in_codon=True)


def test_window_ending_on_seam_eligible_in_both_classes():
    # starts 13..19 end on or after residue 20; start 19 ends exactly on it
    assert 19 in _starts(PROT, B, 8, in_codon=False)
    assert 19 in _starts(PROT, B, 8, in_codon=True)


def test_breakpoint_string_keeps_fractional_codon_offset():
    for raw, in_codon in (("20.0", False), ("20.3", True),
                          ("20.6", True), ("20", False)):
        ctx = select_fusion_peptide_context({
            "fusion_protein_sequence": PROT,
            "fusion_protein_sequence_bp": raw,
        })
        assert (ctx["bp_pos"], ctx["junction_in_codon"]) == (B, in_codon)


def test_neo_fallback_also_keeps_fractional_codon_offset():
    ctx = select_fusion_peptide_context({
        "neo_peptide_sequence": PROT[10:],
        "neo_peptide_sequence_bp": "10.6",
    })
    assert ctx["status"] == "CONTEXT_NEO_FALLBACK"
    assert (ctx["bp_pos"], ctx["junction_in_codon"]) == (10, True)


def test_dedup_upgrades_to_spanning_occurrence():
    # "ACDEFGHI" occurs exactly twice: at start 0 (rel=20, not spanning) and
    # at start 20, the seam (rel=0, spanning).  Only the second occurrence is
    # junction evidence, so the surviving row must carry it.
    prot = "ACDEFGHI" + "KLMNPQRSTVWY" + "ACDEFGHI" + "KLMN"
    wins = _wins(prot, 20, 8, in_codon=True)
    same = [w for w in wins if w["mutant_peptide"] == "ACDEFGHI"]
    assert len(same) == 1                       # one row per peptide
    row = same[0]
    assert row["peptide_start_aa"] == "21"      # the spanning occurrence
    assert row["mutation_position_in_peptide"] == "0"
    assert row["crosses_junction"] == "yes"


def test_dedup_never_downgrades_spanning_occurrence():
    # start 0 spans (rel=5), the later occurrence at start 5 does not
    prot = "GGGGS" * 6
    wins = {int(w["peptide_start_aa"]) - 1: w
            for w in _wins(prot, 5, 8, in_codon=False)}
    row = wins[0]
    assert row["mutation_position_in_peptide"] == "5"
    assert row["crosses_junction"] == "yes"


def test_junction_only_keeps_seam_initial_row(tmp_path):
    row = {
        "Fusion_Gene": "A::B",
        "Breakpoint1": "chr1:100",
        "Breakpoint2": "chr2:200",
        "FTID": "FT1",
        "frame": "frameshift",
        "fusion_protein_sequence": PROT,
        "fusion_protein_sequence_bp": f"{B}.6",
    }
    rows = easyfuse_row_to_variant_peptide_rows(
        row, {"event_id": "E1"}, sample_id="S1", lengths=(8,),
        row_index=1, peptide_cfg=EasyFusePeptideConfig(junction_only=True),
    )
    kept = {int(r["peptide_start_aa"]) - 1: r for r in rows}
    assert 20 in kept
    assert kept[20]["crosses_junction"] == "yes"
    assert kept[20]["junction_position_in_peptide_1based"] == "0"


def test_source_chain_accepts_zero_five_prime_flank():
    from neoag.source_chain import _novel_sequence_requirement

    row = {
        "contains_novel_aa": "yes",
        "crosses_junction": "yes",
        "junction_position_in_peptide_1based": "0",
        "fusion_left_peptide": "",
        "fusion_right_peptide": PROT[20:28],
        "mutant_peptide": PROT[20:28],
    }
    ok = _novel_sequence_requirement(row, track="FUSION")
    assert ok.reason_code != "SC_FUSION_BOUNDARY_MAPPING_INCOMPLETE"

    # a non-zero boundary with no 5' flank stays a genuine mapping failure
    bad = dict(row, junction_position_in_peptide_1based="3",
               fusion_left_peptide="")
    assert _novel_sequence_requirement(
        bad, track="FUSION").reason_code == "SC_FUSION_BOUNDARY_MAPPING_INCOMPLETE"
