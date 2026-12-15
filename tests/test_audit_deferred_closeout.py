"""Regression tests for the deferred 9.x audit findings (A1 closeout, 2026-12-15).

Covers C1-12a (ic50 zero truthiness), C5-03 (not_assessed display vocabulary),
C5-08a (one overall-escape-risk formula), D3-06a (flag-off empty events file).
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from neoag.evidence_consensus import _event_output
from neoag.immune_escape import _overall_escape_risk
from neoag.utils import value_or_blank


# ---------------------------------------------------------------- C1-12a ----

def test_value_or_blank_keeps_literal_zero_and_blanks_missing():
    assert value_or_blank("0") == "0.0"
    assert value_or_blank("0.0") == "0.0"
    assert value_or_blank("") == ""
    assert value_or_blank("NA") == ""
    assert value_or_blank(None) == ""
    assert value_or_blank("7.5") == "7.5"
    assert value_or_blank("", "3.25") == "3.25"
    assert value_or_blank("not-a-number") == ""


def test_iedb_fetch_missing_prediction_is_blank_not_sentinel(monkeypatch):
    from neoag.adapters import peptide_netmhcpan as adapter

    monkeypatch.setattr(adapter, "_iedb_mhci_row", None, raising=False)
    monkeypatch.setattr(
        "neoag.tools.runner._iedb_mhci_row",
        lambda mode, peptide, allele: ({"ic50": "0"} if mode == "netmhcpan_ba" else {}),
    )
    pred = adapter._fetch_iedb_prediction("YLEPGPVTV", "HLA-A*02:01")
    assert pred["netmhcpan_ba_score"] == "0.0"   # literal zero is a real value
    assert pred["netmhcpan_el_score"] == ""    # missing stays missing
    assert pred["netmhcpan_el_rank"] == ""


# ---------------------------------------------------------------- C5-03 ----

def test_not_assessed_gene_rows_display_the_unassessed_vocabulary():
    from neoag.appm_v2 import _gene_integrity_score, _gene_integrity_status, _status_from_score

    status = _gene_integrity_status(
        biallelic_status="", damaging=False, copy_status="unknown",
        loh_status="not_assessed", expression_status="unassessed",
    )
    assert status == "not_assessed"
    # justified neutral multiplier, but the display name is not "intact"
    assert _gene_integrity_score(status) == 1.0
    assert status != "intact"
    # module-level vocabulary stays honest when nothing was assessed
    assert _status_from_score("MHC_I", 1.0, assessed_any=False) == "MHC_I_UNASSESSED"


# ---------------------------------------------------------------- C5-08a ----

def _risk(**overrides):
    base = dict(
        b2m=False, jak1=False, jak2=False, hla_loh_top_count=0,
        material_event_count=0, event_count=0, completeness_status="",
        appm_unassessed=False, no_direct_escape_inputs=False,
        appm_gene_status_present=False,
    )
    base.update(overrides)
    return _overall_escape_risk(**base)


def test_overall_escape_risk_ladder_is_total_and_single_valued():
    matrix = [
        {}, {"b2m": True}, {"jak1": True}, {"hla_loh_top_count": 3},
        {"material_event_count": 2}, {"event_count": 1},
        {"event_count": 1, "appm_unassessed": True},
        {"completeness_status": "LOW"}, {"appm_unassessed": True},
        {"no_direct_escape_inputs": True}, {"no_direct_escape_inputs": True,
                                            "appm_gene_status_present": True},
        {"b2m": True, "event_count": 4},
    ]
    outputs = [_risk(**case) for case in matrix]
    assert all(o in {"HIGH", "MEDIUM", "REVIEW_REQUIRED", "INCONCLUSIVE", "LOW"} for o in outputs)
    # HIGH beats MEDIUM beats REVIEW_REQUIRED beats INCONCLUSIVE beats LOW
    order = ["LOW", "INCONCLUSIVE", "REVIEW_REQUIRED", "MEDIUM", "HIGH"]
    assert order.index(_risk(b2m=True)) >= order.index(_risk(material_event_count=1))
    # the old first-formula MEDIUM-on-any-event path is gone: an event that
    # affects no candidate no longer claims MEDIUM
    assert _risk(event_count=2, appm_unassessed=False) == "REVIEW_REQUIRED"


# ---------------------------------------------------------------- D3-06a ----

def _row(i):
    return {
        "peptide_id": f"P{i}", "event_id": "E1", "sample_id": "S1",
        "hla_allele": "HLA-A*02:01", "evidence_rank": str(i),
        "evidence_track": "MISSENSE", "evidence_grade": "R3", "pareto_front": "1",
        "evidence_rank_key": f"key{i}", "consensus_action": "X",
        "recommended_next_steps": "", "consensus_trace": "t",
        "hard_failure": "no", "manual_review_required": "no",
    }


def test_event_output_flag_off_writes_full_set_not_empty():
    rows = [_row(1), _row(2), _row(3)]
    off = _event_output(rows, False)
    assert len(off) == 3
    assert all(row["peptide_count"] == "1" for row in off)
    assert all("no deduplication" in row["representative_selection_rule"] for row in off)


def test_event_output_flag_on_unchanged():
    rows = [_row(1), _row(2), _row(3)]
    on = _event_output(rows, True)
    assert len(on) == 1  # same event/sample/phase group
