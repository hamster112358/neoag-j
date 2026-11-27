#!/usr/bin/env python3
"""Self-test for ab_compare.py on constructed truth.

Reuses the known-answer fixture from tests/test_rna_isoform_evidence_pysam.py
(same BAM/VCF/GTF), so the expected outcome is known before the real H2009
BAM exists:

  ENST1 peptide, chr1:1050  allele-level CONFIRMED -> per-transcript LOW_SUPPORT
  ENST2 peptide, chr1:1050  CONFIRMED -> CONFIRMED (genuinely supported)
  ENST3 peptide, chr1:4050  zero coverage -> UNASSESSED in both arms
  ENST9 peptide, chr1:1050  transcript absent from the annotation ->
                            ARM_B_TX_NOT_EXONIC (explicitly not a zero)

Run: PYTHONPATH=src python3 benchmarks/isoform_rna_evidence/selftest_ab.py
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src"))


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


TESTS = load(REPO / "tests" / "test_rna_isoform_evidence_pysam.py", "ka_fixture")
AB = load(HERE / "ab_compare.py", "ab_compare")

RULES = REPO / "configs" / "ranking" / "sarcoma_evidence_consensus_v3_source_chain.toml"


def run_case() -> dict:
    tmp = Path(tempfile.mkdtemp(prefix="ab_selftest_"))
    fx = TESTS.build_fixture(tmp)
    allele = tmp / "allele.tsv"
    iso = tmp / "isoform.tsv"
    reads = tmp / "reads.tsv"
    TESTS.run_counter(fx, allele)
    TESTS.run_isoform(fx, iso, reads)

    peptides = tmp / "peptides.tsv"
    rows = [
        ("p_ens1", "G1", "chr1", 1050, "C", "T", "ENST1.4", "AAAAAAAAA"),
        ("p_ens2", "G1", "chr1", 1050, "C", "T", "ENST2.1", "BBBBBBBBB"),
        ("p_ens3", "G1", "chr1", 4050, "C", "T", "ENST3.1", "CCCCCCCCC"),
        ("p_ens9", "G1", "chr1", 1050, "C", "T", "ENST9.1", "DDDDDDDDD"),
    ]
    with open(peptides, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["peptide_id", "gene", "chrom", "pos", "ref", "alt",
                    "transcript_id", "mutant_peptide"])
        w.writerows(rows)

    out = tmp / "ab"
    AB.main(["--peptides", str(peptides), "--isoform-counts", str(iso),
             "--allele-counts", str(allele), "--rules", str(RULES),
             "--reads", str(reads), "--outdir", str(out)])
    summary = json.loads((out / "ab_summary.json").read_text())
    per = {r["peptide_id"]: r for r in
           csv.DictReader(open(out / "per_peptide_ab.tsv"), delimiter="\t")}
    return {"summary": summary, "per": per}


def main() -> int:
    got = run_case()
    per, summary = got["per"], got["summary"]
    failures = []

    def check(label, cond, detail=""):
        print(f"{'PASS' if cond else 'FAIL'} {label}{'' if cond else ' :: ' + str(detail)}")
        if not cond:
            failures.append(label)

    e1, e2, e3, e9 = (per[k] for k in ("p_ens1", "p_ens2", "p_ens3", "p_ens9"))
    check("ENST1 CONFIRMED -> LOW_SUPPORT",
          (e1["a_state"], e1["b_state"]) == ("RNA_CONFIRMED", "RNA_LOW_SUPPORT"),
          (e1["a_state"], e1["b_state"]))
    check("ENST1 gains CAP_RNA_LOW_COVERAGE",
          "CAP_RNA_LOW_COVERAGE" in e1["rna_caps_b"].split(";"), e1["rna_caps_b"])
    check("ENST2 stays CONFIRMED", e2["b_state"] == "RNA_CONFIRMED", e2["b_state"])
    check("ENST2 caps unchanged", e2["rna_caps_a"] == e2["rna_caps_b"],
          (e2["rna_caps_a"], e2["rna_caps_b"]))
    check("ENST3 zero coverage stays UNASSESSED",
          (e3["a_state"], e3["b_state"]) == ("RNA_UNASSESSED", "RNA_UNASSESSED"),
          (e3["a_state"], e3["b_state"]))
    check("ENST3 b depth is 0, not blank", e3["b_depth"] == "0", e3["b_depth"])
    check("ENST9 unannotated transcript is explicit",
          e9["arm_b_status"] == "ARM_B_TX_NOT_EXONIC", e9["arm_b_status"])
    check("summary: withdrawn=1 gained=0",
          (summary["supported_withdrawn"], summary["supported_gained"]) == (1, 0),
          (summary["supported_withdrawn"], summary["supported_gained"]))
    check("read level: 13 unique + 1 multi + 1 unassignable",
          (summary["read_level"]["unique"], summary["read_level"]["multi_isoform"],
           summary["read_level"]["unassignable"]) == (13, 1, 1), summary["read_level"])
    print(json.dumps({"failures": failures}))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
