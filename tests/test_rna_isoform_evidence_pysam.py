#!/usr/bin/env python3
"""Known-answer tests for scripts/rna_isoform_evidence_pysam.py.

Runs under pytest, and also standalone:
  PYTHONPATH=src python3 tests/test_rna_isoform_evidence_pysam.py
  (or: python3 -m pytest tests/test_rna_isoform_evidence_pysam.py -q)

The fixture is the smallest case where the deployed counter and the
isoform-specific script must disagree, and where the truth is known because
the reads were constructed.

Locus chr1:1050 (0-based anchor 1049) sits in exon 1, shared by two isoforms:
  T1 exons: [1000-1099] [2000-2099] [3000-3099]          (1-based, inclusive)
  T2 exons: [1000-1099]           [3000-3099]          (skips exon 2)

ALT reads (all carry T at 1050; query offset 50, read start 999):
  12  spliced 1->3            -> T2 molecules (cannot come from T1)
   1  spliced 1->2            -> T1 molecule
   1  unspliced (exon 1 only) -> compatible with BOTH  -> multi_isoform
   1  spliced 1->2.5k          -> novel junction, fits neither -> unassignable
REF reads (carry C at 1050):
   8  spliced 1->2->3          -> T1 molecules

Constructed truth:
  arm A (deployed counter)  : alt=15 ref=8 depth=23  -> RNA_CONFIRMED grade 3
  arm B / ENST1              : alt=2  ref=8 depth=10  -> RNA_LOW_SUPPORT
  arm B / ENST2              : alt=13 ref=0 depth=13  -> RNA_CONFIRMED grade 3
  read classes               : unique=13, multi_isoform=1, unassignable=1

Control site chr1:4050 sits in ENST3's first exon with zero read coverage:
  -> TRANSCRIPT_NO_COVERAGE, and the production ladder must read that as
     RNA_UNASSESSED (assessed False), never as RNA_NEGATIVE.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import subprocess
import sys
import tempfile
import types
from pathlib import Path

import pysam

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "rna_isoform_evidence_pysam.py"
COUNTER = REPO / "scripts" / "rna_allele_counts_pysam.py"

sys.path.insert(0, str(REPO / "src"))
from neoag.evidence_states import derive_rna_support  # noqa: E402
from neoag.adapters.rna_vaf import load_rna_vaf_support, choose_rna_vaf_support  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "iso_script", REPO / "scripts" / "rna_isoform_evidence_pysam.py")
ISO = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ISO)
load_or_build_exons = ISO.load_or_build_exons

RULES = {"rna": {"snv_min_alt_reads": 3, "snv_min_vaf": 0.02,
                 "snv_min_evaluable_depth": 10}}

# GTF exons written 1-based inclusive -> stored 0-based half-open
T1_EXONS = [(999, 1099), (1999, 2099), (2999, 3099)]    # GTF 1000-1099, 2000-2099, 3000-3099
T2_EXONS = [(999, 1099), (2999, 3099)]               # skips exon 2
T3_EXONS = [(3999, 4099), (4999, 5099)]               # far away, zero-coverage control
ANCHOR0 = 1049                                      # chr1:1050 C>T
OFFSET = ANCHOR0 - 999                              # 50: query offset of the anchor


def _block_cigar(blocks):
    """(reference_start, blocks) -> [(op, length)] M/N CIGAR (no indels/soft clips)."""
    cig = []
    prev_end = None
    for i, (s, e) in enumerate(blocks):
        if i:
            cig.append((3, s - prev_end))
        cig.append((0, e - s))
        prev_end = e
    return cig


def _read(start, blocks, base, name):
    """A 100 nt/blocks*... splice-aware read: every M base ACGT, anchor base set."""
    seq = []
    for (s, e) in blocks:
        seq.extend("ACGT" * ((e - s) // 4))
        if s <= ANCHOR0 < e:
            seq[ANCHOR0 - s] = base
    seq = "".join(seq)
    seg = pysam.AlignedSegment()
    seg.query_name = name
    seg.query_sequence = seq
    seg.flag = 0
    seg.reference_id = 0
    seg.reference_start = start
    seg.mapping_quality = 60
    seg.cigartuples = _block_cigar(blocks)
    seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    seg.set_tag("NM", 0)
    return seg


def build_fixture(tmp: Path) -> dict:
    gtf = tmp / "mini.gtf"
    rows = [("ENST1", "chr1", T1_EXONS), ("ENST2", "chr1", T2_EXONS),
            ("ENST3", "chr1", T3_EXONS)]
    with open(gtf, "w") as fh:
        fh.write("##description: test\n")
        for tx, contig, exons in rows:
            for s, e in exons:
                fh.write(f"{contig}\ttest\texon\t{s + 1}\t{e}\t.\t+\t.\t"
                         f"gene_id \"G1\"; transcript_id \"{tx}\";\n")

    vcf = tmp / "mini.vcf"
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##contig=<ID=chr1,length=248956422>\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write("chr1\t1050\t.\tC\tT\t.\tPASS\t.\n")
        fh.write("chr1\t4050\t.\tC\tT\t.\tPASS\t.\n")   # zero-coverage control

    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 248956422}]}
    reads = []
    # 12 ALT T2 molecules: exon1 -> exon3 (skips exon 2)
    for i in range(12):
        reads.append(_read(999, [(999, 1099), (2999, 3099)], "T", f"t2alt{i}"))
    # 1 ALT T1 molecule: exon1 -> exon2
    reads.append(_read(999, [(999, 1099), (1999, 2099)], "T", "t1alt0"))
    # 1 multi-isoform ALT molecule: exon1 only, no junction evidence
    reads.append(_read(999, [(999, 1099)], "T", "multalt0"))
    # 1 novel-junction ALT molecule: exon1 -> 2500 (not in any transcript)
    reads.append(_read(999, [(999, 1099), (2499, 2599)], "T", "novelalt0"))
    # 8 REF T1 molecules: exon1 -> exon2 -> exon3
    for i in range(8):
        reads.append(_read(999, [(999, 1099), (1999, 2099), (2999, 3099)], "C", f"t1ref{i}"))
    reads.sort(key=lambda r: r.reference_start)

    bam = tmp / "mini.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(bam))
    return {"gtf": gtf, "vcf": vcf, "bam": bam}


def run_counter(fx: dict, out: Path) -> list[dict]:
    subprocess.run([sys.executable, str(COUNTER), "--somatic-vcf", str(fx["vcf"]),
                    "--rna-bam", str(fx["bam"]), "--output-tsv", str(out),
                    "--expected-build", "GRCh38"], check=True, capture_output=True)
    return list(csv.DictReader(open(out), delimiter="\t"))


def run_isoform(fx: dict, out: Path, reads: Path) -> list[dict]:
    subprocess.run([sys.executable, str(SCRIPT), "--somatic-vcf", str(fx["vcf"]),
                    "--rna-bam", str(fx["bam"]), "--gtf", str(fx["gtf"]),
                    "--output-tsv", str(out), "--reads-tsv", str(reads),
                    "--expected-build", "GRCh38"], check=True, capture_output=True)
    return list(csv.DictReader(open(out), delimiter="\t"))


def _row(rows, **kw):
    for r in rows:
        if all(str(r.get(k)) == str(v) for k, v in kw.items()):
            return r
    raise AssertionError(f"no row {kw}")


def _results(tmp: Path):
    fx = build_fixture(tmp)
    allele = run_counter(fx, tmp / "allele.tsv")
    iso = run_isoform(fx, tmp / "iso.tsv", tmp / "reads.tsv")
    return {"fx": fx, "allele": allele, "iso": iso,
            "reads": list(csv.DictReader(open(tmp / "reads.tsv"), delimiter="\t")),
            "tmp": tmp}


def test_deployed_counter_is_blind_to_isoform(res):
    """Arm A: one number per allele, identical for every transcript."""
    r = _row(res["allele"], chrom="chr1", pos="1050")
    assert r["rna_alt_reads"] == "15"
    assert r["rna_ref_reads"] == "8"
    assert r["rna_depth"] == "23"
    assert r["count_status"] == "ASSESSED"
    # the deployed table has no transcript column at all
    assert "transcript" not in r


def test_deployed_counter_confirms_both_isoforms(res):
    """The limitation: allele-level support is CONFIRMED for T1 and T2 alike."""
    r = _row(res["allele"], chrom="chr1", pos="1050")
    st = derive_rna_support(r, RULES)
    assert st["state"] == "RNA_CONFIRMED"
    assert st["grade"] == 3          # 15 reads >= 2x3


def test_production_adapter_is_transcript_blind(res):
    """Proof of the limitation at the consumer: choose_rna_vaf_support()
    returns the identical evidence for a T1 peptide row and a T2 peptide row."""
    ext = load_rna_vaf_support(str(res["tmp"] / "allele.tsv"))
    row_t1 = {"chrom": "chr1", "pos": "1050", "ref": "C", "alt": "T",
              "transcript": "ENST1"}
    row_t2 = {"chrom": "chr1", "pos": "1050", "ref": "C", "alt": "T",
              "transcript": "ENST2"}
    s1 = choose_rna_vaf_support(row_t1, ext, "raw")
    s2 = choose_rna_vaf_support(row_t2, ext, "raw")
    assert s1 is s2
    assert s1.rna_alt_reads == "15" and s1.rna_depth == "23"


def test_isoform_counts_match_constructed_truth(res):
    t1 = _row(res["iso"], chrom="chr1", pos="1050", transcript="ENST1")
    t2 = _row(res["iso"], chrom="chr1", pos="1050", transcript="ENST2")
    assert (t1["rna_alt_reads_tx"], t1["rna_ref_reads_tx"], t1["rna_depth_tx"]) == ("2", "8", "10")
    assert (t2["rna_alt_reads_tx"], t2["rna_ref_reads_tx"], t2["rna_depth_tx"]) == ("13", "0", "13")
    # unique/multi/unassignable classes
    assert t1["alt_unique_tx"] == "1" and t1["alt_multi_tx"] == "1"
    assert t2["alt_unique_tx"] == "12" and t2["alt_multi_tx"] == "1"
    # the novel-junction read supports neither and is not silently dropped
    assert t1["alt_unassignable"] == "1" and t2["alt_unassignable"] == "1"
    assert t1["alt_reads_total"] == "15" and t2["alt_reads_total"] == "15"


def test_isoform_states_are_the_honest_ones(res):
    t1 = _row(res["iso"], chrom="chr1", pos="1050", transcript="ENST1")
    t2 = _row(res["iso"], chrom="chr1", pos="1050", transcript="ENST2")
    s1 = derive_rna_support({"rna_alt_reads": t1["rna_alt_reads_tx"],
                             "rna_depth": t1["rna_depth_tx"],
                             "rna_vaf": t1["rna_vaf_tx"],
                             "rna_count_status": t1["count_status"]}, RULES)
    s2 = derive_rna_support({"rna_alt_reads": t2["rna_alt_reads_tx"],
                             "rna_depth": t2["rna_depth_tx"],
                             "rna_vaf": t2["rna_vaf_tx"],
                             "rna_count_status": t2["count_status"]}, RULES)
    assert s1["state"] == "RNA_LOW_SUPPORT"     # 2 reads, below the 3-read threshold
    assert s2["state"] == "RNA_CONFIRMED"


def test_zero_coverage_is_unassessed_not_negative(res):
    """ENST3's exon contains the control site but no read covers it."""
    r = _row(res["iso"], chrom="chr1", pos="4050", transcript="ENST3")
    assert r["count_status"] == "ASSESSED"
    assert r["rna_depth_tx"] == "0"
    assert r["tx_error"] == "TRANSCRIPT_NO_COVERAGE"
    st = derive_rna_support({"rna_alt_reads": r["rna_alt_reads_tx"],
                             "rna_depth": r["rna_depth_tx"],
                             "rna_vaf": "",
                             "rna_count_status": "TRANSCRIPT_NO_COVERAGE"}, RULES)
    assert st["state"] == "RNA_UNASSESSED"
    assert st["assessed"] is False


def test_read_level_assignment_classes(res):
    reads = [r for r in res["reads"]
             if r["pos"] == "1050" and r["allele"] == "ALT"]
    assert len(reads) == 15
    assert sum(1 for r in reads if r["assignment"] == "unique") == 13
    assert sum(1 for r in reads if r["assignment"] == "multi_isoform") == 1
    assert sum(1 for r in reads if r["assignment"] == "unassignable") == 1
    novel = [r for r in reads if r["assignment"] == "unassignable"][0]
    assert novel["compatible_transcripts"] == ""
    multi = [r for r in reads if r["assignment"] == "multi_isoform"][0]
    assert set(multi["compatible_transcripts"].split(";")) == {"ENST1", "ENST2"}


def test_merged_annotation_first_file_wins(res, tmp_path):
    tmp = Path(tmp_path)
    """Second --gtf only fills gaps; a conflicting ENST1 chain must not be used."""
    alt_gtf = tmp / "mini_alt.gtf"
    with open(alt_gtf, "w") as fh:
        fh.write("##description: conflicting release\n")
        for s, e in [(999, 1099), (2499, 2599), (2999, 3099)]:   # ENST1 3 exons here
            fh.write(f"chr1\ttest\texon\t{s + 1}\t{e}\t.\t+\t.\t"
                     f'gene_id "G1"; transcript_id "ENST1.1";\n')
    ns = types.SimpleNamespace(
        gtf=[tmp / "mini.gtf", alt_gtf], exon_cache=tmp / "cache.tsv")
    chains, stats = load_or_build_exons(ns, {"chr1"})
    assert stats[1]["conflicting_chain_kept_first"] == 1
    assert chains["ENST1"]["exons"] == T1_EXONS   # first file's chain survived
    assert len(chains) == 3      # the second file added nothing new


def test_short_alignment_gap_is_not_a_splice_junction(res):
    """A 1-29 bp D inside an exon is an indel, not an intron.

    Real long reads carry such gaps (chr1:1313843 example: 834M4I211M1D657M1D
    331M1I129M1D1095M1279N381M).  Before the fix each one was required to sit
    inside a transcript intron, which no 1 bp D can, so 70.8% of mutant reads
    at that locus were called unassignable.
    """
    exons = [(999, 1099), (2999, 3099)]                    # one isoform: exon1, exon3
    blocks = ((999, 1060), (1062, 1099), (2999, 3099))     # 2 bp D inside exon 1
    assert ISO.compatible(blocks, ANCHOR0, exons, 30) is True
    # with the merge disabled the same read is (wrongly) unavoidable-unassignable
    assert ISO.compatible(blocks, ANCHOR0, exons, 1) is False
    # a >=30 bp gap inside the exon is still treated as a junction
    assert ISO.compatible(((999, 1049), (1079, 1099), (2999, 3099)),
                          ANCHOR0, exons, 30) is False
    assert ISO.merge_short_gaps(blocks, 30) == ((999, 1099), (2999, 3099))


def test_exonic_but_no_candidate_is_labelled(res):
    """Anchor exonic in annotated transcripts but in no candidate transcript."""
    tmp = res["tmp"]
    cand = tmp / "cand_only_enst3.txt"
    cand.write_text("ENST3\n")
    out = tmp / "iso_nocand.tsv"
    subprocess.run([sys.executable, str(SCRIPT), "--somatic-vcf", str(res["fx"]["vcf"]),
                    "--rna-bam", str(res["fx"]["bam"]), "--gtf", str(res["fx"]["gtf"]),
                    "--transcripts", str(cand),
                    "--output-tsv", str(out), "--expected-build", "GRCh38"],
                   check=True, capture_output=True)
    rows = {r["pos"]: r for r in csv.DictReader(open(out), delimiter="\t")}
    r = rows["1050"]
    assert r["count_status"] == "NO_CANDIDATE_TX_AT_ANCHOR"
    assert r["n_tx_exonic_at_anchor"] == "2"     # ENST1 and ENST2 are exonic there
    assert "candidate transcripts" in r["tx_error"]
    assert rows["4050"]["count_status"] == "ASSESSED"   # ENST3 is a candidate there


if __name__ == "__main__":
    # stdlib runner: pytest is not installed in the neoag-tools env, and this
    # check must stay runnable there beside pysam.
    import inspect

    res = _results(Path(tempfile.mkdtemp(prefix="isoform_ka_")))
    failures = 0
    checks = [(name, fn) for name, fn in sorted(globals().items())
              if name.startswith("test_") and callable(fn)]
    for name, fn in checks:
        try:
            fn(res, res["tmp"]) if len(inspect.signature(fn).parameters) == 2 else fn(res)
            print(f"PASS {name}")
        except Exception as exc:  # noqa: BLE001
            failures += 1
            print(f"FAIL {name}: {type(exc).__name__}: {exc}")
    print(json.dumps({"total": len(checks), "failures": failures}))
    sys.exit(1 if failures else 0)
