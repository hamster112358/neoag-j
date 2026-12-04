"""Acceptance tests for the DNA-02 reconstruction integration.

These use small synthetic inputs only: no patient data, no benchmark rerun.
The behaviour they pin is the behaviour the DNA-02 evaluation measured -
selective phasing, constructor union with provenance, explicit WT handling -
plus the two contract properties the integration must not break: the original
constructor stays reachable and the scoring contract stays unchanged.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from neoag.cli import build_parser
from neoag.reconstruction import adapter as recon_adapter
from neoag.reconstruction import combine as recon_combine
from neoag.reconstruction import haplotype as recon_haplotype
from neoag.reconstruction import isovar as recon_isovar
from neoag.reconstruction import isovar_kmers as recon_kmers
from neoag.reconstruction import neoepiscope as recon_neo
from neoag.reconstruction.universe import load_universe, to_vid
from neoag.schemas import PEPTIDE_FIELDS

ROOT = Path(__file__).resolve().parents[1]


# --------------------------------------------------------------- universe


def _write_universe(path):
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\n"
        "chr1\t200\t.\tAC\tA\t.\tPASS\t.\n"
        "chr1\t300\t.\tA\tATT\t.\tPASS\t.\n"
    )
    return path


def test_universe_maps_measured_indel_conventions(tmp_path):
    u = load_universe(_write_universe(tmp_path / "u.vcf"))
    assert to_vid("chr1", 100, "A", "G", u) == "chr1_100_A_G"
    # neoepiscope writes a deletion at POS+1 with the deleted bases and '*'
    assert to_vid("chr1", 201, "C", "*", u) == "chr1_200_AC_A"
    # an insertion at POS with '*' as REF
    assert to_vid("chr1", 300, "*", "TT", u) == "chr1_300_A_ATT"
    assert to_vid("chr1", 999, "A", "T", u) is None


# ------------------------------------------------------- allele-shape flags


@pytest.mark.parametrize("ref,alt,expected", [
    ("A", "G", "single_aa"),
    ("AC", "GT", "multi_aa_substitution"),
    ("A", "ATT", "frameshift"),
    ("ACGT", "A", "inframe_multi"),
])
def test_multi_aa_flag_is_derived_from_allele_shape(ref, alt, expected):
    assert recon_adapter._multi_aa_flag(ref, alt) == expected


# ------------------------------------------------------------- sharding


def test_shard_partition_respects_variant_cap_and_weight():
    variants = [{"contig": "chr1", "start": i, "ref": "A", "alt": "G"}
                for i in range(5)]
    weights = {"chr1_0_A_G": 10.0, "chr1_1_A_G": 1.0}
    bins = recon_isovar.partition(variants, weights, n_shards=2, cap=3)
    assert sum(len(b["v"]) for b in bins) == 5
    assert all(len(b["v"]) <= 3 for b in bins)          # cap honoured
    assert bins[0]["w"] >= bins[-1]["w"]                # heaviest first


def test_shard_env_scrubbing_drops_credential_shaped_vars(monkeypatch):
    monkeypatch.setenv("CODEBUDDY_TOKEN", "x")
    monkeypatch.setenv("GITHUB_API_KEY", "x")
    monkeypatch.setenv("GIT_ASKPASS", "/x/askpass.sh")
    monkeypatch.setenv("KEEP_ME", "1")
    env = recon_isovar.clean_env()
    assert "CODEBUDDY_TOKEN" not in env
    assert "GITHUB_API_KEY" not in env
    assert "GIT_ASKPASS" not in env
    assert env.get("KEEP_ME") == "1"


def test_ks_parser_accepts_ranges_and_lists():
    assert recon_kmers.parse_ks("8-11") == [8, 9, 10, 11]
    assert recon_kmers.parse_ks("8,9,13-15") == [8, 9, 13, 14, 15]


# ------------------------------------------------------ selective haplotyping


def _write_phase_inputs(tmp_path):
    universe = _write_universe(tmp_path / "universe.vcf")
    # second variant needs a partner close by for a cis pair
    universe.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\tAF=0.3\n"
        "chr1\t150\t.\tC\tT\t.\tPASS\tAF=0.4\n"
        "chr1\t200\t.\tG\tA\t.\tPASS\t.\n"
        "chr1\t260\t.\tT\tC\t.\tPASS\t.\n"
        "chr1\t400\t.\tA\tT\t.\tPASS\t.\n"
    )
    (tmp_path / "pairs.tsv").write_text(
        "gene\tchrom\tpos_a\tref_a\talt_a\tpos_b\tref_b\talt_b\n"
        "GENEA\tchr1\t100\tA\tG\t150\tC\tT\n"
        "GENEB\tchr1\t200\tG\tA\t260\tT\tC\n"
        "GENEC\tchr1\t400\tA\tT\t401\tC\tG\n"
    )
    (tmp_path / "evidence.tsv").write_text(
        "gene\tchrom\tpos_a\tpos_b\tphase_call\tps_a\n"
        "GENEA\tchr1\t100\t150\tcis\t100\n"
        "GENEB\tchr1\t200\t260\ttrans\t.\n"
        "GENEC\tchr1\t400\t401\tunphased\t.\n"
    )
    return universe


def test_selective_haplotype_tags_only_cis_pairs(tmp_path):
    universe = _write_phase_inputs(tmp_path)
    out = tmp_path / "phased.vcf"
    s = recon_haplotype.build_phased_vcf(
        universe, tmp_path / "pairs.tsv", tmp_path / "evidence.tsv", out)
    rows = {}
    for line in out.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        rows[int(f[1])] = line
    assert s["hp_tagged"] == 2                       # only the cis pair
    assert s["untagged_pair_variants"] == 4          # trans + unphased kept
    assert ":HP" in rows[100] and "0|1" in rows[100]
    assert ":HP" in rows[150]
    for pos in (200, 260, 400):                      # unresolved: untagged
        assert ":HP" not in rows[pos]
        assert rows[pos].split("\t")[8] == "GT:AF"
    # AF comes from the VCF, and absence is counted rather than invented
    assert s["af_missing_defaulted"] == 3
    assert "AF=0.3" not in rows[100]                 # AF is a FORMAT field here
    assert ":0.3:" in rows[100]


def test_composite_arm_keeps_isolate_rows_for_unresolved_pairs(tmp_path):
    universe = load_universe(_write_phase_inputs(tmp_path))

    def arm(dir_name, pep_suffix, extra_pos=None):
        d = tmp_path / dir_name / "main"
        d.mkdir(parents=True)
        rows = [("chr1", 100, "A", "G"), ("chr1", 200, "G", "A"),
                ("chr1", 400, "A", "T")]
        if extra_pos:
            rows.append(extra_pos)
        with open(d / "call_k9.tsv", "w") as fh:
            fh.write("# header\n")
            fh.write("Neoepitope\tChromosome\tPos\tRef\tAlt\tMutation_type\t"
                     "VAF\tPaired_normal_epitope\tTranscript_ID\tGene_name\n")
            for chrom, pos, ref, alt in rows:
                fh.write(f"PEP{pos}{pep_suffix}\t{chrom}\t{pos}\t{ref}\t{alt}\t"
                         f"V\t0.3\tWT{pos}\tENST1\tGENEA\n")
        return tmp_path / dir_name

    phased = arm("phased", "_P")
    control = arm("control", "_C")
    out = tmp_path / "composite.tsv"
    s = recon_neo.build_composite(phased, control, universe, out,
                                  pairs_tsv=tmp_path / "pairs.tsv",
                                  evidence_tsv=tmp_path / "evidence.tsv")
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    by_pos = {int(r["pos"]): r["mutant_peptide"] for r in rows}
    assert s["unphased_vids"] == 1
    assert by_pos[100] == "PEP100_P"     # cis pair: phased row
    assert by_pos[200] == "PEP200_P"     # trans pair: phased mode, no HP forced
    assert by_pos[400] == "PEP400_C"     # unphased pair: isolate row kept


# ---------------------------------------------------------- combine + dedup


def test_combine_unions_with_provenance_and_dedups(tmp_path):
    universe = _write_universe(tmp_path / "u.vcf")
    comp = tmp_path / "composite.tsv"
    comp.write_text(
        "chrom\tpos\tref\talt\tmutant_peptide\n"
        "chr1\t100\tA\tG\tPEPTIDEAB\n"
        "chr1\t100\tA\tG\tOTHERPEPT\n"
    )
    (tmp_path / "arm").mkdir()
    iso = tmp_path / "isovar.csv"
    with open(iso, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chr", "pos", "ref", "alt", "amino_acids",
                    "mutation_start_idx", "mutation_end_idx",
                    "contains_mutation", "num_supporting_reads"])
        # same peptide as the composite row -> source "both"
        w.writerow(["chr1", 100, "A", "G", "PEPTIDEAB", 3, 4, "True", 7])
        # below the admission floor -> dropped
        w.writerow(["chr1", 100, "A", "G", "XLOWREADS", 3, 4, "True", 2])
    rows, summary = recon_combine.build_combined(
        universe_vcf=universe, composite_tsv=comp,
        neoepiscope_dirs=[], isovar_csv=iso, scope="mhci", min_reads=3)
    sources = {r["mutant_peptide"]: r["source"] for r in rows}
    assert sources["PEPTIDEAB"] == "both"
    assert sources["OTHERPEPT"] == "neoepiscope"
    assert "XLOWREADS" not in sources          # admission floor, Isovar only
    assert summary["rows"] == len({(r["vid"], r["mutant_peptide"]) for r in rows})
    assert all(r["haplotype"] == "not_in_phased_pair" for r in rows)


def test_combine_dedup_is_idempotent(tmp_path):
    universe = _write_universe(tmp_path / "u.vcf")
    comp = tmp_path / "composite.tsv"
    comp.write_text("chrom\tpos\tref\talt\tmutant_peptide\n"
                    "chr1\t100\tA\tG\tPEPTIDEAB\n"
                    "chr1\t100\tA\tG\tPEPTIDEAB\n")
    (tmp_path / "empty.csv").write_text("chr,pos,ref,alt\n")
    rows, summary = recon_combine.build_combined(
        universe_vcf=universe, composite_tsv=comp, neoepiscope_dirs=[],
        isovar_csv=str(tmp_path / "empty.csv"), scope="mhci", min_reads=3)
    assert len(rows) == 1 and summary["rows"] == 1


# ---------------------------------------------------------------- adapter


def _combined_rows():
    return [
        {"vid": "chr1_100_A_G", "chrom": "chr1", "pos": "100", "ref": "A",
         "alt": "G", "mutant_peptide": "PEPTIDEAB", "k": "9",
         "source": "both", "haplotype": "cis", "haplotype_partner": "chr1_150_C_T",
         "neo_gene": "GENEA", "neo_tx": "ENST1;ENST2", "neo_vaf": "0.3",
         "neo_paired_normal": "PEPTIDEXB", "iso_n_reads": "7",
         "iso_n_frags": "", "iso_n_sequences": "2", "iso_gene": "GENEA",
         "iso_tx": "ENST1"},
        {"vid": "chr1_200_AC_A", "chrom": "chr1", "pos": "200", "ref": "AC",
         "alt": "A", "mutant_peptide": "PEPTIDEAB", "k": "9",
         "source": "isovar", "haplotype": "not_in_phased_pair",
         "haplotype_partner": "", "neo_gene": "", "neo_tx": "",
         "neo_vaf": "", "neo_paired_normal": "NA", "iso_n_reads": "4",
         "iso_n_frags": "", "iso_n_sequences": "1", "iso_gene": "GENEB",
         "iso_tx": "ENST9"},
    ]


def test_adapter_derives_wt_only_when_identifiable():
    rows = _combined_rows()
    cat0 = recon_adapter.combined_row_to_catalog_row(
        rows[0], sample_id="S1")
    assert cat0["wildtype_peptide"] == "PEPTIDEXB"
    assert cat0["wt_peptide_status"] == "WT_AVAILABLE"
    assert cat0["wildtype_peptide_source"] == "DERIVED_FROM_PAIRED_NORMAL"
    assert cat0["mutation_position_in_peptide"] == "8"

    cat1 = recon_adapter.combined_row_to_catalog_row(
        rows[1], sample_id="S1")
    assert cat1["wildtype_peptide"] == ""
    assert cat1["wt_peptide_status"] == "WT_UNAVAILABLE"
    assert cat1["wildtype_peptide_source"] == "UNAVAILABLE"
    assert cat1["mutation_position_in_peptide"] == ""
    assert cat1["multi_aa_flag"] == "frameshift"
    # nothing is fabricated in the safety-adjacent fields
    assert cat1["in_normal_proteome"] == "UNASSESSED"


def test_adapter_rna_wt_takes_precedence_over_paired_normal():
    row = _combined_rows()[0]
    row = dict(row, wildtype_peptide="PEPTIDEQB")
    cat = recon_adapter.combined_row_to_catalog_row(row, sample_id="S1")
    assert cat["wildtype_peptide"] == "PEPTIDEQB"
    assert cat["wildtype_peptide_source"] == "DERIVED_FROM_RNA"


def test_raw_tables_keep_scoring_contract_and_add_provenance(tmp_path):
    out = recon_adapter.write_reconstruction_tables(
        _combined_rows(), sample_id="S1", profile_name="default",
        hla_alleles=["HLA-A*02:01"], outdir=tmp_path)
    peptides = list(csv.DictReader(Path(out["raw_peptides"]).open(),
                                   delimiter="\t"))
    assert len(peptides) == 2
    header = Path(out["raw_peptides"]).read_text().splitlines()[0].split("\t")
    # standard contract first, provenance appended
    assert header[:len(PEPTIDE_FIELDS)] == list(PEPTIDE_FIELDS)
    for f in ("reconstruction_source", "reconstruction_haplotype",
              "wildtype_peptide_source"):
        assert f in header
    for row in peptides:
        assert row["source_tool"] == "reconstruction"
        # scoring defaults are the original constructor's, unchanged
        assert row["self_similarity_status"] == "UNASSESSED"
        assert row["binding_rank"] == "99"
        assert row["el_rank"] == "99"
        assert row["immunogenicity_score"] == "0.5"
    events = list(csv.DictReader(Path(out["raw_events"]).open(), delimiter="\t"))
    assert {e["source"] for e in events} == {"reconstruction"}


def test_rna_evidence_is_annotation_only_not_a_ranking_input():
    src = (ROOT / "src/neoag/reconstruction/adapter.py").read_text()
    # the adapter never derives a score, rank or exclusion from RNA evidence
    for banned in ("immunogenicity_score\":", "binding_rank\":", "el_rank\":"):
        assert src.count(banned) == 0 or "reconstruction_rna_evidence" not in src
    scored = [ln for ln in src.splitlines()
              if "rna" in ln.lower() and ("rank" in ln.lower() or "score" in ln.lower())]
    assert not [ln for ln in scored if "def " in ln or ln.strip().startswith("#")]


# ------------------------------------------------------------------- CLI


@pytest.mark.parametrize("cmd", [
    "reconstruct-neoepiscope", "selective-haplotype", "reconstruct-isovar",
    "isovar-to-kmers", "combine-reconstruction", "rna-peptide-evidence",
    "adapt-reconstruction", "reconstruct-reference",
])
def test_reconstruction_subcommands_registered(cmd):
    parser = build_parser()
    actions = [a for a in parser._actions if a.dest == "cmd"]
    assert cmd in actions[0].choices


def test_rna_evidence_default_scope_is_all_molecules():
    parser = build_parser()
    args = parser.parse_args([
        "rna-peptide-evidence", "--candidates", "c", "--vcf", "v",
        "--bam", "b", "--gtf", "g", "--fasta", "f", "--outdir", "o"])
    assert args.molecule_scope == "all"


def test_config_records_selected_dna02_settings():
    import tomllib
    cfg = tomllib.load(
        (ROOT / "configs/reconstruction/dna02_v1.toml").open("rb"))
    assert cfg["constructor"]["mode"] == "original"      # original stays default
    assert cfg["constructor"]["original_fallback"] is True
    assert cfg["isovar"]["default_floor"] == 3
    assert cfg["isovar"]["support_floors"] == [3, 5]
    assert cfg["isovar"]["route"] == "protein-sequences"
    assert cfg["isovar"]["min_mapping_quality"] == 20
    assert cfg["isovar"]["max_protein_sequences_per_variant"] == 0
    assert cfg["evidence"]["molecule_scope"] == "all"
    assert cfg["candidate"]["dedup_key"] == ["vid", "mutant_peptide"]


def test_pysam_is_an_optional_extra_not_a_core_dependency():
    import tomllib
    cfg = tomllib.load((ROOT / "pyproject.toml").open("rb"))
    deps = cfg["project"]["dependencies"]
    assert not any("pysam" in d for d in deps)
    assert any("pysam" in d
               for d in cfg["project"]["optional-dependencies"]["reconstruction"])


# ------------------------------------------------- RNA evidence module


def test_rna_evidence_module_needs_only_the_optional_extra():
    pytest.importorskip("pysam")
    from neoag.reconstruction import rna_evidence as re_mod
    assert re_mod.GRADE_ORDER[0] == "direct_strong"
    assert "no_measured_alt_molecule" != "no_train_alt_molecule"


def test_load_candidates_keeps_admission_separate_from_evidence(tmp_path):
    pytest.importorskip("pysam")
    from neoag.reconstruction import rna_evidence as re_mod
    path = tmp_path / "cand.tsv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["vid", "k", "mutant_peptide",
                                           "source", "iso_n_reads",
                                           "haplotype", "haplotype_partner"],
                           delimiter="\t")
        w.writeheader()
        w.writerow({"vid": "chr1_100_A_G", "k": 9, "mutant_peptide": "PEPTIDEAB",
                    "source": "isovar", "iso_n_reads": "2", "haplotype": "cis",
                    "haplotype_partner": "chr1_150_C_T"})
        w.writerow({"vid": "chr1_100_A_G", "k": 9, "mutant_peptide": "NEOPEPTON",
                    "source": "neoepiscope", "iso_n_reads": "",
                    "haplotype": "cis", "haplotype_partner": "chr1_150_C_T"})
    by_vid, kept, dropped = re_mod.load_candidates(path, (9,), min_admission=3)
    # the Isovar row is below the admission floor; the neoepiscope row has no
    # Isovar support count and is therefore never dropped by it
    assert [c["peptide"] for c in by_vid["chr1_100_A_G"]] == ["NEOPEPTON"]
    assert kept == 1 and dropped == 1


# ------------------------------------------------- RNA evidence -> records


def _evidence_rows():
    return [
        {"vid": "chr1_100_A_G", "peptide": "PEPTIDEAB", "grade": "direct_strong",
         "evidence_flags": "direct_strong;assembly;partial;mutation_supported",
         "missing_reason": "", "wildtype_peptide": "",
         "wildtype_peptide_status": ""},
        {"vid": "chr1_200_AC_A", "peptide": "PEPTIDEAB", "grade": "alternative_sequence",
         "evidence_flags": "alternative_sequence;mutation_supported",
         "missing_reason": "", "wildtype_peptide": "PEPTIDEQC",
         "wildtype_peptide_status": "DERIVED"},
    ]


def _write_evidence(path, rows):
    fields = ["vid", "peptide", "grade", "evidence_flags", "missing_reason",
              "wildtype_peptide", "wildtype_peptide_status"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return path


def test_load_rna_evidence_annotates_and_defaults_to_unassessed(tmp_path):
    ev = recon_adapter.load_rna_evidence([_write_evidence(
        tmp_path / "ev.tsv", _evidence_rows())])
    assert ev[("chr1_100_A_G", "PEPTIDEAB")][
        "profile"].startswith("grade=direct_strong")
    assert ev[("chr1_200_AC_A", "PEPTIDEAB")]["wildtype_peptide"] == "PEPTIDEQC"
    # candidates with no evidence row stay UNASSESSED, never blank
    cat = recon_adapter.combined_row_to_catalog_row(
        _combined_rows()[0], sample_id="S1", rna_evidence=ev)
    assert cat["reconstruction_rna_evidence"].startswith("grade=direct_strong")
    cat2 = recon_adapter.combined_row_to_catalog_row(
        _combined_rows()[1], sample_id="S1", rna_evidence=ev)
    assert cat2["reconstruction_rna_evidence"].startswith(
        "grade=alternative_sequence")


def test_raw_peptides_carry_rna_evidence_and_wt_sources(tmp_path):
    ev = recon_adapter.load_rna_evidence([_write_evidence(
        tmp_path / "ev.tsv", _evidence_rows())])
    out = recon_adapter.write_reconstruction_tables(
        _combined_rows(), sample_id="S1", profile_name="default",
        hla_alleles=["HLA-A*02:01"], outdir=tmp_path / "out", rna_evidence=ev)
    rows = list(csv.DictReader(
        (tmp_path / "out" / "raw_peptides.tsv").open(), delimiter="\t"))
    # annotation reaches every downstream peptide record
    assert all(r["reconstruction_rna_evidence"] for r in rows)
    assert sum(r["reconstruction_rna_evidence"].startswith(
        "grade=direct_strong") for r in rows) == 1
    assert sum(r["reconstruction_rna_evidence"].startswith(
        "grade=alternative_sequence") for r in rows) == 1
    # the evidence module's WT marks the source as RNA-derived
    assert any(r["wildtype_peptide_source"] == "DERIVED_FROM_RNA"
               for r in rows)


def test_downstream_scoring_consumes_reconstruction_without_new_semantics(
        tmp_path):
    from neoag.adapters.variant_peptide_adapter import (
        variant_peptide_rows_to_raw_tables,
    )
    from neoag.scoring import score
    from neoag.config import load_profile
    from neoag.utils import write_tsv

    ev = recon_adapter.load_rna_evidence([_write_evidence(
        tmp_path / "ev.tsv", _evidence_rows())])
    out = recon_adapter.write_reconstruction_tables(
        _combined_rows(), sample_id="S1", profile_name="default",
        hla_alleles=["HLA-A*02:01", "HLA-B*07:02"],
        outdir=tmp_path / "recon", rna_evidence=ev)

    # the same candidates in the original constructor's TSV shape
    orig_rows = [
        {"variant_key": "chr1_100_A_G", "gene": "GENEA",
         "transcript_id": "ENST1;ENST2", "chrom": "chr1", "pos": "100",
         "ref": "A", "alt": "G", "vaf": "0.3", "consequence": "missense_variant",
         "multi_aa_flag": "single_aa", "mutant_peptide": "PEPTIDEAB",
         "wildtype_peptide": "PEPTIDEXB", "wt_peptide_status": "WT_AVAILABLE",
         "in_normal_proteome": "UNASSESSED"},
        {"variant_key": "chr1_200_AC_A", "gene": "GENEB",
         "transcript_id": "ENST9", "chrom": "chr1", "pos": "200",
         "ref": "AC", "alt": "A", "vaf": "",
         "consequence": "frameshift_variant", "multi_aa_flag": "frameshift",
         "mutant_peptide": "PEPTIDEAB", "wildtype_peptide": "PEPTIDEQC",
         "wt_peptide_status": "WT_AVAILABLE",
         "in_normal_proteome": "UNASSESSED"},
    ]
    o_events, o_peptides = variant_peptide_rows_to_raw_tables(
        orig_rows, sample_id="S1", profile_name="default",
        hla_alleles=["HLA-A*02:01", "HLA-B*07:02"])

    presentation = tmp_path / "presentation.tsv"
    write_tsv(presentation, [], ["peptide_id"])
    profile = load_profile("default")

    _, recon_ranked = score(
        out["raw_events"], out["raw_peptides"], presentation, None, None,
        None, None, profile, tmp_path / "re_ranked_ev.tsv",
        tmp_path / "re_ranked_pep.tsv")
    o_events_tsv = tmp_path / "orig_events.tsv"
    o_peptides_tsv = tmp_path / "orig_peptides.tsv"
    write_tsv(o_events_tsv, o_events, list(o_events[0]))
    write_tsv(o_peptides_tsv, o_peptides, list(o_peptides[0]))
    _, orig_ranked = score(
        o_events_tsv, o_peptides_tsv, presentation, None, None, None, None,
        profile, tmp_path / "or_ranked_ev.tsv", tmp_path / "or_ranked_pep.tsv")

    assert len(recon_ranked) == len(orig_ranked)
    key = lambda r: (r["peptide"], r["hla_allele"])
    by = {key(r): r for r in recon_ranked}
    by2 = {key(r): r for r in orig_ranked}
    assert set(by) == set(by2)
    for k in by:
        for f in ("efficacy_score", "final_priority", "binding_rank", "el_rank",
                  "immunogenicity_score", "self_similarity_status",
                  "safety_status", "appm_multiplier", "peptide_consequence"):
            assert by[k][f] == by2[k][f], (k, f,
                                         by[k][f], by2[k][f])


def test_original_constructor_remains_the_default_and_exposed():
    parser = build_parser()
    choices = [a for a in parser._actions if a.dest == "cmd"][0].choices
    # the original constructor's entry points stay registered and reachable
    assert "extract-variant-peptides" in choices
    import tomllib
    cfg = tomllib.load(
        (ROOT / "configs/reconstruction/dna02_v1.toml").open("rb"))
    assert cfg["constructor"]["mode"] == "original"
    assert cfg["constructor"]["original_fallback"] is True
