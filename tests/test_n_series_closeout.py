"""Regression tests for the closeout corrections (A1/A2, 2026-12-15)."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from neoag.reports_dual import _patient_missing_rna_label
from neoag.tools.upstream import build_context


def _cfg(raw_peptides: str | None) -> dict:
    return {
        "sample": {"id": "S1", "outdir": str(Path(__file__).parent), "profile": "default"},
        "tools": {"enabled": [], "executables": {}},
        "inputs": {"raw_peptides": raw_peptides} if raw_peptides else {},
    }


# --- N-15: supplied catalog wins over a stale parsed output -----------------


def test_n15_supplied_peptides_beat_stale_catalog(tmp_path: Path):
    outdir = tmp_path / "run"
    parsed = outdir / "parsed"
    parsed.mkdir(parents=True)
    stale = parsed / "raw_peptides.tsv"
    stale.write_text("sample_id\tpeptide_id\nold\told\n", encoding="utf-8")
    supplied = tmp_path / "supplied_peptides.tsv"
    supplied.write_text("sample_id\tpeptide_id\nnew\tnew\n", encoding="utf-8")

    ctx = build_context(_cfg(str(supplied)), outdir)
    assert Path(ctx.raw_peptides) == supplied


def test_n15_stale_catalog_used_only_when_nothing_supplied(tmp_path: Path):
    outdir = tmp_path / "run"
    parsed = outdir / "parsed"
    parsed.mkdir(parents=True)
    stale = parsed / "raw_peptides.tsv"
    stale.write_text("sample_id\tpeptide_id\nold\told\n", encoding="utf-8")

    ctx = build_context(_cfg(None), outdir)
    assert Path(ctx.raw_peptides) == stale


# --- N-16: patient prose never carries a server path ------------------------


def test_n16_patient_report_renders_logical_file_name_only():
    row = {"expression_source": "/data1/neoag/work/e2e01_20261210/runs/D0/pipeline/production/rna/expression/gene_tpm.tsv"}
    text = _patient_missing_rna_label(row, "基因表达", expression=True)
    assert "gene_tpm.tsv" in text
    assert "/data1" not in text
    assert "/neoag" not in text


# --- N-03: an optional failure must not feed a required dependent ----------


def test_n03_failed_optional_dependency_blocks_required_dependent(tmp_path: Path):
    from neoag.production_runner import _run_stage_dag

    outdir = tmp_path / "run"
    outdir.mkdir()
    stages = {
        "opt": {
            "required": False,
            "command": "exit 1",
            "outputs": {"hla_file": str(outdir / "hla.txt")},
        },
        "need": {
            "required": True,
            "command": "exit 0",
            "depends_on": ["opt"],
            "outputs": {"consensus": str(outdir / "consensus.txt")},
        },
    }
    results, _ = _run_stage_dag(
        stages,
        context={"outdir": str(outdir), "project_root": str(tmp_path)},
        logs_dir=tmp_path / "logs",
        execute=True,
        force=False,
        run_cfg={},
    )
    by_name = {r.name: r for r in results}
    assert by_name["opt"].status == "LOW_CONFIDENCE"
    assert by_name["need"].status == "BLOCKED"


def test_n03_low_confidence_with_real_outputs_still_runs_dependent(tmp_path: Path):
    from neoag.production_runner import _run_stage_dag

    outdir = tmp_path / "run"
    outdir.mkdir()
    dep_out = outdir / "present.tsv"
    dep_out.write_text("row\n", encoding="utf-8")
    stages = {
        "opt": {
            "required": False,
            "command": "exit 1",
            "outputs": {"hla_file": str(dep_out)},
        },
        "need": {
            "required": True,
            "command": f"touch {outdir / 'consensus.txt'}",
            "depends_on": ["opt"],
            "outputs": {"consensus": str(outdir / "consensus.txt")},
        },
    }
    results, _ = _run_stage_dag(
        stages,
        context={"outdir": str(outdir), "project_root": str(tmp_path)},
        logs_dir=tmp_path / "logs",
        execute=True,
        force=True,
        run_cfg={},
    )
    by_name = {r.name: r for r in results}
    assert by_name["opt"].status == "LOW_CONFIDENCE"
    assert by_name["need"].status == "PASS"


# --- N-13: the sequenza merge survives a header-only per-chrom file ----------


@pytest.fixture()
def _sequenza_env(tmp_path: Path):
    conda = tmp_path / "conda"
    env = conda / "envs" / "neoag-tools"
    (env / "bin").mkdir(parents=True)
    (env / "bin" / "Rscript").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    (env / "bin" / "Rscript").chmod(0o755)
    (conda / "etc" / "profile.d").mkdir(parents=True, exist_ok=True)
    (conda / "etc" / "profile.d" / "conda.sh").write_text("", encoding="utf-8")
    stub = env / "bin" / "sequenza-utils"
    stub.write_text(
        "#!/bin/sh\nIN=\nOUT=\nwhile [ $# -gt 0 ]; do case \"$1\" in -s) IN=$2; shift 2;; -o) OUT=$2; shift 2;; *) shift;; esac; done\ncp \"$IN\" \"$OUT\"\n",
        encoding="utf-8",
    )
    stub.chmod(0o755)
    return conda


def _write_seqz(path: Path, header_only: bool) -> None:
    import gzip

    header = "\t".join(["chromosome", "position"] + [f"c{i}" for i in range(12)])
    row = "\t".join(["chr1", "100"] + ["0"] * 12)
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(header + "\n")
        if not header_only:
            fh.write(row + "\n")


def test_n13_header_only_chrom_seqz_is_skipped_not_fatal(tmp_path: Path, _sequenza_env):
    import subprocess

    outdir = tmp_path / "seq"
    chrom = outdir / "chrom"
    chrom.mkdir(parents=True)
    _write_seqz(chrom / "S1.chr1.seqz.gz", header_only=False)
    _write_seqz(chrom / "S1.chr2.seqz.gz", header_only=True)
    bam = tmp_path / "tumor.bam"
    bam.write_bytes(b"BAM\x01")
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nA\n", encoding="utf-8")
    gc = tmp_path / "gc.wig.gz"
    gc.write_text("fixedStep chrom=chr1 start=1 step=50\n0.4\n", encoding="utf-8")
    summary = outdir / "sequenza_fit" / "S1.sequenza_summary.tsv"
    summary.parent.mkdir(parents=True, exist_ok=True)
    summary.write_text("cellularity\n0.5\n", encoding="utf-8")

    env = {
        "PATH": "/usr/bin:/bin",
        "SAMPLE_ID": "S1",
        "TUMOR_BAM": str(bam),
        "NORMAL_BAM": str(bam),
        "REF_FASTA": str(ref),
        "GC_WIGGLE": str(gc),
        "OUTDIR": str(outdir),
        "CHROMS": "chr1 chr2",
        "NEOAG_CONDA_BASE": str(_sequenza_env),
        "HOME": str(tmp_path),
    }
    for name in ("SAMPLE_ID", "TUMOR_BAM", "NORMAL_BAM", "REF_FASTA", "GC_WIGGLE", "OUTDIR", "CHROMS", "NEOAG_CONDA_BASE", "HOME"):
        env.setdefault(name, env[name])
    script = Path(__file__).resolve().parents[1] / "scripts" / "run_sequenza_sample_by_chrom.sh"
    proc = subprocess.run(
        ["bash", str(script)], env=env, capture_output=True, text=True, cwd=str(script.parent.parent), timeout=300
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    merged = outdir / "S1.merged.seqz.gz"
    assert merged.is_file()
    import gzip

    with gzip.open(merged, "rt", encoding="utf-8") as fh:
        body = fh.read()
    assert "chr1" in body
    assert body.count("\n") == 2  # header + the one chr1 data row


# --- N-07: tools.env.sh keeps an explicit pin and creates no phantom tree ----


def test_n07_explicit_netmhcpan_home_wins_and_no_phantom_mkdir(tmp_path: Path):
    script = Path(__file__).resolve().parents[1] / "conf" / "tools.env.sh"
    env = {
        "PATH": "/usr/bin:/bin",
        "HOME": str(tmp_path),
        "TMPDIR": str(tmp_path / "tmpdir"),
        "NETMHCPAN_HOME": str(tmp_path / "pinned"),
        "NEOAG_TOOLS_ROOT": str(tmp_path / "tools-root"),
    }
    proc = subprocess.run(
        ["bash", "-c", f"source '{script}' >/dev/null 2>&1; echo $NETMHCPAN_HOME; test -d '{tmp_path}/tools-root/tools' && echo TREE || echo NOTREE"],
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )
    lines = proc.stdout.splitlines()
    assert proc.returncode == 0, proc.stderr
    assert lines[0] == str(tmp_path / "pinned")
    assert "NOTREE" in proc.stdout


# --- N-11: bare python fallback is only a last resort and is recorded --------


def test_n11_snaf_python_falls_back_to_tools_env_layout(tmp_path: Path, monkeypatch):
    from neoag.open_neo.rna_fusion_splice_profile import generate_rna_fusion_splice_manifest

    py = tmp_path / "envs" / "neoag-snaf" / "bin" / "python"
    py.parent.mkdir(parents=True, exist_ok=True)
    py.write_text("#!/bin/sh\n", encoding="utf-8")

    r1 = tmp_path / "R1.fastq.gz"
    r2 = tmp_path / "R2.fastq.gz"
    r1.write_bytes(b"")
    r2.write_bytes(b"")
    manifest = tmp_path / "m.toml"
    monkeypatch.setenv("NEOAG_CONDA_BASE", str(tmp_path))
    monkeypatch.setenv("NEOAG_SNAF_ENV", "neoag-snaf")
    monkeypatch.delenv("SNAF_PYTHON", raising=False)
    generate_rna_fusion_splice_manifest(
        {"snaf_db": str(tmp_path / "db"), "tumor_rna_fastq": [str(r1), str(r2)]},
        manifest,
        project_root=Path(__file__).resolve().parents[1],
        outdir=tmp_path / "run",
    )
    text = manifest.read_text(encoding="utf-8")
    assert f"SNAF_PYTHON={py}" in text
