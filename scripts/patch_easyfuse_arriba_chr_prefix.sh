#!/usr/bin/env bash
# Site patch: EasyFuse 2.2.0 fusionparsing/src/parse_arriba.py drops every Arriba call
# whose chromosome is not in CHROMOSOMES, but unlike parse_starfusion.py (which does
# row["LeftBreakpoint"].strip("chr")) it never strips the "chr" prefix first. With a
# chr-prefixed STAR index - and the EasyFuse reference bundle ships only the CTAT index,
# whose contigs are chr-prefixed - this silently discards 100% of the Arriba branch:
# PARSE_ARRIBA writes a header-only table, the merged table reports arriba_detected=0 /
# tool_frac=1/N, and the second caller contributes nothing to the ML filter.
#
# The patch normalises the contig name the way the sibling parser does, so Arriba BPIDs
# line up with the Ensembl-style BPIDs used everywhere else in EasyFuse. Kept
# Python-3.8-compatible because modules/fusionparsing/parsearriba pins python=3.8.
# Idempotent; keeps the untouched original next to the file as parse_arriba.py.orig.
#
# After applying this patch, an existing Nextflow run will NOT pick it up: the cache does not
# hash EasyFuse/bin, so PARSE_ARRIBA is served from cache with the old (empty) table. Re-run
# from a project cache that lacks the stale entry, e.g. a separate launch directory.
set -euo pipefail

TARGET_ROOT="${NEOAG_EASYFUSE_HOME:-${EASYFUSE_HOME:-/data1/neoag/tools/EasyFuse}}"
TARGET="${TARGET_ROOT}/bin/fusionparsing/src/parse_arriba.py"
if [ ! -f "${TARGET}" ]; then
    # EasyFuse 1.x has no bin/fusionparsing at all. Exit 0 so the runner preflight can call
    # this script unconditionally for either layout.
    echo "INFO: ${TARGET} not present - not an EasyFuse 2.x fusionparsing layout, patch not required"
    exit 0
fi

if grep -q "openneo_strip_chr" "${TARGET}"; then
    echo "already patched: ${TARGET}"
    exit 0
fi

cp -n "${TARGET}" "${TARGET}.orig"
TARGET="${TARGET}" python3 - <<'PY'
import os
from pathlib import Path
p = Path(os.environ["TARGET"])
src = p.read_text(encoding="utf8")

helper = '''def strip_chr(value: str) -> str:
    """openneo_strip_chr: drop a UCSC "chr" prefix (Arriba inherits the index naming).

    parse_starfusion.py has always done this; without it the primary-chromosome check in
    parse_arriba_results drops every call when the alignment index is chr-prefixed.
    """
    return value[3:] if value.startswith("chr") else value


def parse_strand(strand_field: str) -> str:'''
if "def strip_chr(value: str) -> str:" not in src:
    old_def = "def parse_strand(strand_field: str) -> str:"
    if old_def not in src:
        raise SystemExit("FAIL: parse_strand definition not found in " + str(p))
    src = src.replace(old_def, helper, 1)

old_bp = """            up_gene_bp = row["breakpoint1"] + ":" + up_gene_strand
            dn_gene_bp = row["breakpoint2"] + ":" + dn_gene_strand
            chrom1 = row["breakpoint1"].split(":")[0]
            chrom2 = row["breakpoint2"].split(":")[0]"""
new_bp = """            up_gene_bp = strip_chr(row["breakpoint1"]) + ":" + up_gene_strand
            dn_gene_bp = strip_chr(row["breakpoint2"]) + ":" + dn_gene_strand
            chrom1 = up_gene_bp.split(":")[0]
            chrom2 = dn_gene_bp.split(":")[0]"""
if old_bp not in src:
    raise SystemExit("FAIL: breakpoint block not found in " + str(p))
src = src.replace(old_bp, new_bp, 1)
p.write_text(src, encoding="utf8")
print("patched:", p)
PY

python3 -c "import ast,sys; ast.parse(open(sys.argv[1]).read())" "${TARGET}"
echo "verified: ${TARGET} parses; original kept at ${TARGET}.orig"
