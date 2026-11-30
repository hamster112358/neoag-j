#!/bin/sh
# Isoform-specific RNA evidence study: staged A/B on the real H2009 data.
#
# Same BAM, same VCF, same peptide table, same ranking TOML as the DNA-02 RNA
# evidence join; the two arms differ only in how RNA evidence is assigned:
#   arm A  scripts/rna_allele_counts_pysam.py            (deployed, allele-level)
#   arm B  scripts/rna_isoform_evidence_pysam.py          (per candidate transcript)
#
# Every stage is skipped when its output already exists, so re-runs continue.
# Costs (wall + max RSS) land in out/cost.tsv via /usr/bin/time -v.
#
# Override any input with env vars, e.g.  BAM=/path/peptides.tsv=... ./run_ab.sh
set -eu

DEST=${DEST:-/data2/caojingqi/dna02_rna_20261127}
ALN=$DEST/rna_aligned
DEV=${DEV:-/data2/caojingqi/neoag_isoform_rna}
D02=${D02:-/data2/caojingqi/audit_round2_20261120/DNA_02_PEPTIDE_RECONSTRUCTION}

BAM=${BAM:-$ALN/rna.sorted.bam}
VCF=${VCF:-$D02/work/h2009_head2head/input/h2009_coding_universe.vcf}
PEPTIDES=${PEPTIDES:-$D02/work/h2009_head2head/out/neoag/peptides.tsv}
GTF_CTAT=${GTF_CTAT:-/data1/neoag/references/data/ref/ctat/current/ctat_genome_lib_build_dir/ref_annot.gtf}
GTF_V49=${GTF_V49:-/data1/neoag/references/data/rna/gencode_v49/gencode.v49.annotation.gtf.gz}
RULES=${RULES:-$DEV/configs/ranking/sarcoma_evidence_consensus_v3_source_chain.toml}

PY_TOOLS=${PY_TOOLS:-/data1/neoag/miniforge3/envs/neoag-tools/bin/python3}
OUT=${OUT:-$ALN/isoform_ab}
EXON_CACHE=$OUT/tx_exons.tsv
THREADS=${THREADS:-32}

for f in "$BAM" "$VCF" "$PEPTIDES" "$GTF_CTAT" "$GTF_V49" "$RULES"; do
    [ -f "$f" ] || { echo "missing input $f" >&2; exit 1; }
done
[ -f "$BAM.bai" ] || "$PY_TOOLS" -c "import pysam; pysam.index('$BAM')"

mkdir -p "$OUT"
COST=$OUT/cost.tsv
echo "stage	output	seconds	max_rss_kib" > "$COST"

# ---- stage A: arm A, the deployed counter (reuse the DNA-02 table if present)
if [ -f "$ALN/rna_allele_counts.tsv" ]; then
    ARM_A=$ALN/rna_allele_counts.tsv
    echo "arm A: reusing $ARM_A (already produced by run_rna_evidence.sh)"
else
    ARM_A=$OUT/allele_counts.tsv
    if [ ! -f "$ARM_A" ]; then
        echo "arm A: production counter on $BAM"
        /usr/bin/time -v -o "$OUT/time_a.txt" \
            "$PY_TOOLS" "$DEV/scripts/rna_allele_counts_pysam.py" \
            --somatic-vcf "$VCF" --rna-bam "$BAM" \
            --output-tsv "$ARM_A" \
            --expected-build GRCh38 > "$OUT/counts_a.log" 2>&1
    fi
fi
[ -f "$OUT/time_a.txt" ] && \
    awk -v out="$ARM_A" '/Elapsed \(wall clock\)/{printf "a_counts	%s	%s	", out, $NF}
         /Maximum resident set size/{print $NF}' \
    "$OUT/time_a.txt" >> "$COST" || true

# ---- stage B: arm B, the isoform counter
ARM_B=$OUT/isoform_counts.tsv
READS=$OUT/isoform_reads.tsv
TX_LIST=$OUT/candidate_tx.txt
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="transcript_id") c=i; next}
            c{split($c,a,";"); for(j in a){sub(/\..*/,"",a[j]); if(a[j]!="") print a[j]}}' \
    "$PEPTIDES" | sort -u > "$TX_LIST"
echo "arm B: isoform counter on $(wc -l < "$TX_LIST") candidate transcripts"
if [ ! -f "$ARM_B" ]; then
    /usr/bin/time -v -o "$OUT/time_b.txt" \
        "$PY_TOOLS" "$DEV/scripts/rna_isoform_evidence_pysam.py" \
        --somatic-vcf "$VCF" --rna-bam "$BAM" \
        --gtf "$GTF_CTAT" --gtf "$GTF_V49" \
        --transcripts "$TX_LIST" --exon-cache "$EXON_CACHE" \
        --output-tsv "$ARM_B" --reads-tsv "$READS" \
        --expected-build GRCh38 > "$OUT/counts_b.log" 2>&1
fi
awk -v out="$ARM_B" '/Elapsed \(wall clock\)/{printf "b_counts	%s	%s	", out, $NF}
     /Maximum resident set size/{print $NF}' \
    "$OUT/time_b.txt" >> "$COST"

# ---- stage C: the paired comparison
echo "arm C: paired comparison"
"$PY_TOOLS" "$DEV/benchmarks/isoform_rna_evidence/ab_compare.py" \
    --peptides "$PEPTIDES" \
    --isoform-counts "$ARM_B" \
    --allele-counts "$ARM_A" \
    --rules "$RULES" \
    --reads "$READS" \
    --outdir "$OUT/ab" > "$OUT/ab.log" 2>&1
tail -40 "$OUT/ab.log"

# ---- stage D: the results file, every number computed from stage A-C outputs
REPORT=${REPORT:-$OUT/ISO01_ISOFORM_RNA_RESULTS.md}
echo "arm D: results report -> $REPORT"
"$PY_TOOLS" "$DEV/benchmarks/isoform_rna_evidence/make_iso01_report.py" \
    --abdir "$OUT/ab" --isoform "$ARM_B" --reads "$READS" --cost "$COST" \
    --out "$REPORT" --run-date "$(date -I)" | tee "$OUT/report.log"
echo "done: $OUT"
