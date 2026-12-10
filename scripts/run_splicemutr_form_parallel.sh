#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 --rscript R --form-script SCRIPT --split-script SCRIPT --introns FILE --txdb FILE --bsgenome-package PKG --bsgenome-object OBJ --functions FILE --outdir DIR --chunks N [--max-parallel N]" >&2
}

RSCRIPT=""; FORM_SCRIPT=""; SPLIT_SCRIPT=""; INTRONS=""; TXDB=""
BSGENOME_PACKAGE=""; BSGENOME_OBJECT=""; FUNCTIONS=""; OUTDIR=""; CHUNKS=1
MAX_PARALLEL="${SPLICEMUTR_MAX_PARALLEL:-1}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --rscript) RSCRIPT="$2"; shift 2 ;;
    --form-script) FORM_SCRIPT="$2"; shift 2 ;;
    --split-script) SPLIT_SCRIPT="$2"; shift 2 ;;
    --introns) INTRONS="$2"; shift 2 ;;
    --txdb) TXDB="$2"; shift 2 ;;
    --bsgenome-package) BSGENOME_PACKAGE="$2"; shift 2 ;;
    --bsgenome-object) BSGENOME_OBJECT="$2"; shift 2 ;;
    --functions) FUNCTIONS="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --chunks) CHUNKS="$2"; shift 2 ;;
    --max-parallel) MAX_PARALLEL="$2"; shift 2 ;;
    *) usage; exit 2 ;;
  esac
done
[[ "$CHUNKS" =~ ^[1-9][0-9]*$ && "$MAX_PARALLEL" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: --chunks and --max-parallel must be positive integers" >&2; exit 2; }
for value in "$RSCRIPT" "$FORM_SCRIPT" "$SPLIT_SCRIPT" "$INTRONS" "$TXDB" \
             "$BSGENOME_PACKAGE" "$BSGENOME_OBJECT" "$FUNCTIONS" "$OUTDIR"; do
  [[ -n "$value" ]] || { usage; exit 2; }
done

mkdir -p "$OUTDIR/chunks" "$OUTDIR/logs"
"$RSCRIPT" "$SPLIT_SCRIPT" --input "$INTRONS" --outdir "$OUTDIR/chunks" --chunks "$CHUNKS"
write_empty_form_output() {
  # form_transcripts.R dies on a 0-row data frame ($<-.data.frame: "replacement
  # has 1 row, data has 0") both when a chunk is empty and when every intron in
  # a non-empty chunk is dropped by its own txdb filter.  That made the common
  # production outcome (no usable outlier transcripts) crash the whole workflow.
  # Fabricate a schema-valid empty output set so coding_potential, combine and
  # export still run and report zero candidates.  The column list mirrors the
  # final data_canon of tools/SpliceMutr/Rscripts/form_transcripts.R.
  local prefix="$1"
  "$RSCRIPT" -e 'cols <- c("cluster", "chr", "start", "end", "strand", "gene",
    "tx_id", "modified", "is_UTR", "tx_junc_loc", "pep_junc_loc", "verdict",
    "deltapsi", "error", "peptide", "tx_length", "start_stop", "protein_coding",
    "start_exon", "end_exon", "annotated", "priority", "juncs", "rows",
    "coding_potential_LGC", "coding_potential")
  d <- as.data.frame(rep(list(character(0)), length(cols)), stringsAsFactors = FALSE)
  names(d) <- cols
  d$rows <- integer(0)
  d$coding_potential_LGC <- numeric(0)
  d$coding_potential <- numeric(0)
  prefix <- commandArgs(TRUE)[1]
  saveRDS(d, paste0(prefix, "_data_splicemutr.rds"))
  write.table(d, paste0(prefix, "_data_splicemutr.txt"), col.names = TRUE,
    row.names = FALSE, quote = FALSE, sep = "\\t")
  cat("", file = paste0(prefix, "_sequences.fa"))' "$prefix"
}

run_chunk() {
  local chunk="$1"
  local name prefix
  name="$(basename "$chunk" .rds)"
  prefix="$OUTDIR/$name"
  if [[ "$("$RSCRIPT" -e 'cat(if (nrow(readRDS(commandArgs(TRUE)[1])) > 0L) 1L else 0L)' "$chunk")" == "0" ]]; then
    write_empty_form_output "$prefix"
    return 0
  fi
  if "$RSCRIPT" "$FORM_SCRIPT" -o "$prefix" -t "$TXDB" -j "$chunk" \
       -b "$BSGENOME_OBJECT" -p "$BSGENOME_PACKAGE" -f "$FUNCTIONS" \
       > "$OUTDIR/logs/$name.log" 2>&1; then
    return 0
  fi
  # the 0-row failure can also happen after the vendor script filtered every
  # intron in a non-empty chunk away; that is an honest empty chunk, not a
  # deployment error
  if grep -q "replacement has 1 row, data has 0" "$OUTDIR/logs/$name.log"; then
    write_empty_form_output "$prefix"
    return 0
  fi
  echo "ERROR: form_transcripts failed for $name (see $OUTDIR/logs/$name.log)" >&2
  return 1
}

pids=()
pid_names=()
cleanup_children() {
  if [[ ${#pids[@]} -gt 0 ]]; then
    kill "${pids[@]}" 2>/dev/null || true
    wait "${pids[@]}" 2>/dev/null || true
  fi
}
trap cleanup_children INT TERM EXIT

exit_rc=0
reap_finished() {
  local remaining=() remaining_names=() i
  for i in "${!pids[@]}"; do
    if kill -0 "${pids[$i]}" 2>/dev/null; then
      remaining+=("${pids[$i]}")
      remaining_names+=("${pid_names[$i]}")
    elif ! wait "${pids[$i]}"; then
      echo "ERROR: SpliceMutr transcript chunk ${pid_names[$i]} failed" >&2
      exit_rc=1
    fi
  done
  pids=("${remaining[@]}")
  pid_names=("${remaining_names[@]}")
}

for chunk in "$OUTDIR"/chunks/introns.chunk_*.rds; do
  while [[ ${#pids[@]} -ge $MAX_PARALLEL ]]; do
    reap_finished
    [[ ${#pids[@]} -lt $MAX_PARALLEL ]] || sleep 1
  done
  run_chunk "$chunk" &
  pids+=("$!")
  pid_names+=("$(basename "$chunk" .rds)")
done
while [[ ${#pids[@]} -gt 0 ]]; do
  reap_finished
  [[ ${#pids[@]} -eq 0 ]] || sleep 1
done
trap - INT TERM EXIT
[[ $exit_rc -eq 0 ]] || { echo "ERROR: one or more SpliceMutr transcript chunks failed" >&2; exit 1; }

find "$OUTDIR" -maxdepth 1 -type f -name '*_data_splicemutr.rds' -print | sort > "$OUTDIR/formed_metadata_files.txt"
[[ -s "$OUTDIR/formed_metadata_files.txt" ]] || { echo "ERROR: no formed transcript metadata was produced" >&2; exit 1; }
touch "$OUTDIR/form_transcripts.done"
