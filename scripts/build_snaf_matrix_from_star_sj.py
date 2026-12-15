#!/usr/bin/env python3
"""Convert STAR SJ.out.tab junctions into a SNAF junction-count matrix.

The SNAF stage normally takes AltAnalyze's counts.original.full.txt produced inside the
frankligy123/altanalyze image.  This host has no container engine, and the shipped
AltAnalyze wheel is Python-2 only, so this script rebuilds the same matrix on the host
directly from STAR's SJ.out.tab:

  - row ids are AltAnalyze/SNAF event UIDs (ENSG...:E28.1-E29.1) followed by
    "=chr:start-end", which run_snaf_pipeline.sh's coordinate gate already parses;
  - the UID space is the SNAF control matrix (controls/GTEx_junction_counts.h5ad)
    itself.  snaf/gtex.py filters the control AnnData to the intersection with the
    sample matrix and scores anything missing from it as mean 0, so a UID that is not
    in the control file would be declared tumor-specific without any evidence: naming
    a junction with an invented UID would manufacture false positives.  Restricting to
    the control UID space keeps every reported candidate backed by a normal panel;
  - exon coordinates come from the Alt91 exon table shipped with the SNAF reference
    (the same file AltAnalyze's "identify" mode consumes);
  - intron coordinates use STAR's convention: 1-based closed bounds
    (donor exon end + 1 .. acceptor exon start - 1).

Junctions with no scorable UID are written to a sibling *.skipped_novel.tsv instead of
being silently dropped, so the residual gap stays visible in the run log.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

LABEL = re.compile(r"^[EIU]\d+\.\d+$")
ORDINARY = re.compile(r"^ENSG\d+:E\d+\.\d+-E\d+\.\d+$")


def load_exon_table(path: Path, stats) -> dict:
    # gene -> (chrom, strand, {label: (start, stop)}, {junction label pairs})
    genes = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = {name: header.index(name) for name in
               ("gene", "exon-id", "chromosome", "strand",
                "exon-region-start(s)", "exon-region-stop(s)", "splice_junctions")}
        for line in handle:
            items = line.rstrip("\n").split("\t")
            if len(items) <= idx["splice_junctions"]:
                continue
            gene = items[idx["gene"]]
            label = items[idx["exon-id"]]
            chrom = items[idx["chromosome"]]
            strand = items[idx["strand"]]
            raw_start = items[idx["exon-region-start(s)"]]
            raw_stop = items[idx["exon-region-stop(s)"]]
            entry = genes.get(gene)
            if entry is None:
                entry = (chrom, strand, {}, set())
                genes[gene] = entry
            if "," in raw_start or "," in raw_stop:
                stats["multi_valued_exons"] += 1
                continue
            try:
                entry[2][label] = (int(raw_start), int(raw_stop))
            except ValueError:
                stats["bad_exon_coords"] += 1
                continue
            juncs = items[idx["splice_junctions"]]
            if juncs:
                for junction in juncs.split("|"):
                    if "-" in junction:
                        entry[3].add(junction)
    return genes


def control_uids(path: Path, stats):
    """Stream the control matrix event index (UID per row) without loading X."""
    import h5py
    with h5py.File(path, "r") as handle:
        index = handle["obs/_index"]
        for start in range(0, index.shape[0], 200_000):
            for raw in index[start:start + 200_000]:
                uid = raw.decode() if isinstance(raw, bytes) else str(raw)
                stats["control_events_total"] += 1
                if ORDINARY.match(uid):
                    stats["control_events_ordinary"] += 1
                    yield uid
                else:
                    stats["control_events_not_ordinary"] += 1


def iter_events(genes: dict, stats, control_h5ad: Path | None):
    """Yield (uid, gene, junction) for every event the sample matrix may name."""
    if control_h5ad is not None:
        for uid in control_uids(control_h5ad, stats):
            gene, _, junction = uid.partition(":")
            yield uid, gene, junction
        return
    stats["event_space"] = 0  # alt91 fallback: only alternative junctions are listed
    for gene, entry in genes.items():
        for junction in entry[3]:
            yield gene + ":" + junction, gene, junction


def build_junction_index(genes: dict, stats, control_h5ad: Path | None) -> dict:
    # (chrom, intron_start, intron_end) -> set(UID); STAR intron bounds are 1-based closed.
    index = defaultdict(set)
    for uid, gene, junction in iter_events(genes, stats, control_h5ad):
        first, _, second = junction.partition("-")
        if not LABEL.match(first) or not LABEL.match(second):
            stats["unparsable_labels"] += 1
            continue
        entry = genes.get(gene)
        if entry is None:
            stats["event_gene_not_in_exon_table"] += 1
            continue
        chrom, strand, labels, _ = entry
        if first not in labels or second not in labels:
            stats["missing_label_coords"] += 1
            continue
        first_start, first_stop = labels[first]
        second_start, second_stop = labels[second]
        if strand == "+":
            if first_stop >= second_start:
                stats["label_order_mismatch"] += 1
                continue
            key = (chrom, first_stop + 1, second_start - 1)
        elif strand == "-":
            if second_stop >= first_start:
                stats["label_order_mismatch"] += 1
                continue
            key = (chrom, second_stop + 1, first_start - 1)
        else:
            stats["unknown_strand"] += 1
            continue
        index[key].add(uid)
        stats["indexed_events"] += 1
    return index


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--star-sj", required=True, type=Path)
    parser.add_argument("--exon-table", required=True, type=Path,
                        help="SNAF Alt91_db/Hs_Ensembl_exon_add_col.txt")
    parser.add_argument("--control-h5ad", type=Path, default=None,
                        help="SNAF controls/*.h5ad whose row index defines the scorable UID "
                             "space; omit to fall back to the Alt91 splice_junctions column")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--out", required=True, type=Path, help="counts.original.full.txt")
    parser.add_argument("--min-unique-reads", type=int, default=1)
    args = parser.parse_args()

    stats = defaultdict(int)
    genes = load_exon_table(args.exon_table, stats)
    index = build_junction_index(genes, stats, args.control_h5ad)
    stats["indexed_junction_keys"] = len(index)
    del genes

    counts = {}
    skipped = []
    with args.star_sj.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.split("\t")
            if len(parts) < 8:
                continue
            try:
                start = int(parts[1]); end = int(parts[2]); unique = int(parts[6])
            except ValueError:
                continue
            if unique < args.min_unique_reads:
                stats["below_min_reads"] += 1
                continue
            chrom = parts[0]
            usable = set()
            for uid in index.get((chrom, start, end), set()):
                if ORDINARY.match(uid):
                    usable.add(uid)
                else:
                    stats["nonordinary_uid_skipped"] += 1
            if not usable:
                stats["novel_junctions"] += 1
                skipped.append((chrom, start, end, parts[3], unique))
                continue
            for uid in usable:
                row = uid + "=" + chrom + ":" + str(start) + "-" + str(end)
                counts[row] = max(counts.get(row, 0), unique)
            stats["mapped_junctions"] += 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as handle:
        handle.write("ID\t" + args.sample_id + "\n")
        for row in sorted(counts):
            handle.write(row + "\t" + str(counts[row]) + "\n")
    skipped_path = args.out.with_name(args.out.name + ".skipped_novel.tsv")
    with skipped_path.open("w", encoding="utf-8") as handle:
        handle.write("chrom\tintron_start\tintron_end\tstrand\tunique_reads\n")
        for item in skipped:
            handle.write("\t".join(str(value) for value in item) + "\n")

    print("wrote " + str(args.out) + " rows=" + str(len(counts)), file=sys.stderr)
    for key in sorted(stats):
        print("stat " + key + "=" + str(stats[key]), file=sys.stderr)
    return 0 if counts else 1


if __name__ == "__main__":
    raise SystemExit(main())
