#!/usr/bin/env python3
"""Why are the remaining mutant reads unassignable: novel junction or shift?

The 2026-12-01 junction-length fix (ISO01 protocol amendment) took unassignable
mutant reads from 81,216 to 15,431.  This script characterises what is left, so
the verdict rests on a measurement rather than on the guess that "13.4%
unassignable" means "novel isoform":

  tol_0    - some annotated transcript hosts the read under the pre-registered
             containment rule.  These reads are already the unassignable ones,
             so this must be 0; a non-zero count would be an evaluator bug.
  tol_N    - a transcript hosts the read once each junction endpoint may sit up
             to N bp away from the annotated intron boundary (minimap2 is free
             to place a junction anywhere inside a microhomology run)
  none     - no transcript hosts the read even with a 10 bp shift

For the "none" reads it reports, per read, the smallest distance between a read
junction and the nearest annotated intron on that contig, which separates a 2 bp
alignment ambiguity from a 2 kb novel junction.

Run:
  python3 junction_shift_diagnostic.py <isoform_reads.tsv> <tx_exons.tsv> \
      <rna.sorted.bam> [max_sites]
"""
from __future__ import annotations

import bisect
import collections
import csv
import importlib.util
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "rna_isoform_evidence_pysam.py"
spec = importlib.util.spec_from_file_location("iso_script", SCRIPT)
ISO = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ISO)

MIN_JUNCTION = 30
TOLS = (0, 1, 2, 5, 10)


def load_chains(exons_tsv):
    chains = {}
    with open(exons_tsv) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chains.setdefault(row["transcript"],
                              {"contig": row["contig"], "exons": []})["exons"].append(
                (int(row["start"]), int(row["end"])))
    for d in chains.values():
        d["exons"].sort()
    return chains


def main(reads_tsv, exons_tsv, bam_path, max_sites=0):
    chains = load_chains(exons_tsv)
    introns_by_contig = collections.defaultdict(list)
    for tx, d in chains.items():
        for i_s, i_e in ISO.tx_introns(d["exons"]):
            introns_by_contig[d["contig"]].append((i_s, i_e))
    iv = {c: sorted(v) for c, v in introns_by_contig.items()}
    iv_starts = {c: [s for s, _ in v] for c, v in iv.items()}

    want = collections.defaultdict(set)
    with open(reads_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["allele"] == "ALT" and r["assignment"] == "unassignable":
                want[(r["chrom"], int(r["pos"]))].add(r["read_name"])
    sites = sorted(want)
    if max_sites:
        sites = sites[:int(max_sites)]
    print(f"unassignable_sites={len(want)} using={len(sites)} "
          f"reads={sum(len(want[s]) for s in sites)}", flush=True)

    import pysam
    bam = pysam.AlignmentFile(bam_path)
    verdict = collections.Counter()
    shift_hist = collections.Counter()
    per_read_shift = []

    def nearest_intron_dist(contig, b_end, n_start):
        """min over annotated introns of max(|b_end-i_start|, |n_start-i_end|)."""
        if contig not in iv:
            return None
        arr, starts = iv[contig], iv_starts[contig]
        i = bisect.bisect_left(starts, b_end)
        best = None
        for j in range(max(i - 400, 0), min(i + 400, len(arr))):
            i_s, i_e = arr[j]
            d = max(abs(b_end - i_s), abs(n_start - i_e))
            if best is None or d < best:
                best = d
            if best == 0:
                break
        return best

    for si, (chrom, pos) in enumerate(sites):
        a0 = pos - 1
        exonic = [tx for tx, d in chains.items()
                  if d["contig"] == chrom and any(s <= a0 < e for s, e in d["exons"])]
        ex_by_tx = {tx: chains[tx]["exons"] for tx in exonic}
        in_by_tx = {tx: list(ISO.tx_introns(chains[tx]["exons"])) for tx in exonic}

        def hosted(mb, tol):
            jun = [(be, ns) for (_s, be), (ns, _e) in zip(mb, mb[1:])]
            for tx in exonic:
                if not any(s <= a0 < e for s, e in ex_by_tx[tx]):
                    continue
                intr = in_by_tx[tx]
                for be, ns in jun:
                    if not any(i_s - tol <= be and ns <= i_e + tol for i_s, i_e in intr):
                        break
                else:
                    if not any(bs < i_e - tol and i_s + tol < be
                               for bs, be in mb for i_s, i_e in intr):
                        return True
            return False

        names = want[(chrom, pos)]
        for col in bam.pileup(chrom, a0, pos, truncate=True, max_depth=50_000,
                              min_base_quality=13, min_mapping_quality=20):
            if col.reference_pos != a0:
                continue
            for pr in col.pileups:
                if pr.alignment.query_name not in names:
                    continue
                mb = ISO.merge_short_gaps(tuple(pr.alignment.get_blocks()), MIN_JUNCTION)
                hit = next((f"tol_{t}" if t else "tol_0" for t in TOLS
                            if hosted(mb, t)), None)
                verdict[hit or "none"] += 1
                if hit is None:
                    best = None
                    for (_s, be), (ns, _e) in zip(mb, mb[1:]):
                        if ns - be < MIN_JUNCTION:
                            continue
                        d = nearest_intron_dist(chrom, be, ns)
                        if d is not None and (best is None or d < best):
                            best = d
                    if best is None:
                        shift_hist["read_has_no_junction"] += 1
                        continue
                    for lim in (0, 1, 5, 10, 50, 200, 1000):
                        if best <= lim:
                            shift_hist[f"<= {lim} bp"] += 1
                            break
                    else:
                        shift_hist["> 1000 bp"] += 1
                    per_read_shift.append(best)
        if (si + 1) % 100 == 0:
            print(f"  {si + 1}/{len(sites)} sites, {dict(verdict)}", flush=True)
    bam.close()
    print("hostable_after_junction_shift:", dict(verdict))
    print("nearest_annotated_intron_for_reads_no_shift_hosts:", dict(shift_hist))
    if per_read_shift:
        per_read_shift.sort()
        n = len(per_read_shift)
        print("min_endpoint_distance_quantiles:",
              {q: per_read_shift[int(q * (n - 1))] for q in (0.1, 0.25, 0.5, 0.75, 0.9)})


if __name__ == "__main__":
    main(*sys.argv[1:5])
