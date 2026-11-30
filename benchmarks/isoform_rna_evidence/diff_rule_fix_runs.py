#!/usr/bin/env python3
"""Read-class transition matrix between two arm-B runs of the same data.

Used for the 2026-12-01 ISO01 amendment: it quantifies exactly how many mutant
reads the short-gap junction rule moved, and in which direction, so the
amendment is measured rather than asserted.  Rows are joined on
(chrom, pos, ref, alt, read_name); reads present in only one run are reported
as such rather than dropped.

  python3 diff_rule_fix_runs.py BEFORE/isoform_reads.tsv AFTER/isoform_reads.tsv
"""
from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict


def load(path: str) -> dict[tuple, dict]:
    out: dict[tuple, dict] = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("allele") != "ALT":
                continue
            out[(r["chrom"], r["pos"], r["ref"], r["alt"], r["read_name"])] = r
    return out


def main(before: str, after: str) -> int:
    a, b = load(before), load(after)
    keys = set(a) | set(b)
    trans: Counter = Counter()
    junction_gain = 0
    per_class_before = Counter()
    per_class_after = Counter()
    moved_reads: list[tuple] = []
    for k in keys:
        ra, rb = a.get(k), b.get(k)
        ca = ra["assignment"] if ra else "absent"
        cb = rb["assignment"] if rb else "absent"
        trans[f"{ca} -> {cb}"] += 1
        if ra:
            per_class_before[ca] += 1
        if rb:
            per_class_after[cb] += 1
        if ra and rb and int(ra.get("n_junctions") or ra.get("n_gaps") or 0) == 0 \
                and int(rb.get("n_junctions") or 0) >= 1:
            junction_gain += 1
        if ca != cb and "absent" not in (ca, cb):
            moved_reads.append((k, ca, cb))

    print(f"reads_before={len(a)} reads_after={len(b)} union={len(keys)}")
    print("class_before=" + ", ".join(f"{k}={v}" for k, v in sorted(per_class_before.items())))
    print("class_after=" + ", ".join(f"{k}={v}" for k, v in sorted(per_class_after.items())))
    print("assignment_transitions:")
    for k, v in trans.most_common():
        print(f"  {k}: {v}")
    # how the recovered reads distribute over sites, to show it is not one locus
    sites = defaultdict(Counter)
    for (chrom, pos, ref, alt, _n), ca, cb in moved_reads:
        sites[chrom][cb] += 1
    n_sites = len({k[:4] for k, _ca, _cb in moved_reads})
    print(f"moved_reads={sum(1 for _k, ca, cb in moved_reads if ca != cb)} "
          f"distinct_sites={n_sites} contigs={len(sites)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:3]))
