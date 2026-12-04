"""Enhanced Isovar runner with workload-aware sharding.

Measured configuration (DNA-02 audit, 2026-12-03): ``protein-sequences``
route, ``--min-mapping-quality 20``, ``--drop-secondary-alignments``,
``--max-protein-sequences-per-variant 0`` (unlimited).  The Isovar native
support floor (3 default, 5 selectable) is applied when the output is
expanded to k-mers, not inside Isovar.

Why sharding: the monolithic run reached 359 GiB RSS on 1,331 variants and
memory/time follow ALT-molecule volume, not variant count.  This harness
partitions variants by an external workload estimate (default: ALT RNA
molecules per variant from the frozen reference table), greedy LPT
bin-packing, with a hard variants-per-shard cap; runs shards sequentially or
with bounded concurrency; admits a worker only if MemAvailable can cover the
configured per-worker ceiling plus a reserve; records per-shard wall, user,
system and peak RSS from GNU time; concatenates the CSVs in shard order and
verifies row-multiset equivalence against a reference output.

Isovar's per-variant reconstruction has no cross-variant state in this
configuration (no --germline-vcf, no phasing), which is why row equivalence
is the acceptance test rather than a tolerance.

The runner scrubs the environment of credential-shaped variables before
launching Isovar (tools echo their environment into logs).

PYENSEMBL_CACHE_DIR is not ambient: without it every variant lookup fails
with "GTF database needs to be created", Isovar writes a header-only CSV and
still exits 0 (measured 2026-12-03).  It is set here so a shard cannot silently
produce an empty table.
"""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

RESERVE_GB = 60          # never leave the host with less than this

_ENV_DROP = (
    re.compile(r"^CODEBUDDY"),
    re.compile(r".*_API_KEY$"),
    re.compile(r".*_TOKEN$"),
    re.compile(r".*SECRET.*"),
    re.compile(r".*_PASSWORD$"),
    re.compile(r".*_PASSWD$"),
    re.compile(r"^AWS_"),
    re.compile(r"^AZURE_"),
    re.compile(r"^GOOGLE_APPLICATION_CREDENTIALS$"),
    re.compile(r"^GIT_ASKPASS$"),
    re.compile(r"^SSH_ASKPASS$"),
    re.compile(r"^DOCKER_CONFIG$"),
    re.compile(r"^KUBECONFIG$"),
)


def clean_env():
    """Environment for subprocesses: credential-shaped variables removed."""
    return {k: v for k, v in os.environ.items()
            if not any(rx.match(k) for rx in _ENV_DROP)}


def mem_available_gb():
    with open("/proc/meminfo") as fh:
        for ln in fh:
            if ln.startswith("MemAvailable:"):
                return int(ln.split()[1]) / 1048576.0
    return 0.0


def load_workload(path):
    """Per-variant workload estimate.

    Accepted shapes:
      allele_split.tsv   vid + n_alt_molecules (ALT support only)
      molecules.tsv      one row per RNA molecule (vid, read, ...) - counts
                         every molecule at the locus, which is what Isovar
                         actually reads and assembles
    """
    w = {}
    if not path:
        return w
    with open(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        cols = rdr.fieldnames or []
        if "n_alt_molecules" in cols:
            for r in rdr:
                w[r["vid"]] = float(r["n_alt_molecules"] or 1)
        elif "vid" in cols and "read" in cols:
            for r in rdr:
                w[r["vid"]] = w.get(r["vid"], 0.0) + 1.0
        else:
            raise SystemExit(f"unrecognised workload table: {cols}")
    return w


def vid_of(v):
    return f"{v['contig']}_{v['start']}_{v['ref']}_{v['alt']}"


def partition(variants, weights, n_shards, cap):
    """LPT bin packing on weight, with a per-shard variant cap.

    Returns list of lists of variant dicts.  The number of shards can exceed
    n_shards when the cap forces it; that is reported, not hidden.
    """
    items = sorted(variants, key=lambda v: -weights.get(vid_of(v), 1.0))
    bins = [{"v": [], "w": 0.0} for _ in range(max(1, n_shards))]
    for v in items:
        w = weights.get(vid_of(v), 1.0)
        cand = [b for b in bins if len(b["v"]) < cap] or [None]
        if cand[0] is None:
            bins.append({"v": [], "w": 0.0})
            cand = [bins[-1]]
        b = min(cand, key=lambda x: x["w"])
        b["v"].append(v)
        b["w"] += w
    return [b for b in bins if b["v"]]


def write_shards(bins, src, outdir):
    meta = json.load(open(src))
    out = []
    for i, b in enumerate(bins, 1):
        d = dict(meta)
        d["variants"] = b["v"]
        p = outdir / f"variants_shard{i:02d}.json"
        with open(p, "w") as fh:
            json.dump(d, fh)
        out.append({"idx": i, "path": p, "n": len(b["v"]), "workload": b["w"]})
    return out


TIME_RE = {
    "user_s": re.compile(r"User time \(seconds\): ([\d.]+)"),
    "system_s": re.compile(r"System time \(seconds\): ([\d.]+)"),
    "elapsed": re.compile(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)"),
    "maxrss_kb": re.compile(r"Maximum resident set size \(kbytes\): (\d+)"),
}


def parse_time_log(path):
    txt = Path(path).read_text() if Path(path).exists() else ""
    out = {}
    for k, rx in TIME_RE.items():
        m = rx.search(txt)
        if not m:
            continue
        if k == "elapsed":
            parts = [float(x) for x in m.group(1).split(":")]
            out["wall_s"] = parts[0] * 3600 + parts[1] * 60 + parts[2] if len(parts) == 3 \
                else parts[0] * 60 + parts[1]
        elif k == "maxrss_kb":
            out["peak_rss_mb"] = int(m.group(1)) / 1024.0
        else:
            out[k] = float(m.group(1))
    return out


def data_rows(path):
    """Rows in a shard CSV, header excluded (0 = the silent-empty failure)."""
    if not Path(path).exists():
        return 0
    with open(path) as fh:
        return max(0, sum(1 for _ in fh) - 1)


def launch(shard, args, logs, cache_dir):
    i = shard["idx"]
    prefix = "run_" if args.command == "run" else "ps_"
    out_csv = args.outdir / f"{prefix}shard{i:02d}.csv"
    if out_csv.exists() and out_csv.stat().st_size > 0 and not args.force:
        return {"idx": i, "skipped": True}
    tlog = logs / f"shard{i:02d}.time.log"
    cmd = ["/usr/bin/time", "-v", args.isovar, args.command,
           "--json-variants", str(shard["path"]), "--bam", str(args.bam),
           "--max-protein-sequences-per-variant", "0",
           "--num-rna-decompression-threads", str(args.decompress_threads),
           "-q", "-o", str(out_csv),
           "--min-mapping-quality", str(args.min_mapq),
           "--drop-secondary-alignments"]
    if args.extra_arg:
        cmd.extend(args.extra_arg)
    t0 = time.monotonic()
    env = clean_env()
    env["PYENSEMBL_CACHE_DIR"] = str(cache_dir)
    with open(tlog, "w") as err, open(logs / f"shard{i:02d}.stdout.log", "w") as so:
        p = subprocess.Popen(cmd, stdout=so, stderr=err, env=env)
    return {"idx": i, "proc": p, "t0": t0, "tlog": tlog, "out": out_csv}


def verify(ref_path, got_path, subset_json=None):
    def rows(path):
        with open(path) as fh:
            return list(csv.reader(fh))
    a, b = rows(ref_path), rows(got_path)
    ha, hb = a[0], b[0]
    keys = None
    if subset_json:
        d = json.load(open(subset_json))
        keys = {(v["contig"], str(v["start"]), v["ref"], v["alt"])
                for v in d["variants"]}
        ci = ha.index("chr"); pi = ha.index("pos"); fi = ha.index("ref"); li = ha.index("alt")
        a = [a[0]] + [r for r in a[1:]
                      if r[ci] in {k[0] for k in keys}
                      and (r[ci], r[pi], r[fi], r[li]) in keys]
    out = {"header_equal": ha == hb, "rows_reference": len(a) - 1, "rows_got": len(b) - 1}
    if ha != hb:
        out["header_diff"] = {"reference": ha, "got": hb}
        return out
    ca, cb = Counter(map(tuple, a[1:])), Counter(map(tuple, b[1:]))
    only_a, only_b = ca - cb, cb - ca
    out["rows_identical"] = not only_a and not only_b
    out["rows_only_reference"] = sum(only_a.values())
    out["rows_only_sharded"] = sum(only_b.values())
    if only_a or only_b:
        vi = ha.index("variant")
        out["by_variant"] = {
            "reference_only": Counter(r[vi] for r in only_a.elements()).most_common(20),
            "sharded_only": Counter(r[vi] for r in only_b.elements()).most_common(20),
        }
    return out


def run_sharded(variants_json, bam, outdir, *, isovar_bin, pyensembl_cache_dir=None,
                workload_tsv=None, n_shards=8, max_variants_per_shard=250,
                concurrency=1, mem_cap_gb=170.0, decompress_threads=4,
                command="protein-sequences", min_mapq=20,
                extra_arg=(), reference_csv=None, subset_json=None,
                force=False, dry_run=False):
    """Run Isovar sharded; returns the summary dict."""

    class _Args:
        pass

    args = _Args()
    args.isovar = str(isovar_bin)
    args.bam = str(bam)
    args.outdir = Path(outdir).resolve()
    args.command = command
    args.min_mapq = min_mapq
    args.decompress_threads = decompress_threads
    args.extra_arg = list(extra_arg)
    args.force = force

    args.outdir.mkdir(parents=True, exist_ok=True)
    logs = args.outdir / "logs"
    logs.mkdir(exist_ok=True)
    cache_dir = Path(pyensembl_cache_dir) if pyensembl_cache_dir \
        else args.outdir / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    with open(variants_json) as fh:
        meta = json.load(fh)
    variants = meta["variants"]
    weights = load_workload(workload_tsv)
    bins = partition(variants, weights, n_shards, max_variants_per_shard)
    shards = write_shards(bins, variants_json, args.outdir)

    plan = {"n_variants": len(variants), "n_shards": len(shards),
            "concurrency": concurrency, "mem_cap_gb": mem_cap_gb,
            "command": command, "extra_arg": list(extra_arg),
            "min_mapq": min_mapq,
            "total_workload": round(sum(b["w"] for b in bins), 1),
            "shards": [{"idx": s["idx"], "n": s["n"], "workload": s["workload"]}
                       for s in shards]}
    if dry_run:
        with open(args.outdir / "shard_plan.json", "w") as fh:
            json.dump(plan, fh, indent=1)
        return plan

    pending = list(shards)
    running = {}
    records = []
    avail_min = mem_available_gb()
    t_start = time.monotonic()
    while pending or running:
        while pending and len(running) < concurrency:
            avail = mem_available_gb()
            avail_min = min(avail_min, avail)
            effective = avail - len(running) * mem_cap_gb
            if effective < mem_cap_gb + RESERVE_GB:
                print(f"admission: {avail:.0f}G available, "
                      f"{len(running)} worker(s) admitted; waiting", flush=True)
                break
            s = pending.pop(0)
            r = launch(s, args, logs, cache_dir)
            if r.get("skipped"):
                records.append({"idx": s["idx"], "skipped": True, "n": s["n"],
                                "workload": s["workload"]})
            else:
                r["n"], r["workload"] = s["n"], s["workload"]
                running[s["idx"]] = r
                print(f"launched shard {s['idx']:02d} n={s['n']} "
                      f"workload={s['workload']:.0f} avail={avail:.0f}G", flush=True)
        done = []
        for idx, r in running.items():
            rc = r["proc"].poll()
            if rc is not None:
                done.append((idx, rc))
        for idx, rc in done:
            r = running.pop(idx)
            stats = parse_time_log(r["tlog"])
            rec = {"idx": idx, "rc": rc, "n": r["n"], "workload": r["workload"]}
            rec.update(stats)
            rec["rows"] = data_rows(r["out"])
            if r["n"] and rec["rows"] == 0:
                rc = 1
                rec["rc"] = 1
                rec["note"] = ("shard with variants produced 0 rows - "
                               "annotation or BAM failure, not emptiness")
            records.append(rec)
            print(f"shard {idx:02d} rc={rc} wall={stats.get('wall_s', 0):.0f}s "
                  f"peak={stats.get('peak_rss_mb', 0):.0f}MiB rows={rec['rows']}",
                  flush=True)
            if rc != 0:
                print("nonzero exit - stopping", flush=True)
                for rr in running.values():
                    rr["proc"].terminate()
                break
        if not done:
            avail_min = min(avail_min, mem_available_gb())
            time.sleep(5)
    wall = time.monotonic() - t_start

    ok = [r for r in records if r.get("rc") == 0]
    summary = {
        "plan": plan,
        "wall_s": round(wall, 1),
        "cpu_user_s": round(sum(r.get("user_s", 0) for r in ok), 1),
        "cpu_system_s": round(sum(r.get("system_s", 0) for r in ok), 1),
        "shard_peak_rss_mb": max([r.get("peak_rss_mb", 0) for r in ok] or [0]),
        "sum_shard_peak_rss_mb": round(sum(r.get("peak_rss_mb", 0) for r in ok), 0),
        "host_available_min_gb": round(avail_min, 1),
        "records": sorted(records, key=lambda r: r["idx"]),
    }

    prefix = "run_" if command == "run" else "ps_"
    parts = sorted(args.outdir.glob(f"{prefix}shard*.csv"))
    cat = args.outdir / f"isovar_{'run' if command == 'run' else 'ps'}_sharded.csv"
    if parts and all(r.get("rc") == 0 or r.get("skipped") for r in records):
        with open(cat, "w") as out:
            with open(parts[0]) as fh:
                out.write(fh.readline())
            for p in parts:
                with open(p) as fh:
                    next(fh)
                    shutil.copyfileobj(fh, out)
        summary["output"] = str(cat)
        summary["output_rows"] = sum(1 for _ in open(cat)) - 1

    if reference_csv and Path(reference_csv).exists() and cat.exists():
        summary["equivalence"] = verify(reference_csv, cat, subset_json)
        if summary["equivalence"].get("rows_reference") == 0:
            summary["equivalence"]["meaningless"] = (
                "reference subset is empty; identical here would also be "
                "identical for a broken run - do not accept")

    with open(args.outdir / "shard_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    return summary


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--variants", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--workload", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--isovar", required=True, help="Isovar binary")
    ap.add_argument("--pyensembl-cache", default=None)
    ap.add_argument("--n-shards", type=int, default=8)
    ap.add_argument("--max-variants-per-shard", type=int, default=250)
    ap.add_argument("--concurrency", type=int, default=1)
    ap.add_argument("--mem-cap-gb", type=float, default=170.0,
                    help="admission ceiling per worker (measured peak, not a guess)")
    ap.add_argument("--decompress-threads", type=int, default=4)
    ap.add_argument("--command", choices=("protein-sequences", "run"),
                    default="protein-sequences",
                    help="Isovar subcommand the shards run (protein-sequences "
                         "is the DNA-02 standard route; run is available, "
                         "never mandatory)")
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--extra-arg", action="append", default=[],
                    help="Extra flag forwarded verbatim to the Isovar shard "
                         "command (e.g. --extra-arg '--min-mapping-quality' "
                         "--extra-arg '20').")
    ap.add_argument("--reference", help="CSV to verify row equivalence against")
    ap.add_argument("--subset-json", help="reference rows are filtered to this JSON's variants")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)
    s = run_sharded(
        a.variants, a.bam, a.outdir, isovar_bin=a.isovar,
        pyensembl_cache_dir=a.pyensembl_cache, workload_tsv=a.workload,
        n_shards=a.n_shards, max_variants_per_shard=a.max_variants_per_shard,
        concurrency=a.concurrency, mem_cap_gb=a.mem_cap_gb,
        decompress_threads=a.decompress_threads, command=a.command,
        min_mapq=a.min_mapq, extra_arg=tuple(a.extra_arg),
        reference_csv=a.reference, subset_json=a.subset_json,
        force=a.force, dry_run=a.dry_run)
    print(json.dumps({k: v for k, v in s.items() if k != "records"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
