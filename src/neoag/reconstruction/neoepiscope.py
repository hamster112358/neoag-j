"""Run neoepiscope ``prep`` / ``call`` over a coding-universe VCF.

Ported from the DNA-02 phase arm driver (work/02f_phase_20261203/
run_phased_neoepiscope.py).  Measured behaviour kept exactly:

* ``prep -v <vcf> -p -o prep.txt`` parses the VCF, applying HP tags only when
  ``-p`` is given;
* ``call -x <index> -d <dicts> -v <vcf> -c <prep> -k <k> -n -o <out>
  --upstream-atgs reference --germline background --somatic include``
  produces the peptide calls; ``-i`` (isolate) makes HP tags inert and is the
  unphased control.

Scope splitting exists because a bowtie index may not cover every contig: the
driver takes one index for all contigs and an optional second index for chrX.
A contig with no covering index is reported, not silently dropped.
"""

from __future__ import annotations

import json
import os
import resource
import subprocess
import time
from collections import Counter
from pathlib import Path

SCOPE_MAIN = "main"
SCOPE_CHRX = "chrX"


def _read_vcf_rows(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            rows.append({"chrom": f[0], "pos": int(f[1]), "ref": f[3],
                         "alt": f[4], "line": line})
    return rows


def _split_scopes(rows, chr_x_index):
    by = {SCOPE_MAIN: [], SCOPE_CHRX: []}
    for r in rows:
        by[SCOPE_CHRX if r["chrom"] == "chrX" else SCOPE_MAIN].append(r)
    if chr_x_index is None:
        # one index: everything goes through it, and any failure is the
        # tool's own error, not a silent skip
        by[SCOPE_MAIN].extend(by.pop(SCOPE_CHRX))
    return by


def run_neoepiscope(vcf, outdir, *, neoepiscope_bin, dict_dir, index,
                    chr_x_index=None, ks=(8, 9, 10, 11), isolate=False,
                    extra_call_args=()):
    out = Path(outdir).resolve()
    (out / SCOPE_MAIN).mkdir(parents=True, exist_ok=True)
    (out / SCOPE_CHRX).mkdir(parents=True, exist_ok=True)
    rows = _read_vcf_rows(vcf)
    by_scope = _split_scopes(rows, chr_x_index)

    env = dict(os.environ)
    env["PATH"] = str(Path(neoepiscope_bin).resolve().parent) + ":" + env.get("PATH", "")
    summary = {"arm": "neoepiscope_isolate" if isolate else "neoepiscope_phased",
               "input_vcf": os.path.abspath(vcf), "kmer_sizes": list(ks),
               "isolate": bool(isolate), "scopes": {}, "by_k": {}}

    for tag, srows in by_scope.items():
        if not srows:
            continue
        work = out / tag
        vcf_scope = work / "substrate.vcf"
        with open(vcf) as src, open(vcf_scope, "w") as dst:
            for line in src:
                if line.startswith("#"):
                    dst.write(line)
        with open(vcf_scope, "a") as dst:
            for r in srows:
                dst.write(r["line"])
        idx = chr_x_index if tag == SCOPE_CHRX else index
        prep = work / "prep.txt"
        t0 = time.time()
        p = subprocess.run([neoepiscope_bin, "prep", "-v", str(vcf_scope),
                            "-p", "-o", str(prep)],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           env=env)
        (work / "prep.log").write_bytes(p.stdout)
        if p.returncode != 0:
            raise SystemExit(f"prep failed ({tag}): " + p.stdout.decode()[-1500:])
        summary["scopes"][tag] = {"n": len(srows),
                                  "prep_seconds": round(time.time() - t0, 2)}
        for k in ks:
            call = work / f"call_k{k}.tsv"
            cmd = [neoepiscope_bin, "call", "-x", str(idx), "-d", str(dict_dir),
                   "-v", str(vcf_scope), "-c", str(prep), "-k", str(k),
                   "-n", "-o", str(call),
                   "--upstream-atgs", "reference",
                   "--germline", "background", "--somatic", "include"]
            if isolate:
                cmd.insert(cmd.index("-n") + 1, "-i")
            cmd.extend(extra_call_args)
            t0 = time.time()
            p = subprocess.run(cmd, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, env=env)
            (work / f"call_k{k}.log").write_bytes(p.stdout)
            if p.returncode != 0:
                raise SystemExit(f"call k={k} failed ({tag}): "
                                 + p.stdout.decode()[-1500:])
            dt = round(time.time() - t0, 2)
            n = 0
            peplens, pos = Counter(), Counter()
            with open(call) as fh:
                hdr = None
                for line in fh:
                    if not line.startswith("#"):
                        hdr = line.rstrip("\n").split("\t")
                        break
                ci = {c: i for i, c in enumerate(hdr)} if hdr else {}
                for line in fh:
                    fl = line.rstrip("\n").split("\t")
                    if len(fl) < len(hdr):
                        continue
                    n += 1
                    pos[(fl[ci["Chromosome"]], fl[ci["Pos"]])] += 1
                    peplens[len(fl[ci["Neoepitope"]])] += 1
            summary["by_k"][f"{tag}_k{k}"] = {
                "rows": n, "distinct_positions": len(pos),
                "call_seconds": dt, "peptide_lengths": dict(sorted(peplens.items()))}
    summary["peak_rss_mb"] = round(
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024.0, 1)
    with open(out / "summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    return summary


def collect_calls(outdir, ks=None):
    """All call_k*.tsv rows of an arm, in deterministic file order."""
    import csv
    rows = []
    for path in sorted(Path(outdir).glob("*/call_k*.tsv")):
        if ks is not None:
            try:
                if int(path.stem.replace("call_k", "")) not in ks:
                    continue
            except ValueError:
                continue
        with open(path) as fh:
            lines = [ln for ln in fh if not ln.startswith("#")]
        if not lines:
            continue
        hdr = lines[0].rstrip("\n").split("\t")
        for line in lines[1:]:
            fl = line.rstrip("\n").split("\t")
            if len(fl) < len(hdr):
                continue
            rows.append(dict(zip(hdr, fl)))
    return rows


def unphased_vids(universe, pairs_tsv, evidence_tsv):
    """vids belonging to a pair whose read-level phase call is 'unphased'."""
    import csv
    from .haplotype import load_phase_calls
    calls = load_phase_calls(evidence_tsv)
    vids = set()
    with open(pairs_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            call = calls.get((r["gene"], r["chrom"], int(r["pos_a"]),
                              int(r["pos_b"])))
            if not call or call[0] != "unphased":
                continue
            for side in ("a", "b"):
                vid = universe.vid_of(r["chrom"], int(r["pos_" + side]),
                                      r["ref_" + side], r["alt_" + side])
                if vid:
                    vids.add(vid)
    return vids


def build_composite(phased_dir, control_dir, universe, out_tsv, *,
                    pairs_tsv, evidence_tsv):
    """Composite candidate arm: phased rows everywhere except the pairs whose
    phase is unresolved, which keep their isolate rows.

    Rationale (measured, DNA-02 2026-12-03): neoepiscope's non-isolate mode
    still applies clique logic to untagged variants (110 unjudged rows moved at
    DOCK2/TPO), which would be a peptide-model change with no phase evidence
    behind it.  "Do not force unresolved phase" is met literally by this
    per-variant selection, not by trusting the mode switch.
    """
    import csv
    unph = unphased_vids(universe, pairs_tsv, evidence_tsv)

    def keyed(root):
        rows = []
        for r in collect_calls(root):
            vid = universe.vid_of(r["Chromosome"], int(r["Pos"]),
                                  r["Ref"], r["Alt"])
            if vid:
                rows.append((vid, r["Chromosome"], r["Pos"], r["Ref"],
                             r["Alt"], r["Neoepitope"]))
        return rows

    pha, ctl = keyed(phased_dir), keyed(control_dir)
    comp = [r for r in pha if r[0] not in unph] + [r for r in ctl if r[0] in unph]
    out_tsv = Path(out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    seen, n = set(), 0
    with open(out_tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["chrom", "pos", "ref", "alt", "mutant_peptide"])
        for vid, chrom, pos, rf, al, pep in comp:
            key = (vid, pep)
            if key in seen:
                continue
            seen.add(key)
            w.writerow([chrom, pos, rf, al, pep])
            n += 1
    return {"unphased_vids": len(unph), "composite_rows": n,
            "phased_rows": len(pha), "control_rows": len(ctl),
            "out": str(out_tsv)}


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--neoepiscope", required=True, help="neoepiscope binary")
    ap.add_argument("--dict-dir", required=True)
    ap.add_argument("--index", required=True, help="bowtie index for all contigs")
    ap.add_argument("--chr-x-index", default=None)
    ap.add_argument("--ks", default="8,9,10,11")
    ap.add_argument("--isolate", action="store_true",
                    help="control: pass -i so HP tags are inert")
    a = ap.parse_args(argv)
    s = run_neoepiscope(
        a.vcf, a.outdir, neoepiscope_bin=a.neoepiscope, dict_dir=a.dict_dir,
        index=a.index, chr_x_index=a.chr_x_index,
        ks=tuple(int(x) for x in a.ks.split(",")), isolate=a.isolate)
    print(json.dumps({k: v for k, v in s.items() if k != "by_k"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
