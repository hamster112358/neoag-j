"""Selective haplotyping: HP-tag only what the reads actually resolve.

Design (measured against neoepiscope 0.7.0 in the DNA-02 audit, 2026-11-30):

* ``prep -p`` groups records by ``(contig, HP_first_field)``; every HP-tagged
  record on a contig lands in ONE "BLOCK: phased".  ``call`` (without ``-i``)
  then applies each block's mutations to one transcript copy - the cis
  protein.
* The hap1/hap2 columns that decide "phased vs homozygous" are
  ``int(HP_second_field) - 1`` for the two comma-separated HP values.  GATK's
  native ``1-<PS>-<size>,2-<PS>-<size>`` gives equal values and would route the
  block to the homozygous path, so the bridge writes
  ``<block>-1-<n>,<block>-2-<n>``.
* A trans pair has no single-block representation: it is left untagged,
  which ``prep -p`` turns into two singleton blocks (each allele alone).
  That is the same peptide model as the unphased run for those variants,
  i.e. phase is not forced.
* Variants not in a read-resolved cis pair stay untagged and behave exactly
  as in the unphased run.

Unresolved pairs are preserved explicitly: the writer records every
trans/unphased pair as a variant that was deliberately not tagged, and the
summary carries the counts, so nothing is silently converted.

Allele frequency is read from the universe VCF itself (INFO ``AF`` or the first
sample's FORMAT ``AF``) and defaults to 0.5 when absent; the choice is recorded
in the summary.
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from pathlib import Path


def af_from_universe(universe_vcf):
    """(chrom, pos) -> AF, max over populated caller AF columns."""
    out = {}
    opener = gzip.open if str(universe_vcf).endswith(".gz") else open
    with opener(str(universe_vcf), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            vals = []
            m = [p for p in f[7].split(";") if p.startswith("AF=")]
            if m:
                for s in m[0][3:].split(","):
                    try:
                        vals.append(float(s))
                    except ValueError:
                        pass
            if len(f) > 9:
                fmt = f[8].split(":")
                if "AF" in fmt:
                    j = fmt.index("AF")
                    for s in f[9:]:
                        sv = s.split(":")
                        if len(sv) > j and sv[j] not in (".", ""):
                            try:
                                vals.append(float(sv[j]))
                            except ValueError:
                                pass
            if vals:
                out[(f[0], int(f[1]))] = max(vals)
    return out


def load_phase_calls(evidence_tsv):
    """(gene, chrom, pos_a, pos_b) -> (phase_call, ps)."""
    calls = {}
    with open(evidence_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ps = min(int(r["pos_a"]), int(r["pos_b"])) if r["ps_a"] not in (".", "") else None
            calls[(r["gene"], r["chrom"], int(r["pos_a"]), int(r["pos_b"]))] = (
                r["phase_call"], ps)
    return calls


def build_phased_vcf(universe_vcf, pairs_tsv, evidence_tsv, out_path):
    calls = load_phase_calls(evidence_tsv)
    afs = af_from_universe(universe_vcf)

    tagged = {}
    with open(pairs_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r["gene"], r["chrom"], int(r["pos_a"]), int(r["pos_b"]))
            call, ps = calls[k]
            for side in ("a", "b"):
                vk = (r["chrom"], int(r["pos_" + side]),
                      r["ref_" + side], r["alt_" + side])
                tagged.setdefault(vk, []).append((r["gene"], call, ps))

    cis_keys = {vk for vk, v in tagged.items() if any(c == "cis" for _, c, _ in v)}
    n_by_ps = {}
    for vk in cis_keys:
        for gene, c, ps in tagged[vk]:
            if c == "cis":
                n_by_ps[(vk[0], ps)] = n_by_ps.get((vk[0], ps), 0) + 1

    rows = []
    af_missing = 0
    with open(universe_vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
            af = afs.get((chrom, pos))
            if af is None:
                af = 0.5
                af_missing += 1
            vk = (chrom, pos, ref, alt)
            if vk in cis_keys:
                ps = next(p for g, c, p in tagged[vk] if c == "cis")
                n = n_by_ps[(chrom, ps)]
                hp = f"1-1-{n},2-2-{n}"
                rows.append((chrom, pos, ref, alt, af, f"0|1:{af:.4g}:{ps}:{hp}"))
            else:
                rows.append((chrom, pos, ref, alt, af, f"0/1:{af:.4g}"))

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=neoag.reconstruction.haplotype: selective HP from "
                 "read-level phase calls\n")
        for c in sorted({r[0] for r in rows},
                        key=lambda c: int(c[3:]) if c[3:].isdigit() else 99):
            fh.write(f"##contig=<ID={c}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write('##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
        fh.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
        fh.write('##FORMAT=<ID=HP,Number=2,Type=String,Description="Haplotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")
        for chrom, pos, ref, alt, af, sample in rows:
            fmt = "GT:AF:PS:HP" if sample.count(":") == 3 else "GT:AF"
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\t{fmt}\t{sample}\n")

    cnt = Counter(c for v in tagged.values() for _, c, _ in v)
    summary = {
        "rows": len(rows),
        "hp_tagged": len(cis_keys),
        "untagged_pair_variants": len(tagged) - len(cis_keys),
        "pair_call_participation": dict(cnt),
        "af_missing_defaulted": af_missing,
        "out": str(out_path),
    }
    return summary


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--universe-vcf", required=True)
    ap.add_argument("--pairs-tsv", required=True)
    ap.add_argument("--phase-evidence-tsv", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    s = build_phased_vcf(a.universe_vcf, a.pairs_tsv, a.phase_evidence_tsv, a.out)
    print(json.dumps(s, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
