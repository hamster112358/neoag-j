"""Frozen RNA projection kernel shared by the DNA-02 reference and evidence module.

Ported verbatim from the DNA-02 audit (audit-round-2 commit c95c4b083, file
work/ref_20261201/rna_peptide_reference.py).  The logic is unchanged on
purpose: every number the DNA-02 evaluation reported was produced by exactly
these functions, so re-deriving it after integration must give the same
answers.

What it does: given a variant, a coding transcript and one RNA read, place the
read on the transcript in its own frame, translate, and emit every k-mer that
contains the variant's anchor codon.  Nothing here reads a tool's output; this
is the RNA-only measurement, independent of the DNA constructor.

One construction procedure, two molecule subsets (FULL and the pre-registered
HOLDOUT half of the 50:50 split, seed 20261201).  The split exists only so the
DNA-02 evaluation had an untouched half; production evidence is measured on
all molecules (see rna_evidence.py, --molecule-scope all).

Categories per candidate peptide:
  SUPPORTED    >= 3 informative molecules translate to the peptide
  CONTRADICTED >= 3 informative molecules compatible with a transcript
               encoding the candidate, covering the peptide span, whose
               observed translation differs at at least 1 residue
  UNASSESSABLE everything else (absence of RNA is never contradiction)
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import random
import re
import sys
import time
import zlib
from bisect import bisect_right
from collections import Counter, defaultdict

try:
    import pysam
except ImportError as exc:  # pragma: no cover - exercised only without the extra
    raise ImportError(
        "neoag.reconstruction requires pysam; install the optional extra: "
        "pip install 'neoag-event-pipeline[reconstruction]'"
    ) from exc

SEED = 20261201
MIN_MAPQ = 20
MIN_BQ = 20
MIN_JUNCTION = 30
SUPPORT_MIN = 3
SPLIT_MIN = 6
MAX_TX_PER_MOL = 8
MAX_SEG_BACK = 400                          # biometric scan-back in tx_at
FLANK = 24                                  # residues either side of the codon
K_ALL = tuple(range(8, 12)) + tuple(range(13, 26))

_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {b1 + b2 + b3: _AA[i] for i, (b1, b2, b3) in
         enumerate((a, b, c) for a in _BASES for b in _BASES for c in _BASES)}
COMP = str.maketrans("ACGTN", "TGCAN")


def translate(s: str) -> str:
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def rc(s: str) -> str:
    return s.upper().translate(COMP)[::-1]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------- annotation

class Tx:
    __slots__ = ("tid", "contig", "strand", "exons", "cds", "gene",
                 "_coords", "_txlen")

    def __init__(self, tid, contig, strand, gene):
        self.tid, self.contig, self.strand, self.gene = tid, contig, strand, gene
        self.exons, self.cds, self._coords, self._txlen = [], [], None, None

    def coords(self):
        """[(g_start, g_end, tx_offset)] in transcript order (cached)."""
        if self._coords is None:
            order = self.exons if self.strand == "+" else self.exons[::-1]
            out, off = [], 0
            for s, e in order:
                out.append((s, e, off))
                off += e - s
            self._coords = out
        return self._coords

    def tx_len(self):
        if self._txlen is None:
            self._txlen = sum(e - s for s, e in self.exons)
        return self._txlen

    def cds_tx_start(self):
        """Transcript coordinate of the first CDS base (start codon)."""
        if not self.cds:
            return None
        if self.strand == "+":
            cs = self.cds[0][0]
        else:
            cs = self.cds[-1][1] - 1            # minus: CDS starts at high coord
        for s, e, off in self.coords():
            if s <= cs < e:
                return off + (cs - s if self.strand == "+" else e - 1 - cs)
        return None

    def cds_len(self):
        return sum(e - s for s, e in self.cds)


def load_gtf(path):
    tx = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            feat = f[2]
            if feat not in ("exon", "CDS"):
                continue
            m = re.search(r'transcript_id "([^"]+)"', f[8])
            if not m:
                continue
            tid = m.group(1)
            t = tx.get(tid)
            if t is None:
                g = re.search(r'gene_id "([^"]+)"', f[8])
                t = tx[tid] = Tx(tid, f[0], f[6], g.group(1) if g else "")
            if feat == "exon":
                t.exons.append((int(f[3]) - 1, int(f[4])))
            else:
                t.cds.append((int(f[3]) - 1, int(f[4])))
    for t in tx.values():
        t.exons.sort()
        t.cds.sort()
    return {k: t for k, t in tx.items() if t.exons}


def coding_index(tx_all, variants):
    """contig -> (sorted CDS starts, parallel segments) for coding transcripts."""
    want_contigs = {v["contig"] for v in variants}
    idx = {}
    for t in tx_all.values():
        if t.contig not in want_contigs or not t.cds or t.cds_len() % 3:
            continue
        starts, segs = idx.setdefault(t.contig, ([], []))
        for s, e in t.cds:
            starts.append(s)
            segs.append((s, e, t))
    for c, (starts, segs) in idx.items():
        order = sorted(range(len(starts)), key=lambda i: starts[i])
        idx[c] = ([starts[i] for i in order], [segs[i] for i in order])
    return idx


def tx_at(idx, contig, pos, back=MAX_SEG_BACK):
    entry = idx.get(contig)
    if not entry:
        return []
    starts, segs = entry
    out, seen = [], set()
    i = bisect_right(starts, pos)
    for j in range(max(0, i - back), i):
        s, e, t = segs[j]
        if s <= pos < e and t.tid not in seen:
            seen.add(t.tid)
            out.append(t)
    return out


# ----------------------------------------------------------------- BAM layer

class ReadCtx:
    """Per-molecule caches: aligned-pair map, insertions, deletions, blocks."""
    __slots__ = ("name", "seq", "quals", "mapq", "r2q", "ins", "dels", "blocks")

    def __init__(self, read):
        self.name = read.query_name
        self.seq = read.query_sequence or ""
        self.quals = read.query_qualities or []
        self.mapq = read.mapping_quality
        r2q, ins, prev = {}, defaultdict(list), None
        for q, p in read.get_aligned_pairs():
            if q is not None and p is None:
                if prev is not None:
                    ins[prev].append((self.seq[q], self.quals[q] if self.quals else 60))
            elif p is not None:
                r2q[p] = q
                prev = p
        self.r2q, self.ins = r2q, ins
        dels, p = [], read.reference_start
        blocks = []
        for op, ln in read.cigartuples or []:
            if op in (0, 7, 8):              # M/=/X advance reference
                blocks.append((p, p + ln))
                p += ln
            elif op == 2:                    # D advances reference, not query
                dels.append((p, p + ln))
                p += ln
            elif op == 3:                    # N advances reference only
                p += ln
            # 1 (I) and 4 (S) advance query only
        self.dels = dels
        self.blocks = merge_short_gaps(blocks)


def merge_short_gaps(blocks, min_junction=MIN_JUNCTION):
    if not blocks:
        return ()
    merged = [list(blocks[0])]
    for s, e in blocks[1:]:
        if s - merged[-1][1] < min_junction:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return tuple((s, e) for s, e in merged)


def tx_introns(exons):
    return [(e1, s2) for (_s1, e1), (s2, _e2) in zip(exons, exons[1:])]


def junction_compatible(blocks, exons, min_junction=MIN_JUNCTION):
    """Every block inside an exon; every read junction inside one intron."""
    bl = merge_short_gaps(blocks, min_junction)
    if not bl:
        return False
    for bs, be in bl:
        if not any(s <= bs and be <= e for s, e in exons):
            return False
    introns = tx_introns(exons)
    for (_bs, be), (ns, _ne) in zip(bl, bl[1:]):
        if not any(i_s <= be and ns <= i_e for i_s, i_e in introns):
            return False
    for bs, be in bl:
        for i_s, i_e in introns:
            if bs < i_e and i_s < be:
                return False
    return True


def allele_of(ctx, v):
    """ALT / REF / other / NA for one molecule at one variant."""
    if ctx.mapq < MIN_MAPQ:
        return "NA"
    seq, quals = ctx.seq, ctx.quals
    start, rlen, alen = v["pos"], len(v["ref"]), len(v["alt"])

    def base(p):
        q = ctx.r2q.get(p)
        if q is None or q >= len(seq) or (quals and quals[q] < MIN_BQ):
            return None
        return seq[q].upper()

    if alen == rlen:
        obs = [base(start + i) for i in range(rlen)]
        if any(b is None for b in obs):
            return "NA"
        obs = "".join(obs)
        return "ALT" if obs == v["alt"].upper() else \
               ("REF" if obs == v["ref"].upper() else "other")
    if alen > rlen:
        q, nxt = ctx.r2q.get(start + rlen - 1), ctx.r2q.get(start + rlen)
        if q is None or nxt is None:
            return "NA"
        if quals and (quals[q] < MIN_BQ or quals[nxt] < MIN_BQ):
            return "NA"
        return "ALT" if seq[q + 1:nxt].upper() == v["alt"][1:].upper() else "other"
    # deletion: anchor base aligned, variant bases removed by a read deletion
    if base(start) is None:
        return "NA"
    if any(ds <= start + 1 and start + rlen <= de for ds, de in ctx.dels):
        return "ALT"
    if all(base(start + i) is not None for i in range(1, rlen)):
        return "REF"
    return "NA"


def assign_halves(alt_reads):
    """(vid, read) -> 'train'/'holdout'; < SPLIT_MIN ALT reads stay TRAIN."""
    out = {}
    for vid, names in alt_reads.items():
        names = sorted(set(names))
        if len(names) < SPLIT_MIN:
            for n in names:
                out[(vid, n)] = "train"
            continue
        rng = random.Random(SEED ^ zlib.crc32(vid.encode()))
        rng.shuffle(names)
        half = len(names) // 2
        for n in names[:half]:
            out[(vid, n)] = "train"
        for n in names[half:]:
            out[(vid, n)] = "holdout"
    return out


# ----------------------------------------------------------------- projection

def window_bounds(t, v, flank=FLANK):
    """(lo, hi, cds0, cds_end) transcript coordinates, or None."""
    tv = None
    for s, e, off in t.coords():
        if s <= v["pos"] < e:
            tv = off + (v["pos"] - s if t.strand == "+" else e - 1 - v["pos"])
            break
    cds0 = t.cds_tx_start()
    if tv is None or cds0 is None or tv < cds0:
        return None
    codon0 = cds0 + 3 * ((tv - cds0) // 3)
    return codon0 - flank * 3, codon0 + flank * 3 + 3, cds0, cds0 + t.cds_len()


def _walk(ctx, t, v, flank=FLANK):
    """(items, flags, anchor_index) over the window in transcript order.

    Per exon the window is walked in ascending genomic order, then reverse-
    complemented as a whole for minus-strand transcripts, so item order is
    always transcript order and item 0 sits on a codon boundary.
    """
    b = window_bounds(t, v, flank)
    if b is None:
        return None
    lo, hi, _cds0, _cds_end = b
    seq, quals = ctx.seq, ctx.quals
    items, flags, pos_of, is_ins = [], [], [], []
    if lo < 0:                                   # variant codon near 5' end
        pad = -lo
        items.append("N" * pad)
        flags += [False] * pad
        pos_of += [None] * pad
        is_ins += [False] * pad

    for s, e, off in t.coords():
        ta, tb = max(off, lo), min(off + (e - s), hi)
        if ta >= tb:
            continue
        if t.strand == "+":
            glo, ghi = s + (ta - off), s + (tb - off)
        else:
            glo, ghi = e - 1 - (tb - 1 - off), e - 1 - (ta - off) + 1
        asc, afl, apos, ains = [], [], [], []
        for p in range(glo, ghi):
            if any(ds <= p < de for ds, de in ctx.dels):
                continue
            q = ctx.r2q.get(p)
            ok = q is not None and (not quals or quals[q] >= MIN_BQ)
            asc.append((seq[q] if ok else "N").upper())
            afl.append(ok)
            apos.append(p)
            ains.append(False)
            for ib, ibq in ctx.ins.get(p, []):
                ok2 = ibq >= MIN_BQ
                asc.append((ib if ok2 else "N").upper())
                afl.append(ok2)
                apos.append(p)
                ains.append(True)
        if t.strand == "-":
            items.append(rc("".join(asc)))
            afl, apos, ains = afl[::-1], apos[::-1], ains[::-1]
        else:
            items.append("".join(asc))
        flags += afl
        pos_of += apos
        is_ins += ains

    if hi > t.tx_len():
        pad = hi - t.tx_len()
        items.append("N" * pad)
        flags += [False] * pad
        pos_of += [None] * pad
        is_ins += [False] * pad

    anchor = v["pos"] + len(v["ref"]) - 1 if len(v["alt"]) > len(v["ref"]) \
        else v["pos"]
    ai = None
    for i, p in enumerate(pos_of):
        if p == anchor and not is_ins[i]:
            ai = i
            break
    if ai is None:
        return None
    return "".join(items), flags, ai


def project(ctx, t, v, flank=FLANK):
    """(residues, residue_complete_flags, anchor_residue) or None."""
    w = _walk(ctx, t, v, flank)
    if w is None:
        return None
    items, flags, ai = w
    res = translate(items)
    ok = [len(flags[3 * i:3 * i + 3]) == 3 and all(flags[3 * i:3 * i + 3])
          for i in range(len(res))]
    return res, ok, ai // 3


def peptides_from(res, ok, anchor, k_all=K_ALL):
    """{k: [peptide, ...]} - every complete k-mer containing the anchor."""
    out = {}
    for k in k_all:
        kept = []
        for s in range(max(0, anchor - k + 1), min(anchor + 1, len(res) - k + 1)):
            if not all(ok[s:s + k]):
                continue
            pep = res[s:s + k]
            if "X" in pep or "*" in pep:
                continue
            kept.append(pep)
        if kept:
            out[k] = kept
    return out


def reference_window(t, v, fasta, flank=FLANK):
    """Same window translated from the genome alone (frame self-check)."""
    b = window_bounds(t, v, flank)
    if b is None:
        return None
    lo, hi, _cds0, _cds_end = b
    out = []
    if lo < 0:
        out.append("N" * (-lo))
    for s, e, off in t.coords():
        ta, tb = max(off, lo), min(off + (e - s), hi)
        if ta >= tb:
            continue
        if t.strand == "+":
            chunk = fasta.fetch(t.contig, s + (ta - off), s + (tb - off))
        else:
            chunk = rc(fasta.fetch(t.contig, e - 1 - (tb - 1 - off),
                                   e - 1 - (ta - off) + 1))
        out.append(chunk.upper())
    if hi > t.tx_len():
        out.append("N" * (hi - t.tx_len()))
    return translate("".join(out))


def load_proteins(path):
    """transcript ID (with and without version) -> protein sequence."""
    out = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        tid, buf = None, []
        for line in fh:
            if line.startswith(">"):
                if tid:
                    _store_protein(out, tid, "".join(buf))
                field = line[1:].split("|")
                tid = field[1] if len(field) > 1 else field[0].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if tid:
            _store_protein(out, tid, "".join(buf))
    return out


def _store_protein(out, tid, seq):
    out[tid] = seq
    out[tid.split(".")[0]] = seq


def selfcheck(variants, idx, fasta, proteins, n=200, max_per_var=3):
    """Genome-only window translation must reproduce the GENCODE protein."""
    checked = mismatch = skipped = 0
    bad = []
    for v in variants[:n]:
        for t in tx_at(idx, v["contig"], v["pos"])[:max_per_var]:
            prot = proteins.get(t.tid)
            b = window_bounds(t, v)
            if prot is None or b is None:
                skipped += 1
                continue
            res = reference_window(t, v, fasta)
            if res is None:
                skipped += 1
                continue
            lo, hi, cds0, cds_end = b
            a = max(lo, cds0)
            a = lo + 3 * ((a - lo + 2) // 3)          # first full codon >= a
            z = lo + 3 * ((min(hi, cds_end) - lo) // 3)  # last full codon end
            if z <= a:
                skipped += 1
                continue
            seg = res[(a - lo) // 3:(z - lo) // 3]
            if seg.endswith("*"):
                seg = seg[:-1]
            p0 = (a - cds0) // 3
            checked += 1
            if prot[p0:p0 + len(seg)] != seg:
                mismatch += 1
                bad.append((v["vid"], t.tid, p0, seg[:20], prot[p0:p0 + 20]))
    return {"selfcheck_checked": checked, "selfcheck_mismatch": mismatch,
            "selfcheck_skipped": skipped, "selfcheck_bad": bad[:5]}


# ----------------------------------------------------------------- driver

def load_vcf(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out.append({"vid": f"{f[0]}_{f[1]}_{f[3]}_{f[4]}", "contig": f[0],
                        "pos": int(f[1]) - 1, "ref": f[3], "alt": f[4],
                        "kind": ("snv" if len(f[3]) == len(f[4]) == 1 else
                                 "ins" if len(f[4]) > len(f[3]) else
                                 "del" if len(f[4]) < len(f[3]) else "mnv")})
    return out


def status_of(n_sup, n_con):
    if n_sup >= SUPPORT_MIN:
        return "SUPPORTED"
    if n_con >= SUPPORT_MIN:
        return "CONTRADICTED"
    return "UNASSESSABLE"


def build(vcf_path, bam_path, gtf_path, fasta_path, proteins_path, outdir,
          limit=None, selfcheck_n=200):
    os.makedirs(outdir, exist_ok=True)
    variants = load_vcf(vcf_path)
    if limit:
        variants = variants[:limit]
    stats = Counter()
    t0 = time.time()
    fasta = pysam.FastaFile(fasta_path)
    proteins = load_proteins(proteins_path) if proteins_path else None
    stats["sec_proteins"] = round(time.time() - t0, 1)
    t0 = time.time()
    tx_all = load_gtf(gtf_path)
    idx = coding_index(tx_all, variants)
    stats["sec_gtf"] = round(time.time() - t0, 1)

    if proteins is not None:
        t0 = time.time()
        sc = selfcheck(variants, idx, fasta, proteins, n=selfcheck_n)
        stats["sec_selfcheck"] = round(time.time() - t0, 1)
        stats.update({k: v for k, v in sc.items() if k != "selfcheck_bad"})
        stats["selfcheck_bad"] = len(sc["selfcheck_bad"])
        for row in sc["selfcheck_bad"]:
            print("SELFCHECK-BAD", row, file=sys.stderr)
        if sc["selfcheck_mismatch"]:
            raise SystemExit("frame self-check failed: %d mismatch" %
                             sc["selfcheck_mismatch"])

    bam = pysam.AlignmentFile(bam_path, "rb")
    alt_reads = defaultdict(list)
    proj = defaultdict(lambda: defaultdict(list))   # vid -> tid -> [(mol,res,ok,anc)]
    per_variant = {}                                # vid -> [tid, ...]

    t0 = time.time()
    for v in variants:
        ctxs = []
        for r in bam.fetch(v["contig"], v["pos"], v["pos"] + max(1, len(v["ref"]))):
            if r.is_supplementary or r.is_secondary or r.is_unmapped:
                continue
            ctx = ReadCtx(r)
            if allele_of(ctx, v) == "ALT":
                ctxs.append(ctx)
        stats["variants"] += 1
        stats["variants_with_alt" if ctxs else "variants_no_alt"] += 1
        if stats["variants"] % 200 == 0:
            print(f"progress {stats['variants']}/{len(variants)} "
                  f"alt_mol={stats['alt_mol']} "
                  f"no_tx={stats['alt_mol_no_compatible_tx']} "
                  f"t={time.time() - t0:.0f}s", file=sys.stderr, flush=True)
        alt_reads[v["vid"]] = [c.name for c in ctxs]
        cand = tx_at(idx, v["contig"], v["pos"])
        tids = []
        for ctx in ctxs:
            good = [t for t in cand if junction_compatible(ctx.blocks, t.exons)]
            if not good:
                stats["alt_mol_no_compatible_tx"] += 1
                continue
            if len(good) > MAX_TX_PER_MOL:
                good = good[:MAX_TX_PER_MOL]
            stats["alt_mol"] += 1
            for t in good:
                pr = project(ctx, t, v)
                if pr is None:
                    stats["project_fail"] += 1
                    continue
                proj[v["vid"]][t.tid].append((ctx.name, pr[0], pr[1], pr[2]))
                if t.tid not in tids:
                    tids.append(t.tid)
        per_variant[v["vid"]] = tids
    stats["sec_variant_loop"] = round(time.time() - t0, 1)

    halves = assign_halves(alt_reads)

    # ---- aggregation: candidate peptides, support and contradiction
    t0 = time.time()
    agg = defaultdict(lambda: {"sup": set(), "con": set(), "tx": set(),
                               "sup_h": set(), "con_h": set()})
    molecules = []                                   # rows for molecules.tsv
    for vid, by_tx in proj.items():
        for tid, entries in by_tx.items():
            cand_peps = defaultdict(set)             # (k, pep) -> starts
            groups = defaultdict(set)                # (res, ok) -> molecules
            for mol, res, ok, anc in entries:
                groups[(res, tuple(ok))].add(mol)
                for k, lst in peptides_from(res, ok, anc).items():
                    for pep in lst:
                        for s in range(max(0, anc - k + 1),
                                       min(anc + 1, len(res) - k + 1)):
                            if res[s:s + k] == pep and all(ok[s:s + k]):
                                cand_peps[(k, pep)].add(s)
                molecules.append((vid, mol, halves.get((vid, mol), "train"),
                                  tid, anc, len(res), res,
                                  "".join("1" if x else "0" for x in ok)))
            for (k, pep), starts in cand_peps.items():
                A = agg[(vid, pep, k)]
                A["tx"].add(tid)
                for (res, ok), names in groups.items():
                    hit = miss = False
                    for s in starts:
                        if not all(ok[s:s + k]):
                            continue
                        if res[s:s + k] == pep:
                            hit = True
                        else:
                            miss = True
                    if hit:                          # molecule does carry it
                        A["sup"] |= names
                        A["sup_h"] |= {n for n in names
                                       if halves.get((vid, n)) == "holdout"}
                    elif miss:                       # covers span, differs
                        A["con"] |= names
                        A["con_h"] |= {n for n in names
                                       if halves.get((vid, n)) == "holdout"}
    has_peps = {vid for vid, _p, _k in agg}

    # ---- outputs
    stats["sec_aggregation"] = round(time.time() - t0, 1)
    t0 = time.time()
    mol_path = os.path.join(outdir, "molecules.tsv")
    with open(mol_path, "w") as fh:
        fh.write("vid\tread\thalf\ttid\tanchor_res\tn_res\tresidues\tflags\n")
        for row in sorted(molecules):
            fh.write("\t".join(str(x) for x in row) + "\n")

    def write_ref(subset):
        if subset == "full":
            sup_k, con_k = "sup", "con"
        else:
            sup_k, con_k = "sup_h", "con_h"
        path = os.path.join(outdir, f"reference_peptides_{subset}.tsv")
        with open(path, "w") as fh:
            fh.write("vid\tpeptide\tk\tn_molecules\tn_contra\tn_tx\tstatus\t"
                     "ambiguous\n")
            n_by_status = Counter()
            for (vid, pep, k), A in sorted(agg.items()):
                n_sup, n_con = len(A[sup_k]), len(A[con_k])
                if subset == "holdout" and n_sup + n_con == 0:
                    continue                     # not observable in this half
                st = status_of(n_sup, n_con)
                n_by_status[st] += 1
                fh.write(f"{vid}\t{pep}\t{k}\t{n_sup}\t{n_con}\t{len(A['tx'])}\t"
                         f"{st}\t{int(len(A['tx']) > 1)}\n")
        return path, n_by_status

    full_path, full_status = write_ref("full")
    hold_path, hold_status = write_ref("holdout")

    split_path = os.path.join(outdir, "allele_split.tsv")
    with open(split_path, "w") as fh:
        fh.write("vid\tkind\tn_alt_molecules\tsplit_eligible\tn_train\t"
                 "n_holdout\tn_tx\thas_peptides\n")
        elig = 0
        for v in variants:
            names = sorted(set(alt_reads.get(v["vid"], [])))
            tr = sum(1 for n in names if halves.get((v["vid"], n)) == "train")
            ho = sum(1 for n in names if halves.get((v["vid"], n)) == "holdout")
            ok = len(names) >= SPLIT_MIN
            elig += ok
            has = v["vid"] in has_peps
            fh.write(f"{v['vid']}\t{v['kind']}\t{len(names)}\t{int(ok)}\t{tr}\t"
                     f"{ho}\t{len(per_variant.get(v['vid'], []))}\t{int(has)}\n")

    outs = {
        "molecules_tsv": {"path": mol_path, "sha256": sha256_file(mol_path)},
        "full": {"path": full_path, "sha256": sha256_file(full_path),
                 "n_by_status": dict(full_status)},
        "holdout": {"path": hold_path, "sha256": sha256_file(hold_path),
                    "n_by_status": dict(hold_status)},
        "allele_split_tsv": {"path": split_path, "sha256": sha256_file(split_path)},
    }
    manifest = {
        "protocol": "DNA02_PROTOCOL_REVISED_2026-12-01.md",
        "seed": SEED, "ratio": "50:50", "split_min_alt": SPLIT_MIN,
        "support_min": SUPPORT_MIN, "k": list(K_ALL),
        "min_mapq": MIN_MAPQ, "min_bq": MIN_BQ,
        "min_junction": MIN_JUNCTION, "max_tx_per_mol": MAX_TX_PER_MOL,
        "flank_residues": FLANK,
        "n_variants": len(variants),
        "n_alleles_split_eligible": elig,
        "inputs": {name: {"path": p, "sha256": sha256_file(p)}
                   for name, p in (("vcf", vcf_path), ("bam", bam_path),
                                   ("gtf", gtf_path), ("fasta", fasta_path),
                                   ("proteins", proteins_path))
                   if p is not None},
        "outputs": outs,
        "stats": dict(stats),
    }
    with open(os.path.join(outdir, "split_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)
    stats["sec_outputs"] = round(time.time() - t0, 1)
    return manifest

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--proteins", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--selfcheck-n", type=int, default=200)
    a = ap.parse_args(argv)
    m = build(a.vcf, a.bam, a.gtf, a.fasta, a.proteins, a.outdir,
              a.limit, a.selfcheck_n)
    print(json.dumps({k: m[k] for k in
                      ("n_variants", "n_alleles_split_eligible", "stats")},
                     indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
