"""Peptide-specific RNA evidence module (production port, DNA-02 2026-12-04).

Constructor-independent measurement layer: for every candidate peptide it
records the complete molecule-level RNA evidence profile of the RNA BAM.  It
is given a candidate; it never proposes one, never re-ranks, never selects.
A candidate from neoepiscope, from Isovar or from both goes through exactly
the same code path: the only inputs are the variant, the peptide, its length
and the reads.

It imports the frozen projection kernel (neoag.reconstruction.rna_reference)
and reuses its machinery unchanged: load_gtf / coding_index / tx_at, ReadCtx,
junction_compatible, allele_of, assign_halves, window_bounds, _walk, project,
peptides_from.  Nothing in that kernel is modified.

WHAT IT RECORDS (nothing is collapsed into one exclusive class)
  direct       independent molecules whose own projection translates the
               complete candidate peptide (the frozen reference's measure)
  assembly     several molecules together covering the peptide-encoding span
               with >= MIN_OVERLAP_NT of agreeing overlap, no gap, and
               >= ASSEMBLY_MIN_DEPTH agreeing molecules per coding base
  partial      molecules agreeing over a strict sub-region: count, which
               positions, coverage fraction, and whether the mutation-affected
               region is among them (three molecules agreeing only on a
               trivial shared flank are reported as exactly that)
  mutation     ALT / REF / other-allele molecule counts at the variant
  alternative  molecules that cover the span completely but translate to a
               different sequence, with counts and relative abundance
  reference    REF-allele molecules that cover the span and agree with the
               reference translation - recorded separately, never charged
               against the candidate
  quality      mapping quality of supporting molecules and, per span residue,
               whether it is unobserved because the read does not cover it or
               because the base is aligned below the quality threshold
  compatibility  transcript/splice/coding-path and read-level haplotype state
  missing      why nothing could be said, as its own explicit state

MOLECULE SCOPE
--------------
The TRAIN/HELD-OUT 50:50 split (seed 20261201) was the DNA-02 evaluation's
experimental mechanism: the HELD-OUT half stayed untouched so the evidence
module could be scored against an independent reference.  Production
measurement uses ALL qualified ALT molecules: --molecule-scope all is the
default; train is kept selectable only to reproduce the evaluation.

THRESHOLDS
Every threshold is a command-line parameter.  The defaults are the settings
named in the 2026-12-04 instruction as initial experimental settings, not
established biological thresholds.  Three separate numbers stay separate and
are never used for each other:
  * candidate admission (Isovar 3 or 5 native supporting reads) - input only,
  * evidence classification (this module's --direct-* / --assembly-* / ...),
  * the evaluation reference, which is not consulted by this module at all.

Molecule identity is the read name.  Single-end long reads: one name is one
cDNA molecule, the same identity the frozen reference builder uses.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import resource
import statistics
import sys
import time
from collections import Counter, defaultdict

try:
    import pysam
except ImportError as exc:  # pragma: no cover - exercised only without the extra
    raise ImportError(
        "neoag.reconstruction requires pysam; install the optional extra: "
        "pip install 'neoag-event-pipeline[reconstruction]'"
    ) from exc

from . import rna_reference as rp          # noqa: E402  (frozen kernel, imported only)

K_MHCI = tuple(range(8, 12))
K_MHCII = tuple(range(13, 26))

# Primary-grade labels in priority order.  A candidate carries exactly one
# primary grade plus every evidence flag that applies, so no measurement is
# collapsed: a peptide with 6 direct molecules AND assembly support is graded
# direct_strong and still carries the assembly flag.
GRADE_ORDER = ("direct_strong", "direct", "direct_weak", "assembly", "partial",
               "alternative_sequence", "mutation_supported_unresolved",
               "unassessable")


# ----------------------------------------------------------------- candidates

def load_candidates(path, ks, min_admission=0):
    """Candidate rows keyed by vid, at (vid, peptide, k) granularity.

    min_admission is the Isovar native-support admission filter and applies
    only to Isovar-borne rows: a neoepiscope-borne candidate has no Isovar
    support count and is never dropped by it.  Admission is a candidate-set
    question, kept distinct from evidence classification.
    """
    by_vid = defaultdict(list)
    n = dropped = 0
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = int(r["k"])
            if k not in ks:
                dropped += 1
                continue
            adm = int(r["iso_n_reads"] or 0) if r["source"] != "neoepiscope" \
                else None
            if min_admission and adm is not None and adm < min_admission:
                dropped += 1
                continue
            n += 1
            by_vid[r["vid"]].append({
                "vid": r["vid"], "peptide": r["mutant_peptide"], "k": k,
                "source": r["source"], "admission": adm,
                "haplotype": r.get("haplotype", ""),
                "partner": r.get("haplotype_partner", ""),
            })
    return by_vid, n, dropped


def load_partner_index(vcf_path):
    """vid -> variant dict, for read-level haplotype checks."""
    return {v["vid"]: v for v in rp.load_vcf(vcf_path)}


# ------------------------------------------------- in-silico allele walks

class GenomeCtx:
    """ReadCtx-shaped view of one allele of the genome over a transcript.

    rp._walk reads only r2q / seq / quals / ins / dels / mapq, so this is enough
    to run the frozen projection on an in-silico allele: the reference allele
    as sequenced, and the alternate allele with the registered variant
    applied.  Their two translations define which residues the variant
    actually changes - which is what makes a partial-evidence region
    informative rather than a shared flank.
    """
    __slots__ = ("name", "seq", "quals", "mapq", "r2q", "ins", "dels", "blocks")

    def __init__(self, tx, fasta, v, allele, tag):
        seq, r2q = [], {}
        off = 0
        for s, e, _o in tx.coords():
            chunk = fasta.fetch(tx.contig, s, e).upper()
            for i in range(e - s):
                r2q[s + i] = off + i
            seq.append(chunk)
            off += e - s
        seq = list("".join(seq))
        self.name = tag
        self.mapq = 60
        self.quals = [40] * len(seq)
        self.dels = []
        self.ins = {}
        if allele == "ALT":
            al, rr = v["alt"].upper(), v["ref"].upper()
            if len(al) == len(rr):
                for i in range(len(rr)):
                    q = r2q.get(v["pos"] + i)
                    if q is None:
                        return
                    seq[q] = al[i]
            elif len(al) > len(rr):
                anchor = v["pos"] + len(rr) - 1
                if anchor in r2q:
                    self.ins[anchor] = [(b, 40) for b in al[len(rr):]]
            else:
                self.dels = [(v["pos"] + 1, v["pos"] + len(rr))]
        self.seq = "".join(seq)
        self.r2q = r2q
        self.blocks = ()


def _residues(tx, fasta, v, allele, cache):
    key = (tx.tid, v["vid"], allele)
    if key not in cache:
        ctx = GenomeCtx(tx, fasta, v, allele, key[0])
        cache[key] = rp.project(ctx, tx, v)
    return cache[key]


def affected_residues(res_ref, res_alt):
    """Residue indices of the mutant window whose identity depends on the
    variant.  Past a length change the index comparison stops being
    meaningful, so from the first divergence onward every index counts."""
    a, b = res_ref[0], res_alt[0]
    n = max(len(a), len(b))
    return {i for i in range(n)
            if (a[i] if i < len(a) else None) != (b[i] if i < len(b) else None)}


# ------------------------------------------------------------- span geometry

def span_offset(peptide, k, res_alt):
    """(offset, tid, source): anchor-relative start offset of the peptide in
    the in-silico mutant window, and the transcript it was taken from.

    Deterministic: candidates are compared against the in-silico mutant
    translation of every coding transcript containing the variant, first
    placement in (tid, offset) order wins.  None when no transcript encodes
    the candidate.
    """
    for tid, (res, ok, anc) in sorted(res_alt.items()):
        if anc is None:
            continue
        lo = max(0, anc - k + 1)
        for s in range(lo, min(anc + 1, len(res) - k + 1)):
            if res[s:s + k] == peptide and all(ok[s:s + k]):
                return s - anc, tid, "encodable"
    return None


def residue_states(ctx, tx, v, anc, off, k):
    """Per-span-residue observation state, for the base-quality column.

    rp.project's completeness flag merges "the read does not cover this
    base" with "the base is aligned but below the quality threshold".  The
    distinction is part of the evidence profile, so it is recomputed here for
    the span only (<= 25 residues), reusing the frozen window_bounds/coords.
    Returns a length-k list over {'covered','low_bq','uncovered'}.
    """
    b = rp.window_bounds(tx, v)
    if b is None:
        return None
    seq, quals = ctx.seq, ctx.quals
    lo = b[0]
    coords = tx.coords()

    def tx_to_gen(o):
        for s, e, off_ in coords:
            if o < off_:
                return None
            if o < off_ + (e - s):
                return s + (o - off_) if tx.strand == "+" \
                    else e - 1 - (o - off_)
        return None

    states = []
    for i in range(k):
        st, seen = "covered", False
        for bt in range(3):
            g = tx_to_gen(lo + 3 * (anc + off + i) + bt)
            if g is None:
                continue
            seen = True
            q = ctx.r2q.get(g)
            if q is None or q >= len(seq):
                st, seen = "uncovered", False
                break
            if any(ds <= g < de for ds, de in ctx.dels):
                st, seen = "uncovered", False
                break
            if quals and quals[q] < rp.MIN_BQ:
                st = "low_bq" if st == "covered" else st
        states.append(st if seen else "uncovered")
    return states


# ------------------------------------------------------------------- runner

class Runner:
    def __init__(self, args, cands_by_vid):
        self.a = args
        self.cands = cands_by_vid
        self.stats = Counter()
        self.t0 = time.time()
        self.variants = rp.load_vcf(args.vcf)
        self.variants = [v for v in self.variants
                         if v["vid"] in cands_by_vid]
        self.variants.sort(key=lambda v: (v["contig"], v["pos"], v["ref"],
                                          v["alt"]))
        if args.n_shards > 1:
            self.variants = [v for i, v in enumerate(self.variants)
                             if i % args.n_shards == args.shard]
        self.fasta = pysam.FastaFile(args.fasta)
        self.bam = pysam.AlignmentFile(args.bam, "rb")
        self.tx_all = rp.load_gtf(args.gtf)
        self.idx = rp.coding_index(self.tx_all, self.variants)
        self.partners = load_partner_index(args.vcf)
        self.gcache = {}

    # ---- per variant -------------------------------------------------------
    def run_variant(self, v, cands, out_rows):
        a, S = self.a, self.stats
        S["variants"] += 1
        span_end = v["pos"] + max(1, len(v["ref"]))
        mols = defaultdict(list)                 # name -> [(ctx, allele)]
        low_mapq = set()
        for r in self.bam.fetch(v["contig"], v["pos"], span_end):
            if r.is_secondary or r.is_unmapped or r.is_supplementary:
                if r.is_supplementary:
                    S["supplementary_reads_seen"] += 1
                continue
            if r.mapping_quality < a.min_mapq:
                # allele_of() can never call these informative; recorded as an
                # explicit "excluded on mapping quality" state instead of
                # being silently dropped or counted as no-evidence
                low_mapq.add(r.query_name)
                continue
            ctx = rp.ReadCtx(r)
            allele = rp.allele_of(ctx, v)
            S["mols_class_" + allele] += 1
            mols[ctx.name].append((ctx, allele))
        names = sorted(mols)
        alt_names = [n for n in names
                     if any(al == "ALT" for _c, al in mols[n])]
        ref_names = [n for n in names
                     if any(al == "REF" for _c, al in mols[n])]
        other_n = sum(1 for n in names
                      if any(al == "other" for _c, al in mols[n]))
        na_n = sum(1 for n in names
                   if all(al == "NA" for _c, al in mols[n]))
        if a.molecule_scope == "train":
            # evaluation-only: reproduce the DNA-02 split (seed 20261201)
            halves = rp.assign_halves({v["vid"]: alt_names})
            measured = {n for n in alt_names
                        if halves.get((v["vid"], n), "train") == "train"}
        else:
            halves = {}
            # production default: every qualified ALT molecule is measured;
            # the split is never silently re-applied
            measured = set(alt_names)
        S["alt_molecules"] += len(alt_names)
        S["alt_molecules_measured"] += len(measured)
        S["molecules_low_mapq"] += len(low_mapq)

        cand_tx = rp.tx_at(self.idx, v["contig"], v["pos"])
        if not cand_tx:
            S["variants_no_coding_tx"] += 1

        # ---- in-silico alleles per transcript (coding path + affected set)
        res_alt, res_ref, affected = {}, {}, {}
        for t in cand_tx:
            pa = _residues(t, self.fasta, v, "ALT", self.gcache)
            pr = _residues(t, self.fasta, v, "REF", self.gcache)
            if pa is None:
                S["insilico_project_fail"] += 1
                continue
            res_alt[t.tid] = pa
            if pr is not None:
                res_ref[t.tid] = pr
                affected[t.tid] = affected_residues(pr, pa)
        tx_by_id = {t.tid: t for t in cand_tx}

        # ---- project every ALT molecule once, per compatible transcript;
        #      REF molecules are projected up to a cap (context evidence,
        #      deterministic by name order).
        proj = defaultdict(dict)                 # tid -> name -> entry
        tx_compat = set()
        ref_used = 0
        for name in names:
            entries = mols[name]
            is_alt = any(al == "ALT" for _c, al in entries)
            if is_alt:
                if name not in measured:   # scope: all (production) or train
                    continue
            else:
                if not ref_names or name not in ref_names:
                    continue
                if a.max_ref_molecules_per_variant and \
                        ref_used >= a.max_ref_molecules_per_variant:
                    S["ref_molecules_capped"] += 1
                    continue
                ref_used += 1
            ctxs = [c for c, al in entries if al in ("ALT", "REF")]
            used = False
            for ctx in ctxs:
                good = [t for t in cand_tx if rp.junction_compatible(
                    ctx.blocks, t.exons, a.min_junction)]
                if not good:
                    continue
                if len(good) > rp.MAX_TX_PER_MOL:
                    good = good[:rp.MAX_TX_PER_MOL]
                for t in good:
                    pr = rp.project(ctx, t, v, a.flank)
                    if pr is None:
                        S["project_fail"] += 1
                        continue
                    proj[t.tid][name] = (pr[0], pr[1], pr[2], ctx, is_alt)
                    tx_compat.add(t.tid)
                    used = True
                    S["mol_tx_projections"] += 1
            if used:
                S["ref_projected_molecules" if not is_alt
                  else "alt_projected_molecules"] += 1

        for c in cands:
            out_rows.append(self.score_candidate(
                v, c, mols, names, alt_names, ref_names, other_n, na_n,
                len(low_mapq), measured,
                halves, cand_tx, tx_by_id, res_alt, res_ref, affected, proj,
                tx_compat))

    # ---- per candidate ----------------------------------------------------
    def score_candidate(self, v, c, mols, names, alt_names, ref_names, other_n,
                        na_n, n_low_mapq, measured, halves, cand_tx, tx_by_id,
                        res_alt, res_ref, affected, proj, tx_compat):
        a, S = self.a, self.stats
        k, pep = c["k"], c["peptide"]
        S["candidates"] += 1

        # ---- direct support (the frozen reference's measure, on TRAIN only)
        direct, direct_tx, n_support_rows = set(), set(), 0
        for tid, by_name in proj.items():
            for name, (res, ok, anc, _ctx, is_alt) in by_name.items():
                if not is_alt or name not in measured:
                    continue
                lo = max(0, anc - k + 1)
                for s in range(lo, min(anc + 1, len(res) - k + 1)):
                    if res[s:s + k] == pep and all(ok[s:s + k]):
                        n_support_rows += 1
                        direct.add(name)
                        direct_tx.add(tid)
                        break

        # ---- span geometry
        sp = span_offset(pep, k, res_alt)
        encodable = sp is not None
        if encodable:
            off, span_tid, span_source = sp
        elif direct:
            off, span_source = None, "from_direct_molecule"
            for tid in sorted(proj):
                for name in sorted(direct):
                    ent = proj[tid].get(name)
                    if not ent:
                        continue
                    res, ok, anc = ent[0], ent[1], ent[2]
                    lo = max(0, anc - k + 1)
                    for s in range(lo, min(anc + 1, len(res) - k + 1)):
                        if res[s:s + k] == pep and all(ok[s:s + k]):
                            off = s - anc
                            break
                    if off is not None:
                        break
                if off is not None:
                    break
        else:
            off, span_source = -(k // 2), "anchor_centred"

        # ---- which residues the variant changes (anchor-relative)
        aff_rel, aff_state = set(), "unknown_assume_all"
        for tid, pr in res_ref.items():
            pa = res_alt.get(tid)
            if pa is None:
                continue
            anc = pa[2]
            for i in affected.get(tid, ()):
                r = i - (anc + off)
                if 0 <= r < k:
                    aff_rel.add(r)
        if res_ref:
            aff_state = "derived" if aff_rel else "none"
            if not aff_rel:
                aff_rel = set(range(k))          # cannot tell: assume all

        # ---- WT peptide derivation (where scientifically identifiable)
        # The REF translation of the same transcript, at the same span
        # coordinates, is the WT k-mer - derived, never assumed.  More than
        # one distinct REF k-mer for one candidate peptide means transcript
        # ambiguity, recorded as such, never silently resolved.
        wt_pep, wt_status = "", "SPAN_NOT_LOCATED"
        if encodable:
            ref_kmers = set()
            pr = res_ref.get(span_tid)
            if pr is None:
                wt_status = "NO_REFERENCE_TRANSLATION"
            else:
                res_r, ok_r, anc_r = pr
                start = anc_r + off
                if 0 <= start and start + k <= len(res_r) and all(ok_r[start:start + k]):
                    ref_kmers.add(res_r[start:start + k])
            # any other encoding transcript must agree; disagreement is
            # ambiguity, not a second opinion to average away
            for tid, (res, ok, anc) in sorted(res_alt.items()):
                if anc is None:
                    continue
                lo = max(0, anc - k + 1)
                for s in range(lo, min(anc + 1, len(res) - k + 1)):
                    if res[s:s + k] == pep and all(ok[s:s + k]):
                        pr2 = res_ref.get(tid)
                        if pr2 is None:
                            continue
                        res_r2, ok_r2, _ = pr2
                        if 0 <= s and s + k <= len(res_r2) and all(ok_r2[s:s + k]):
                            ref_kmers.add(res_r2[s:s + k])
            if ref_kmers and len(ref_kmers) == 1:
                wt_pep = next(iter(ref_kmers))
                wt_status = "DERIVED"
            elif len(ref_kmers) > 1:
                wt_status = "AMBIGUOUS_TRANSCRIPT"

        # ---- span-level bookkeeping over ALT TRAIN molecules
        cov_depth, cov_any = Counter(), Counter()
        part_mols, part_cover, part_informative = set(), set(), set()
        complete_match, complete_diff = set(), set()
        alt_seqs = Counter()
        ref_complete, ref_complete_match = set(), set()
        per_mol_run = {}
        mapqs, states_examples = [], {}
        for tid, by_name in proj.items():
            t = tx_by_id.get(tid)
            for name, (res, ok, anc, ctx, is_alt) in by_name.items():
                s = anc + off
                if s < 0 or s + k > len(res):
                    continue
                covered = {i for i in range(k) if ok[s + i]}
                agree = {i for i in covered if res[s + i] == pep[i]}
                if not is_alt:
                    if len(covered) == k:
                        ref_complete.add(name)
                        pr = res_ref.get(tid)
                        if pr is not None and pr[0][s:s + k] == res[s:s + k]:
                            ref_complete_match.add(name)
                    continue
                if name not in measured:
                    continue
                cov_any.update(covered)
                cov_depth.update(agree)
                run = best = 0
                for i in range(k):
                    run = run + 1 if i in agree else 0
                    best = max(best, run)
                per_mol_run[name] = max(per_mol_run.get(name, 0), best)
                if len(covered) == k:
                    if not agree:
                        complete_diff.add(name)
                        alt_seqs[res[s:s + k]] += 1
                    elif len(agree) == k:
                        complete_match.add(name)
                    else:
                        complete_diff.add(name)
                        alt_seqs[res[s:s + k]] += 1
                elif agree and not (covered - agree):
                    part_mols.add(name)
                    part_cover.update(covered)
                    if covered & aff_rel:
                        part_informative.add(name)
                if (agree or covered) and len(states_examples) < 2 \
                        and t is not None:
                    st = residue_states(ctx, t, v, anc, off, k)
                    if st:
                        states_examples[name] = st
        mapqs = [proj[tid][n][3].mapq for tid, by_name in proj.items()
                 for n in set(direct | part_mols) & set(by_name)]

        # ---- assembly conditions
        depth_min = min((cov_depth.get(i, 0) for i in range(k)), default=0)
        gapless = all(cov_depth.get(i, 0) >= 1 for i in range(k))
        min_run_res = -(-a.min_overlap_nt // 3)    # coding nt -> residues
        contributing = {m for m, run in per_mol_run.items()
                        if run >= min_run_res}
        asm_ok = bool(gapless and depth_min >= a.assembly_min_depth and
                      len(contributing) >= a.assembly_min_depth)

        # ---- partial quality guard
        cov_frac = len(part_cover) / k if part_cover else 0.0
        partial_ok = (len(part_informative) >= a.partial_min_molecules and
                      cov_frac >= a.partial_min_coverage and
                      (not aff_rel or aff_rel <= part_cover))

        # ---- alternative sequences / relative abundance
        n_span_complete = len(complete_match) + len(complete_diff)
        n_alt_other = len(complete_diff)

        # ---- read-level haplotype compatibility
        part_state, p_ovl, p_alt = "no_partner", 0, 0
        if c["partner"] and c["partner"] in self.partners:
            pv = self.partners[c["partner"]]
            part_state = "partner_not_covered"
            support = direct | part_mols | contributing
            for name in support:
                for ctx, _al in mols.get(name, []):
                    if not ctx.blocks:
                        continue
                    lo, hi = ctx.blocks[0][0], ctx.blocks[-1][1]
                    if lo <= pv["pos"] < hi:
                        p_ovl += 1
                        if rp.allele_of(ctx, pv) == "ALT":
                            p_alt += 1
                        part_state = "checked"
            if c["haplotype"] == "trans":
                part_state = "trans_not_testable_by_one_molecule"

        # ---- grade (primary) and flags (all that apply)
        n_direct = len(direct)
        flags = []
        if n_direct >= a.direct_strong:
            flags.append("direct_strong")
        elif n_direct >= a.direct_supported:
            flags.append("direct")
        elif n_direct >= 1:
            flags.append("direct_weak")
        if asm_ok:
            flags.append("assembly")
        if partial_ok:
            flags.append("partial")
        if n_alt_other >= a.alternative_min_molecules and encodable:
            flags.append("alternative_sequence")
        if len(measured) >= a.mutation_min_alt:
            flags.append("mutation_supported")
        # primary grade = highest-priority satisfied label; the mutation-level
        # flag maps onto its own grade name so "ALT observed, sequence
        # unverified" is never confused with "no ALT molecule at all"
        grade = "unassessable"
        for g in GRADE_ORDER:
            if g in flags or (g == "mutation_supported_unresolved"
                              and "mutation_supported" in flags):
                grade = g
                break

        # ---- missing / unassessable reason, kept explicit
        if not names:
            missing = "no_molecule_at_variant"
        elif not alt_names:
            missing = "no_alt_molecule_at_variant"
        elif not measured:
            missing = "no_measured_alt_molecule"
        elif not tx_compat:
            missing = "no_junction_compatible_transcript"
        elif not encodable and not direct:
            missing = "not_encodable_by_gencode_cds"
        elif not cov_any:
            missing = "no_molecule_covers_peptide_span"
        elif not cov_depth:
            missing = "no_agreeing_molecule"
        else:
            missing = ""

        S["grade_" + grade] += 1
        if missing:
            S["missing_" + missing] += 1
        top_alt = alt_seqs.most_common(3)
        return {
            "vid": v["vid"], "peptide": pep, "k": k, "source": c["source"],
            "admission_reads": "" if c["admission"] is None else c["admission"],
            "haplotype": c["haplotype"], "partner": c["partner"],
            "n_tx_cds": len(cand_tx),
            "n_tx_mol_compatible": len(tx_compat),
            "n_tx_encoding": sum(
                1 for tid, (res, ok, anc) in res_alt.items()
                if anc is not None and any(
                    res[s:s + k] == pep and all(ok[s:s + k])
                    for s in range(max(0, anc - k + 1),
                                   min(anc + 1, len(res) - k + 1)))),
            "span_offset": off, "span_source": span_source,
            "encodable": int(encodable),
            "affected_residues": _ranges(sorted(aff_rel)),
            "affected_state": aff_state,
            "wildtype_peptide": wt_pep,
            "wildtype_peptide_status": wt_status,
            "n_molecules_at_variant": len(names),
            "n_alt_molecules": len(alt_names),
            "n_alt_molecules_measured": len(measured),
            "molecule_scope": a.molecule_scope,
            "n_ref_molecules": len(ref_names),
            "n_other_molecules": other_n,
            "n_na_molecules": na_n,
            "n_low_mapq_molecules": n_low_mapq,
            "n_support_projection_rows": n_support_rows,
            "n_direct": n_direct,
            "n_direct_tx": len(direct_tx),
            "molecule_dedup_rows_collapsed": n_support_rows - n_direct,
            "mapq_median_support": (statistics.median(mapqs) if mapqs
                                     else ""),
            "mapq_min_support": (min(mapqs) if mapqs else ""),
            "span_residue_states": _states_example(states_examples),
            "n_partial": len(part_mols),
            "n_partial_informative": len(part_informative),
            "partial_positions": _ranges(sorted(part_cover)),
            "partial_coverage_fraction": round(cov_frac, 4),
            "partial_covers_affected": int(bool(aff_rel) and
                                           aff_rel <= part_cover),
            "assembly_ok": int(asm_ok),
            "assembly_depth_min": depth_min,
            "assembly_gapless": int(gapless),
            "assembly_molecules": len(contributing),
            "assembly_min_overlap_nt": a.min_overlap_nt,
            "n_span_complete": n_span_complete,
            "n_span_complete_matching": len(complete_match),
            "n_span_complete_diverging": n_alt_other,
            "alt_sequence_abundance": (
                "" if not n_span_complete else
                ";".join(f"{s}:{n / n_span_complete:.3f}"
                         for s, n in top_alt)),
            "n_ref_span_complete": len(ref_complete),
            "n_ref_span_matching_reference": len(ref_complete_match),
            "haplotype_partner_state": part_state,
            "n_support_mol_covering_partner": p_ovl,
            "n_support_mol_partner_alt": p_alt,
            "evidence_flags": ";".join(flags),
            "grade": grade,
            "missing_reason": missing,
        }

    # ---- driver -----------------------------------------------------------
    def run(self):
        a = self.a
        os.makedirs(a.outdir, exist_ok=True)
        rows = []
        t0 = time.time()
        for i, v in enumerate(self.variants):
            cands = self.cands.get(v["vid"], [])
            if not cands:
                continue
            self.run_variant(v, cands, rows)
            if (i + 1) % 25 == 0:
                print(f"shard {a.shard} {i + 1}/{len(self.variants)} "
                      f"rows={len(rows)} t={time.time() - t0:.0f}s",
                      file=sys.stderr, flush=True)
        out_path = os.path.join(a.outdir, f"evidence_shard{a.shard:02d}.tsv")
        fields = list(rows[0]) if rows else ["vid"]
        with open(out_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        ru = resource.getrusage(resource.RUSAGE_SELF)
        man = {
            "shard": a.shard, "variants": self.stats["variants"],
            "candidates": self.stats["candidates"], "rows": len(rows),
            "wall_s": round(time.time() - t0, 1),
            "cpu_s": round(ru.ru_utime + ru.ru_stime, 1),
            "peak_rss_mib": round(ru.ru_maxrss / 1024, 1),
            "out_path": out_path, "out_bytes": os.path.getsize(out_path),
            "stats": dict(self.stats),
            "config": {kk: val for kk, val in vars(a).items()
                       if not kk.startswith("_")
                       and isinstance(val, (str, int, float, bool,
                                            type(None)))},
        }
        with open(os.path.join(a.outdir, f"manifest_shard{a.shard:02d}.json"),
                  "w") as fh:
            json.dump(man, fh, indent=1, sort_keys=True)
        return man


def _ranges(idxs):
    """[0,1,2,5] -> '0-2,5' (compact residue ranges)."""
    out, run = [], None
    for i in idxs:
        if run and i == run[1] + 1:
            run[1] = i
            continue
        if run:
            out.append(run)
        run = [i, i]
    if run:
        out.append(run)
    return ",".join(str(s) if s == e else f"{s}-{e}" for s, e in out)


def _states_example(states):
    """Compact per-residue observation states for up to two supporting
    molecules: '.' covered, 'q' aligned below the base-quality threshold,
    '-' not observed by that read."""
    items = list(states.items())[:2]
    m = {"covered": ".", "low_bq": "q", "uncovered": "-"}
    return ";".join(f"{n}:{''.join(m[s] for s in st)}"
                    for n, st in items)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--class", dest="klass", default="mhci")
    ap.add_argument("--min-admission", type=int, default=0,
                    help="Isovar native-support admission applied to the "
                         "candidate set only (0 = the wider 3-read set)")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--n-shards", type=int, default=1)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-ref-molecules-per-variant", type=int, default=400)
    # ---- evidence thresholds (all configurable; instruction defaults)
    ap.add_argument("--direct-strong", type=int, default=5)
    ap.add_argument("--direct-supported", type=int, default=3)
    ap.add_argument("--assembly-min-depth", type=int, default=3)
    ap.add_argument("--min-overlap-nt", type=int, default=15,
                    help="primary 15 coding nt (= 5 aa); 9 is the alternative")
    ap.add_argument("--partial-min-molecules", type=int, default=3)
    ap.add_argument("--partial-min-coverage", type=float, default=0.6)
    ap.add_argument("--mutation-min-alt", type=int, default=3)
    ap.add_argument("--alternative-min-molecules", type=int, default=3)
    ap.add_argument("--molecule-scope", choices=("all", "train"), default="all",
                    help="production default 'all': every qualified ALT molecule "
                         "is measured. 'train' reproduces the DNA-02 evaluation "
                         "split (seed 20261201) and exists for verification only.")
    ap.add_argument("--min-mapq", type=int, default=rp.MIN_MAPQ,
                    help="mapping-quality floor; reads below it are recorded "
                         "as n_low_mapq_molecules, never as absence of RNA")
    ap.add_argument("--min-junction", type=int, default=rp.MIN_JUNCTION)
    ap.add_argument("--flank", type=int, default=rp.FLANK)
    a = ap.parse_args(argv)
    man = run(a)
    print(json.dumps({k: man[k] for k in
                      ("shard", "variants", "candidates", "rows", "wall_s",
                       "cpu_s", "peak_rss_mib", "stats")}, indent=1,
                     sort_keys=True))
    return man


def run(a):
    """Execute a parsed-args run; returns the manifest."""
    if a.min_mapq < rp.MIN_MAPQ:
        raise SystemExit(f"--min-mapq {a.min_mapq} is below the frozen reference "
                         f"builder's own floor ({rp.MIN_MAPQ}); allele_of() applies "
                         f"that floor regardless, so lowering it here would only "
                         f"create uninformative molecules")
    ks = K_MHCI if a.klass == "mhci" else K_MHCII if a.klass == "mhcii" \
        else tuple(int(x) for x in a.klass.split(","))
    by_vid, kept, dropped = load_candidates(a.candidates, ks,
                                            a.min_admission)
    r = Runner(a, by_vid)
    if a.limit:
        r.variants = r.variants[:a.limit]
    man = r.run()
    man["candidates_kept"] = kept
    man["candidates_dropped"] = dropped
    return man


if __name__ == "__main__":
    main()
