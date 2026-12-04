"""Variant identity against a coding-universe VCF.

Ported from the DNA-02 evaluation scorer (work/eval_20261201/
score_tools_vs_reference.py, functions load_universe/to_vid), unchanged in
behaviour.  A tool row is mapped to the universe variant it describes,
tolerating the indel conventions measured in the DNA-02 audit:

* neoepiscope reports a deletion at POS+1 with the deleted bases as REF and
  ``*`` as ALT;
* it reports an insertion at POS with ``*`` as REF.

When a position is not unique in the universe the index holds ``None`` so the
row is reported unmapped instead of being guessed onto the wrong variant.
"""

from __future__ import annotations


class Universe(dict):
    """Exact (chrom, pos, ref, alt) keys plus the indel-convention indexes."""

    def __init__(self, exact, by_del, by_ins, by_pos, by_span):
        super().__init__(exact)
        self.by_del = by_del
        self.by_ins = by_ins
        self.by_pos = by_pos
        self.by_span = by_span

    def vid_of(self, chrom, pos, ref, alt):
        return to_vid(chrom, pos, ref, alt, self)


def load_universe(vcf: str) -> Universe:
    u, by_del, by_ins, by_pos, by_span = {}, {}, {}, {}, {}
    with open(vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
            vid = f"{chrom}_{pos}_{ref}_{alt}"
            u[(chrom, pos, ref, alt)] = vid
            prev = by_pos.get((chrom, pos), vid)
            by_pos[(chrom, pos)] = vid if prev == vid else None
            if len(ref) > len(alt):
                span = range(pos, pos + len(ref))
            elif len(alt) > len(ref):
                span = (pos, pos + 1)
            else:
                span = (pos,)
            for p in span:
                prev = by_span.get((chrom, p), vid)
                by_span[(chrom, p)] = vid if prev == vid else None
            if len(ref) > len(alt):
                by_del[(chrom, pos + 1, ref[1:])] = vid
            elif len(alt) > len(ref):
                by_ins[(chrom, pos, alt[1:])] = vid
    return Universe(u, by_del, by_ins, by_pos, by_span)


def to_vid(chrom, pos, ref, alt, universe: Universe):
    if alt == "*" and (chrom, pos, ref) in universe.by_del:
        return universe.by_del[(chrom, pos, ref)]
    if ref == "*" and (chrom, pos, alt) in universe.by_ins:
        return universe.by_ins[(chrom, pos, alt)]
    for key in ((chrom, pos, ref, alt),
                (chrom, pos - 1, ref, alt),
                (chrom, pos + 1, ref, alt)):
        if key in universe:
            return universe[key]
    return None
