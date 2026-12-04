"""Expand Isovar's protein sequences into variant-anchored k-mers.

Isovar reports the assembled cDNA translation per variant plus the amino-acid
interval the variant changes (half-open, 0-based indices).  The DNA-02
reference scores a peptide by whether it contains the variant's *anchor codon*,
so this adapter emits exactly the k-mers that contain the anchor residue -- the
first changed residue -- for every requested k.  Emitting every window that
touches any changed residue would overstate Isovar: for a frameshift Isovar
marks the whole novel tail as changed, while the reference and every other arm
only enumerate windows around the variant itself.

Two Isovar tables are accepted:

  protein-sequences   amino_acids / mutation_start_idx / contains_mutation
  run                 protein_sequence / protein_sequence_mutation_start_idx /
                      protein_sequence_contains_mutation

Output columns are the NeoAG long format (chrom, pos, ref, alt, mutant_peptide)
plus the k, so the scorer reads it with the ``isovar`` format.

Production port of the DNA-02 adapter (audit-round-2 0d909d848); the
peptide enumeration is unchanged.  The support floor is the candidate
admission floor (Isovar's own default 3); 5 is selectable for the stricter
policy and is never applied to neoepiscope-borne candidates.
"""
from __future__ import annotations

import argparse
import csv

K_MHCI = list(range(8, 12))
K_MHCII = list(range(13, 26))

FIELDS = (
    # (sequence, anchor, contains, support)
    ("amino_acids", "mutation_start_idx", "contains_mutation",
     "num_supporting_reads"),
    ("protein_sequence", "protein_sequence_mutation_start_idx",
     "protein_sequence_contains_mutation",
     "num_reads_supporting_top_protein_sequence"),
)


def parse_ks(text):
    out = []
    for part in text.split(","):
        if "-" in part:
            lo, hi = part.split("-")
            out.extend(range(int(lo), int(hi) + 1))
        else:
            out.append(int(part))
    return out


def truthy(value):
    return str(value).strip().lower() in ("true", "1", "1.0")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("isovar_csv")
    ap.add_argument("out_tsv")
    ap.add_argument("--ks", default="8-11,13-25")
    ap.add_argument("--min-reads", type=int, default=3,
                    help="keep only protein sequences supported by >= N reads; "
                         "3 is Isovar's own --min-alt-rna-reads default")
    a = ap.parse_args(argv)
    ks = parse_ks(a.ks)

    n_rows = n_kept = n_pep = 0
    seen = set()
    with open(a.isovar_csv) as fh, open(a.out_tsv, "w", newline="") as out:
        reader = csv.DictReader(fh)
        cols = reader.fieldnames or []
        field = next((f for f in FIELDS if f[0] in cols), None)
        if field is None:
            raise SystemExit(f"unrecognised Isovar table: {cols}")
        seq_col, anchor_col, contains_col, support_col = field
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["chrom", "pos", "ref", "alt", "mutant_peptide", "k",
                    "n_supporting_reads"])
        for r in reader:
            n_rows += 1
            seq = (r.get(seq_col) or "").strip()
            if not seq or seq.lower() in ("nan", "none"):
                continue
            try:
                anchor = int(float(r[anchor_col]))
                sup = int(float(r.get(support_col) or 0))
            except (TypeError, ValueError):
                continue
            if not truthy(r.get(contains_col)) or not 0 <= anchor < len(seq):
                continue
            if sup < a.min_reads:
                continue
            n_kept += 1
            chrom = r["chr"]
            if not chrom.startswith("chr"):
                chrom = "chr" + chrom
            for k in ks:
                for i in range(max(0, anchor - k + 1), min(anchor, len(seq) - k) + 1):
                    pep = seq[i:i + k]
                    if len(pep) != k or "X" in pep or "*" in pep:
                        continue
                    key = (chrom, r["pos"], r["ref"], r["alt"], pep, k)
                    if key in seen:
                        continue
                    seen.add(key)
                    w.writerow([chrom, r["pos"], r["ref"], r["alt"], pep, k, sup])
                    n_pep += 1
    print(f"rows={n_rows} with_anchor={n_kept} peptides={n_pep}")


if __name__ == "__main__":
    raise SystemExit(main())
