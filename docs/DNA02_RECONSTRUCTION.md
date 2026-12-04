# DNA-02 reconstruction in NeoAG

Integrated from the DNA-02 peptide reconstruction evaluation (audit
repo `audit-round-2`, `DNA_02_PEPTIDE_RECONSTRUCTION`); the evaluation protocol,
scoring and conclusions live there and are not duplicated here.

## What this package adds

Three DNA constructors become available side by side, with the original
constructor untouched and still the default:

| Constructor | Module | CLI |
|---|---|---|
| original (extract-variant-peptides) | `src/neoag/vep/extract_peptides.py` | `extract-variant-peptides` |
| neoepiscope (with or without HP phasing) | `src/neoag/reconstruction/neoepiscope.py` | `reconstruct-neoepiscope` |
| enhanced Isovar | `src/neoag/reconstruction/isovar.py` + `isovar_kmers.py` | `reconstruct-isovar`, `isovar-to-kmers` |

Supporting pieces:

* `haplotype.py` — selective haplotyping: HP tags only read-resolved cis
  pairs.  Trans pairs and unphased pairs stay untagged and are recorded as
  such in the summary; nothing is forced into a haplotype model the reads
  do not support.
* `combine.py` — union + dedup of the two constructors, keyed by
  `(vid, peptide)`, carrying per-source provenance (`both` / `neoepiscope`
  / `isovar`), transcript(s), gene(s), VAF, paired-normal epitope, Isovar
  read/fragment/sequence counts, representative protein sequence and
  haplotype state.
* `adapter.py` — combined rows -> `raw_events.tsv` / `raw_peptides.tsv`
  through the same adapter functions the original constructor feeds
  (`event_from_variant_row`, `peptide_from_variant_row`), so scoring and
  ranking see no new mechanism.  `--rna-evidence evidence_shard*.tsv`
  attaches the RNA evidence profile to every downstream peptide record;
  a candidate with no evidence row is `UNASSESSED`, never blank.
* `rna_evidence.py` — peptide-specific RNA evidence profile,
  annotation only.  It never ranks, filters or excludes; absence of RNA
  evidence is never an exclusion.

## What this package deliberately does not add

* The experimental RNA evidence **ranking** of DNA-02.  The evidence
  profile is annotation; it does not enter the production ranking.
* Whole-genome haplotyping.  Phasing applies only to the read-resolved
  pairs the phase-sensitivity screen identified.
* A mandatory Isovar `run` route.  `protein-sequences` is the standard
  route; `run` output is consumed when supplied (`--isovar-run-csv`) but
  nothing requires it.
* Any base-quality or "native" Isovar filter beyond the measured
  configuration (`--min-mapping-quality 20`,
  `--drop-secondary-alignments`, `--max-protein-sequences-per-variant 0`).

## WT peptide and ambiguity

`wildtype_peptide` is filled only where it is derivable:

* from the RNA evidence module's REF translation when exactly one REF
  k-mer agrees across the encoding transcripts (`WT_AVAILABLE`,
  source `DERIVED_FROM_RNA`);
* else from neoepiscope's paired-normal epitope when it is single-valued
  (`DERIVED_FROM_PAIRED_NORMAL`);
* otherwise the field is blank and the status is `WT_UNAVAILABLE`.
  Ambiguity (several distinct REF k-mers for one candidate) is recorded as
  such, never silently resolved.

`mutation_position_in_peptide` is derived only when the WT k-mer is known
and the two sequences differ at exactly one position.

## Configuration

`configs/reconstruction/dna02_v1.toml` records every threshold with its
value and its role.  Constructor selection is a config choice
(`[constructor] mode`); `original` is the default and
`original_fallback = true` keeps the original constructor reachable.

`pyproject.toml` gains the optional extra
`reconstruction = ["pysam>=0.22"]`; `neoag` itself does not require pysam.
The reconstruction modules raise an explicit ImportError pointing at
the extra instead of failing deep inside a run.

## Downstream focus

The MHC-I consumer focus is 8-11 aa (the MHC-II lane 13-25 stays
selectable), matching the DNA-02 evaluation's long-peptide capability
that is kept but not forced.

## Provenance

Every reconstruction row carries:

* `reconstruction_source` — `both` / `neoepiscope` / `isovar`;
* `reconstruction_haplotype` / `..._partner` — `cis` / `trans` / `unphased`
  / `not_in_phased_pair`;
* `reconstruction_iso_reads` / `..._fragments` / `..._sequences` — Isovar
  support counts (admission-floor-exempt for neoepiscope-borne rows);
* `reconstruction_neo_vaf` / `..._neo_paired_normal` — neoepiscope's own
  measured columns;
* `wildtype_peptide_source` — which evidence produced the WT k-mer;
* `reconstruction_rna_evidence` — `grade=...;flags=...;missing=...`
  when the evidence module was run, else `UNASSESSED`;
* `reconstruction_wt_status` / `reconstruction_multi_aa_flag` — the
  original constructor's vocabulary, kept beside the contract columns.

`rich_*` Isovar `run` columns stay on the provenance sidecar; they are
variant-scope fields and are never reinterpreted as event statistics.

## Reproducing the DNA-02 evaluation

The TRAIN/HELD-OUT 50:50 split (seed 20261201) was the evaluation's
experimental mechanism only.  Production measurement uses all
qualified RNA molecules (`--molecule-scope all`, the default);
`train` remains selectable to reproduce the evaluation.
