"""DNA-02 reconstruction: neoepiscope, selective haplotyping and enhanced Isovar.

These modules add the DNA-02 constructors to NeoAG without touching the
original constructor.  The original path (``extract-variant-peptides`` →
``variant_peptide_rows_to_raw_tables``) stays the default and remains
selectable; everything here writes the same raw-table contract, so scoring and
ranking see no new mechanism.

Modules
-------
rna_reference      frozen RNA projection kernel (verbatim from the DNA-02 audit)
rna_evidence       peptide-specific RNA evidence profile (annotation only)
neoepiscope        neoepiscope prep/call driver (with or without HP phasing)
haplotype          selective HP tagging of a coding-universe VCF
isovar             enhanced Isovar runner with workload-aware sharding
isovar_kmers       Isovar protein sequences -> variant-anchored k-mers
combine            union + dedup with per-source provenance
adapter            combined rows -> raw_events/raw_peptides

Nothing in this package re-ranks, filters on RNA evidence, or changes APPM
weights.  The experimental RNA ranking of DNA-02 is deliberately not ported.
"""

from __future__ import annotations

__all__ = [
    "rna_reference",
    "rna_evidence",
    "neoepiscope",
    "haplotype",
    "isovar",
    "isovar_kmers",
    "combine",
    "adapter",
]
