"""CLI surface for the DNA-02 reconstruction configuration.

Registered from neoag.cli.build_parser; each subcommand is a thin, explicit
wrapper: no hidden defaults beyond the module's own, every threshold visible.
"""

from __future__ import annotations

import json

from . import adapter as recon_adapter
from . import combine as recon_combine
from . import haplotype as recon_haplotype
from . import isovar as recon_isovar
from . import isovar_kmers as recon_kmers
from . import neoepiscope as recon_neo


def register_reconstruction_commands(sub):
    """Attach the six reconstruction subcommands to the top-level parser."""
    p = sub.add_parser(
        "reconstruct-neoepiscope",
        help="neoepiscope prep/call over a coding-universe VCF (with or without HP phasing)",
    )
    p.add_argument("--vcf", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--neoepiscope", required=True)
    p.add_argument("--dict-dir", required=True)
    p.add_argument("--index", required=True)
    p.add_argument("--chr-x-index", default=None)
    p.add_argument("--ks", default="8,9,10,11")
    p.add_argument("--isolate", action="store_true")
    p.set_defaults(func=cmd_reconstruct_neoepiscope)

    p = sub.add_parser(
        "selective-haplotype",
        help="HP-tag only read-resolved cis pairs; trans/unphased stay explicit",
    )
    p.add_argument("--universe-vcf", required=True)
    p.add_argument("--pairs-tsv", required=True)
    p.add_argument("--phase-evidence-tsv", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_selective_haplotype)

    p = sub.add_parser(
        "reconstruct-isovar",
        help="enhanced Isovar with workload-aware sharding (protein-sequences route)",
    )
    p.add_argument("--variants", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--isovar", required=True)
    p.add_argument("--pyensembl-cache", default=None)
    p.add_argument("--workload", default=None)
    p.add_argument("--n-shards", type=int, default=8)
    p.add_argument("--max-variants-per-shard", type=int, default=250)
    p.add_argument("--concurrency", type=int, default=1)
    p.add_argument("--mem-cap-gb", type=float, default=170.0)
    p.add_argument("--decompress-threads", type=int, default=4)
    p.add_argument("--command", choices=("protein-sequences", "run"),
                   default="protein-sequences")
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--extra-arg", action="append", default=[])
    p.add_argument("--reference", default=None)
    p.add_argument("--subset-json", default=None)
    p.add_argument("--force", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=cmd_reconstruct_isovar)

    p = sub.add_parser(
        "isovar-to-kmers",
        help="Isovar protein sequences -> variant-anchored k-mers",
    )
    p.add_argument("isovar_csv")
    p.add_argument("out_tsv")
    p.add_argument("--ks", default="8-11,13-25")
    p.add_argument("--min-reads", type=int, default=3)
    p.set_defaults(func=cmd_isovar_to_kmers)

    p = sub.add_parser(
        "combine-reconstruction",
        help="union + dedup of the two constructors with per-source provenance",
    )
    p.add_argument("--universe-vcf", required=True)
    p.add_argument("--composite-tsv", required=True)
    p.add_argument("--neoepiscope-dir", action="append", default=[])
    p.add_argument("--isovar-csv", required=True)
    p.add_argument("--isovar-run-csv", default=None)
    p.add_argument("--pairs-tsv", default=None)
    p.add_argument("--phase-evidence-tsv", default=None)
    p.add_argument("--scope", choices=("mhci", "mhcii"), default="mhci")
    p.add_argument("--min-reads", type=int, default=3)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_combine_reconstruction)

    p = sub.add_parser(
        "rna-peptide-evidence",
        help="peptide-specific RNA evidence profile (annotation only, all molecules by default)",
    )
    p.add_argument("--candidates", required=True)
    p.add_argument("--vcf", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--class", dest="klass", default="mhci")
    p.add_argument("--molecule-scope", choices=("all", "train"), default="all")
    p.add_argument("--min-admission", type=int, default=0)
    p.add_argument("--shard", type=int, default=0)
    p.add_argument("--n-shards", type=int, default=1)
    p.add_argument("--limit", type=int)
    p.add_argument("--max-ref-molecules-per-variant", type=int, default=400)
    p.add_argument("--direct-strong", type=int, default=5)
    p.add_argument("--direct-supported", type=int, default=3)
    p.add_argument("--assembly-min-depth", type=int, default=3)
    p.add_argument("--min-overlap-nt", type=int, default=15)
    p.add_argument("--partial-min-molecules", type=int, default=3)
    p.add_argument("--partial-min-coverage", type=float, default=0.6)
    p.add_argument("--mutation-min-alt", type=int, default=3)
    p.add_argument("--alternative-min-molecules", type=int, default=3)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--min-junction", type=int, default=30)
    p.add_argument("--flank", type=int, default=24)
    p.set_defaults(func=cmd_rna_peptide_evidence)

    p = sub.add_parser(
        "adapt-reconstruction",
        help="combined candidates -> raw_events/raw_peptides (same contract as the original constructor)",
    )
    p.add_argument("--candidates", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--profile", required=True)
    p.add_argument("--hla-alleles", required=True)
    p.add_argument("--rna-evidence", action="append", default=[],
                   help="evidence_shard*.tsv (repeatable); annotates the "
                        "reconstruction_rna_evidence column, never ranks")
    p.add_argument("--outdir", required=True)
    p.set_defaults(func=cmd_adapt_reconstruction)

    p = sub.add_parser(
        "reconstruct-reference",
        help="RNA-only mutant peptide reference (rebuild verification entry)",
    )
    p.add_argument("--vcf", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--proteins", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--limit", type=int)
    p.add_argument("--selfcheck-n", type=int, default=200)
    p.set_defaults(func=cmd_reconstruct_reference)

    return p


def cmd_reconstruct_neoepiscope(args):
    s = recon_neo.run_neoepiscope(
        args.vcf, args.outdir, neoepiscope_bin=args.neoepiscope,
        dict_dir=args.dict_dir, index=args.index,
        chr_x_index=args.chr_x_index,
        ks=tuple(int(x) for x in args.ks.split(",")), isolate=args.isolate)
    print(json.dumps({k: v for k, v in s.items() if k != "by_k"}, indent=1))


def cmd_selective_haplotype(args):
    s = recon_haplotype.build_phased_vcf(
        args.universe_vcf, args.pairs_tsv, args.phase_evidence_tsv, args.out)
    print(json.dumps(s, indent=1))


def cmd_reconstruct_isovar(args):
    s = recon_isovar.run_sharded(
        args.variants, args.bam, args.outdir, isovar_bin=args.isovar,
        pyensembl_cache_dir=args.pyensembl_cache, workload_tsv=args.workload,
        n_shards=args.n_shards, max_variants_per_shard=args.max_variants_per_shard,
        concurrency=args.concurrency, mem_cap_gb=args.mem_cap_gb,
        decompress_threads=args.decompress_threads, command=args.command,
        min_mapq=args.min_mapq, extra_arg=tuple(args.extra_arg),
        reference_csv=args.reference, subset_json=args.subset_json,
        force=args.force, dry_run=args.dry_run)
    print(json.dumps({k: v for k, v in s.items() if k != "records"}, indent=1))


def cmd_isovar_to_kmers(args):
    recon_kmers.main([args.isovar_csv, args.out_tsv,
                      "--ks", args.ks, "--min-reads", str(args.min_reads)])


def cmd_combine_reconstruction(args):
    rows, s = recon_combine.build_combined(
        universe_vcf=args.universe_vcf, composite_tsv=args.composite_tsv,
        neoepiscope_dirs=args.neoepiscope_dir, isovar_csv=args.isovar_csv,
        scope=args.scope, min_reads=args.min_reads,
        isovar_run_csv=args.isovar_run_csv, pairs_tsv=args.pairs_tsv,
        evidence_tsv=args.phase_evidence_tsv, out_tsv=args.out)
    print(json.dumps(s, indent=1))


def cmd_rna_peptide_evidence(args):
    from . import rna_evidence
    man = rna_evidence.run(args)
    print(json.dumps({k: man[k] for k in
                      ("variants", "candidates", "rows", "wall_s",
                       "cpu_s", "peak_rss_mib")}, indent=1))


def cmd_adapt_reconstruction(args):
    with open(args.candidates) as fh:
        rows = list(__import__("csv").DictReader(fh, delimiter="\t"))
    rna_evidence = recon_adapter.load_rna_evidence(args.rna_evidence) \
        if args.rna_evidence else None
    paths = recon_adapter.write_reconstruction_tables(
        rows, sample_id=args.sample_id, profile_name=args.profile,
        hla_alleles=[x for x in args.hla_alleles.split(",") if x],
        outdir=args.outdir, rna_evidence=rna_evidence)
    print(json.dumps(paths, indent=1))


def cmd_reconstruct_reference(args):
    from . import rna_reference
    man = rna_reference.build(args.vcf, args.bam, args.gtf, args.fasta,
                          args.proteins, args.outdir, args.limit,
                          args.selfcheck_n)
    print(json.dumps({k: man[k] for k in
                      ("n_variants", "n_alleles_split_eligible", "stats")},
                     indent=1))
