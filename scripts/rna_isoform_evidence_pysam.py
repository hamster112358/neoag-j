#!/usr/bin/env python3
"""Isoform-specific RNA allele evidence: counts split by candidate transcript.

Why this script exists
----------------------
The deployed path (scripts/rna_allele_counts_pysam.py) counts ref/alt reads at
a genomic locus, which is the right unit for "is the mutant allele expressed",
but it is the only unit: src/neoag/adapters/rna_vaf.py indexes that table by
chrom:pos:ref>alt (or event id / gene) and choose_rna_vaf_support() looks a
peptide row up with those keys only, so every transcript carrying the variant
inherits the same rna_alt_reads / rna_depth / rna_vaf and therefore the same
state from evidence_states.derive_rna_support().  When the mutant molecules
come from one isoform, the other isoform's peptides are credited with them too.

This script keeps the genomic count intact and adds the missing dimension.  A
read supports a transcript only when BOTH hold:

  1. it carries the mutant allele at the locus - the deployed counter's
     classify_observation() is imported, not copied, so allele calls cannot
     drift between the two scripts;
  2. its splice chain is compatible with that transcript's exon structure:
     the anchor lies in a transcript exon and inside a read block, every read
     intron falls inside a single transcript intron, and no read block
     overlaps a transcript intron.  Reference gaps shorter than
     --min-junction-len (default 30 bp) are alignment indels rather than
     splice junctions and are merged into the surrounding read block first,
     so a 1 bp D inside an exon cannot demand a 1 bp transcript intron.

Mutant reads are then reported, never guessed:

  unique        - compatible with this transcript and no other candidate
  multi_isoform - compatible with more than one candidate
  unassignable  - compatible with no candidate (novel junction, or the anchor
                  is exonic in none of them): insufficient information
  incompatible  - mutant reads that cannot have come from this transcript

An incompatible or unassignable read is never converted into a measured zero
for a transcript, and zero transcript coverage is reported as
TRANSCRIPT_NO_COVERAGE (unassessed), never as RNA_NEGATIVE.  Turning counts
into a state is not redefined here: feed the row through
evidence_states.derive_rna_support() with the production ranking profile, the
same call arm A uses.

Annotation: pass --gtf more than once to merge releases in priority order.
The candidate peptides can come from several releases, and on the H2009 set no
single local annotation covers all of them (GENCODE v49 732/735, the
reconstruction's CTAT annotation 710/735, union 735/735).  First file wins for
a transcript present in several; differing chains are counted as conflicts in
the run summary rather than silently overwritten, and cache reuse is refused
when the input files change.

Usage
  PYTHONPATH=<repo>/src python3 scripts/rna_isoform_evidence_pysam.py \
      --somatic-vcf somatic.vcf --rna-bam rna.sorted.bam \
      --gtf reconstruction_ref_annot.gtf --gtf gencode.v49.annotation.gtf.gz \
      [--transcripts candidate_tx.txt] [--exon-cache tx_exons.tsv] \
      --output-tsv rna_isoform_counts.tsv [--reads-tsv rna_isoform_reads.tsv]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import re
from collections import defaultdict
from pathlib import Path


def _load_deployed_counter():
    """Import the deployed counter so allele classification is shared."""
    path = Path(__file__).resolve().with_name("rna_allele_counts_pysam.py")
    spec = importlib.util.spec_from_file_location("neoag_rna_allele_counts", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


COUNTER = _load_deployed_counter()
TX_ID_RE = re.compile(r'transcript_id "([^"]+)"')


def bare_tx(tx_id: str) -> str:
    return tx_id.split(".")[0]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--somatic-vcf", type=Path, required=True)
    p.add_argument("--rna-bam", type=Path, required=True)
    p.add_argument("--gtf", type=Path, action="append", required=True,
                   help="GTF(.gz) giving exon structure; repeat to merge "
                        "annotations in priority order (first wins when a "
                        "transcript appears in more than one; conflicts are "
                        "counted, never silently overwritten). Ignored with "
                        "--exon-cache.")
    p.add_argument("--transcripts", type=Path,
                   help="candidate transcript ids, one per line (version suffix "
                        "optional). Only these get rows, but ALL annotated "
                        "transcripts at the locus are still used to decide "
                        "unique vs multi-isoform.")
    p.add_argument("--exon-cache", type=Path,
                   help="TSV of exon chains to write, or reuse if it exists")
    p.add_argument("--output-tsv", type=Path, required=True)
    p.add_argument("--reads-tsv", type=Path,
                   help="optional per-read table: allele call, junction count, "
                        "compatible transcripts, assignment class")
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--min-baseq", type=int, default=13)
    p.add_argument("--min-junction-len", type=int, default=30,
                   help="reference gaps shorter than this are alignment indels, "
                        "not splice junctions, and are merged into the read "
                        "block (default 30; 99.98%% of annotated introns are "
                        ">=30 bp)")
    p.add_argument("--expected-build", default="",
                   help="same guard as the deployed counter (review C3-01)")
    p.add_argument("--allow-build-mismatch", action="store_true")
    return p.parse_args()


def load_candidate_ids(path: Path | None) -> set[str]:
    if not path:
        return set()
    ids = set()
    for line in path.read_text().splitlines():
        line = line.split("\t")[0].strip()
        if line and not line.startswith("#"):
            ids.add(bare_tx(line))
    return ids


def exons_from_gtf(gtf: Path, contigs: set[str]) -> dict[str, dict]:
    """tx -> {"contig": str, "exons": [(start, end), ...]} 0-based half-open.

    One streaming pass.  Without a candidate list every transcript on a needed
    contig is kept, because "compatible with more than one transcript" needs the
    full local annotation, not only the transcripts peptides were built on.
    """
    chains: dict[str, dict] = {}
    opener = gzip.open if str(gtf).endswith(".gz") else open
    n_lines = 0
    with opener(str(gtf), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "exon" or f[0] not in contigs:
                continue
            m = TX_ID_RE.search(f[8])
            if not m:
                continue
            tx = bare_tx(m.group(1))
            entry = chains.setdefault(tx, {"contig": f[0], "exons": []})
            entry["exons"].append((int(f[3]) - 1, int(f[4])))
            n_lines += 1
    for entry in chains.values():
        entry["exons"].sort()
    print(f"gtf exon lines={n_lines} transcripts={len(chains)}", flush=True)
    return chains


def merge_gtfs(paths: list[Path], contigs: set[str]) -> tuple[dict[str, dict], list[dict]]:
    """Priority-ordered merge: first file wins per transcript.

    The candidate peptides come from more than one annotation release, and no
    single local annotation contains all of them (measured on the H2009 set:
    GENCODE v49 has 732/735, the reconstruction's CTAT annotation 710/735,
    union 735/735).  Merging is therefore necessary - and must be explicit:
    a transcript present in several files with different exon chains is a
    conflict, counted and reported, with the first file's chain used.
    """
    chains: dict[str, dict] = {}
    stats: list[dict] = []
    for path in paths:
        parsed = exons_from_gtf(path, contigs)
        added = conflict = confirmed = 0
        for tx, entry in parsed.items():
            if tx not in chains:
                chains[tx] = entry
                added += 1
            elif chains[tx]["exons"] == entry["exons"]:
                confirmed += 1
            else:
                conflict += 1
        stats.append({"file": str(path), "transcripts": len(parsed),
                      "added": added, "identical_to_earlier": confirmed,
                      "conflicting_chain_kept_first": conflict})
        print(f"gtf {path}: transcripts={len(parsed)} added={added} "
              f"identical={confirmed} conflicts={conflict}", flush=True)
    print(f"merged transcripts={len(chains)}", flush=True)
    return chains, stats


def load_or_build_exons(args, contigs: set[str]) -> tuple[dict[str, dict], list[dict]]:
    if args.exon_cache and args.exon_cache.is_file():
        meta = args.exon_cache.with_suffix(".inputs.json")
        want = [{"path": str(p), "size": p.stat().st_size} for p in args.gtf]
        if meta.is_file() and json.loads(meta.read_text()) == want:
            chains: dict[str, dict] = {}
            with open(args.exon_cache) as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if row["contig"] not in contigs:
                        continue
                    entry = chains.setdefault(row["transcript"],
                                              {"contig": row["contig"], "exons": []})
                    entry["exons"].append((int(row["start"]), int(row["end"])))
            for entry in chains.values():
                entry["exons"].sort()
            print(f"exon cache reused: transcripts={len(chains)}", flush=True)
            return chains, [{"file": "cache", "transcripts": len(chains),
                             "added": len(chains), "identical_to_earlier": 0,
                             "conflicting_chain_kept_first": 0}]
        print(f"exon cache stale vs {len(want)} gtf input(s); rebuilding", flush=True)

    chains, stats = merge_gtfs(args.gtf, contigs)
    if args.exon_cache:
        args.exon_cache.parent.mkdir(parents=True, exist_ok=True)
        with open(args.exon_cache, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["transcript", "contig", "start", "end"])
            for tx in sorted(chains):
                for s, e in chains[tx]["exons"]:
                    w.writerow([tx, chains[tx]["contig"], s, e])
        args.exon_cache.with_suffix(".inputs.json").write_text(
            json.dumps([{"path": str(p), "size": p.stat().st_size} for p in args.gtf]))
        print(f"exon cache written: {args.exon_cache}", flush=True)
    return chains, stats


def tx_introns(exons):
    for (_a_s, a_end), (b_start, _b_e) in zip(exons, exons[1:]):
        if a_end < b_start:
            yield (a_end, b_start)


def merge_short_gaps(blocks, min_junction: int):
    """Collapse reference gaps shorter than a splice junction into one block.

    Long-read CIGARs carry 1-30 bp D/I operations and get_blocks() splits the
    read at every one of them (measured example at chr1:1313843:
    834M4I211M1D657M1D331M1I129M1D1095M1279N381M -> 7 blocks, 6 "gaps", of
    which only the 1279 bp one is a junction).  Treated as introns they would
    each require a 1 bp to 30 bp transcript intron; the merged annotation has
    690 introns <30 bp out of 3,156,600 (0.02%) and those are annotation
    artefacts.  Only gaps that can be splice junctions separate exonic
    segments.
    """
    if not blocks:
        return blocks
    merged = [list(blocks[0])]
    for s, e in blocks[1:]:
        if s - merged[-1][1] < min_junction:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return tuple((s, e) for s, e in merged)


def compatible(blocks, anchor0: int, exons, min_junction: int) -> bool:
    """Can this read's splice chain be produced by this transcript?"""
    blocks = merge_short_gaps(blocks, min_junction)
    if not any(s <= anchor0 < e for s, e in blocks):
        return False
    if not any(s <= anchor0 < e for s, e in exons):
        return False
    introns = list(tx_introns(exons))
    for (_b_s, b_end), (n_start, _n_e) in zip(blocks, blocks[1:]):
        # every read intron must sit inside one transcript intron
        if not any(i_start <= b_end and n_start <= i_end for i_start, i_end in introns):
            return False
    for b_start, b_end in blocks:
        # no read bases may fall inside a transcript intron
        for i_start, i_end in introns:
            if b_start < i_end and i_start < b_end:
                return False
    return True


def main() -> None:
    args = parse_args()
    import pysam

    if not args.rna_bam.is_file():
        raise SystemExit(f"RNA BAM not found: {args.rna_bam}")

    sites = list(COUNTER.iter_somatic_sites(args.somatic_vcf))
    vcf_contigs = {chrom for chrom, _, _, _ in sites}
    wanted = load_candidate_ids(args.transcripts)

    bam = pysam.AlignmentFile(str(args.rna_bam), "rb")
    COUNTER.preflight_checks(bam, vcf_contigs)
    build_status, build_detail = COUNTER.check_genome_build(
        bam, args.expected_build, args.allow_build_mismatch)
    print(f"build_check={build_status} {build_detail}", flush=True)
    references = set(bam.references)
    contig_map = {c: COUNTER.normalize_chrom(c, references) for c in vcf_contigs}
    chains, gtf_stats = load_or_build_exons(args, {c for c in contig_map.values() if c})

    rows: list[dict[str, str]] = []
    read_rows: list[dict[str, str]] = []
    unannotated_sites = 0
    fields = ["chrom", "pos", "ref", "alt", "transcript", "variant_type",
              "count_status", "rna_alt_reads_tx", "rna_ref_reads_tx",
              "rna_other_reads_tx", "rna_depth_tx", "rna_vaf_tx",
              "alt_unique_tx", "alt_multi_tx", "alt_unassignable",
              "alt_incompatible_tx", "alt_reads_total", "junction_informative_alt",
              "n_tx_exonic_at_anchor", "n_tx_reported", "tx_error"]

    def blank_row(chrom, pos, ref, alt, tx, kind, status, error=""):
        row = {k: "" for k in fields}
        row.update({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "transcript": tx, "variant_type": kind,
                    "count_status": status, "tx_error": error})
        return row

    for chrom, pos, ref, alts in sites:
        norm = contig_map.get(chrom, chrom)
        anchor0 = pos - 1
        exonic = sorted(tx for tx, d in chains.items()
                        if d["contig"] == norm
                        and any(s <= anchor0 < e for s, e in d["exons"]))
        listed = [tx for tx in exonic if not wanted or tx in wanted]
        if not exonic:
            unannotated_sites += 1

        for alt in alts:
            kind = COUNTER.variant_type(ref, alt)
            if kind == "COMPLEX":
                rows.append(blank_row(chrom, pos, ref, alt, "NA", kind,
                                      "UNASSESSED_COMPLEX",
                                      "complex allele is not counted (review C3-04)"))
                continue

            observed: list[tuple[str, int | None, tuple]] = []
            error = ""
            try:
                for col in bam.pileup(norm, anchor0, pos, truncate=True,
                                      max_depth=50_000,
                                      min_base_quality=args.min_baseq,
                                      min_mapping_quality=args.min_mapq):
                    if col.reference_pos != anchor0:
                        continue
                    for pr in col.pileups:
                        if pr.is_refskip or pr.is_del or pr.query_position is None:
                            continue
                        obs = COUNTER.classify_observation(
                            query_sequence=pr.alignment.query_sequence,
                            query_position=pr.query_position,
                            indel=pr.indel, ref=ref, alts=alts)
                        observed.append((pr.alignment.query_name, obs,
                                         tuple(pr.alignment.get_blocks())))
            except (ValueError, OSError) as exc:
                error = f"{type(exc).__name__}: {exc}"

            alt_idx = alts.index(alt)
            alt_reads = [r for r in observed if r[1] == alt_idx]
            ref_reads = [r for r in observed if r[1] == -1]
            other_reads = [r for r in observed if r[1] is None]

            if error:
                rows.append(blank_row(chrom, pos, ref, alt, "NA", kind, "ERROR", error))
                continue

            compat: dict[str, list[str]] = defaultdict(list)
            for name, _obs, blocks in alt_reads:
                hits = [tx for tx in exonic
                        if compatible(blocks, anchor0, chains[tx]["exons"],
                                      args.min_junction_len)]
                for tx in hits:
                    compat[tx].append(name)
                read_rows.append({
                    "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "read_name": name, "allele": "ALT",
                    "n_blocks": len(blocks), "n_gaps": max(0, len(blocks) - 1),
                    "n_junctions": sum(1 for (_s1, e1), (s2, _e2)
                                       in zip(blocks, blocks[1:])
                                       if s2 - e1 >= args.min_junction_len),
                    "n_tx_compatible": len(hits),
                    "assignment": ("unique" if len(hits) == 1
                                   else "multi_isoform" if hits else "unassignable"),
                    "compatible_transcripts": ";".join(sorted(hits)[:20]),
                })
            for name, obs, blocks in ref_reads + other_reads:
                read_rows.append({
                    "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "read_name": name, "allele": "REF" if obs == -1 else "OTHER",
                    "n_blocks": len(blocks), "n_gaps": max(0, len(blocks) - 1),
                    "n_junctions": sum(1 for (_s1, e1), (s2, _e2)
                                       in zip(blocks, blocks[1:])
                                       if s2 - e1 >= args.min_junction_len),
                    "n_tx_compatible": "", "assignment": "not_applicable",
                    "compatible_transcripts": "",
                })

            for tx in (listed or ["NA"]):
                if tx == "NA":
                    # Two different situations reach here and must not share a
                    # label: the anchor can be intronic in every annotated
                    # transcript, or exonic in many of them while none of them
                    # is a candidate.  The second one is the ordinary case for
                    # a variant whose peptides were built on another gene's
                    # transcript, and reporting it as "no annotation" hides
                    # 456/1331 sites' real state.
                    no_annotation = not exonic
                    row = blank_row(
                        chrom, pos, ref, alt, "NA", kind,
                        "NO_TRANSCRIPT_ANNOTATION" if no_annotation
                        else "NO_CANDIDATE_TX_AT_ANCHOR",
                        ("no annotated transcript exon contains the anchor"
                         if no_annotation else
                         "anchor is exonic in annotated transcripts, but in "
                         "none of the candidate transcripts"))
                    row.update({"alt_reads_total": len(alt_reads),
                                "n_tx_exonic_at_anchor": len(exonic),
                                "n_tx_reported": 0})
                    rows.append(row)
                    continue
                exons = chains[tx]["exons"]
                tx_alt_names = compat.get(tx, [])
                tx_alt = len(tx_alt_names)
                tx_ref = sum(1 for n, o, b in ref_reads
                             if compatible(b, anchor0, exons, args.min_junction_len))
                tx_other = sum(1 for n, o, b in other_reads
                               if compatible(b, anchor0, exons, args.min_junction_len))
                depth = tx_alt + tx_ref + tx_other
                assigned_any = {n for names in compat.values() for n in names}
                rows.append({
                    **{k: "" for k in fields},
                    "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "transcript": tx, "variant_type": kind, "count_status": "ASSESSED",
                    "rna_alt_reads_tx": tx_alt,
                    "rna_ref_reads_tx": tx_ref,
                    "rna_other_reads_tx": tx_other,
                    "rna_depth_tx": depth,
                    "rna_vaf_tx": f"{tx_alt / depth:.4f}" if depth else "",
                    "alt_unique_tx": sum(1 for n in tx_alt_names
                                         if sum(n in v for v in compat.values()) == 1),
                    "alt_multi_tx": sum(1 for n in tx_alt_names
                                        if sum(n in v for v in compat.values()) > 1),
                    "alt_unassignable": sum(1 for n, o, b in alt_reads
                                            if n not in assigned_any),
                    "alt_incompatible_tx": max(0, len(alt_reads) - tx_alt),
                    "alt_reads_total": len(alt_reads),
                    "junction_informative_alt": sum(
                        1 for n, o, b in alt_reads
                        if n in set(tx_alt_names) and len(b) > 1),
                    "n_tx_exonic_at_anchor": len(exonic),
                    "n_tx_reported": len(listed),
                    "tx_error": ("TRANSCRIPT_NO_COVERAGE" if depth == 0 else ""),
                })

    bam.close()

    args.output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    if args.reads_tsv:
        args.reads_tsv.parent.mkdir(parents=True, exist_ok=True)
        with args.reads_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(read_rows[0]) if read_rows else
                               ["chrom", "pos", "ref", "alt", "read_name", "allele",
                                "n_blocks", "n_gaps", "n_tx_compatible", "assignment",
                                "compatible_transcripts"],
                               delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(read_rows)

    alt_rows = [r for r in read_rows if r["allele"] == "ALT"]
    reported_tx = {r["transcript"] for r in rows} - {"NA"}
    print(json.dumps({
        "sites": len(sites),
        "allele_transcript_rows": len(rows),
        "sites_without_any_exonic_transcript": unannotated_sites,
        "annotation": gtf_stats,
        "candidates_requested": len(wanted),
        "candidates_unresolved": sorted(wanted - set(chains)) if wanted else [],
        "transcripts_reported": len(reported_tx),
        "alt_reads": len(alt_rows),
        "alt_reads_unique": sum(1 for r in alt_rows if r["assignment"] == "unique"),
        "alt_reads_multi": sum(1 for r in alt_rows if r["assignment"] == "multi_isoform"),
        "alt_reads_unassignable": sum(1 for r in alt_rows
                                      if r["assignment"] == "unassignable"),
        "min_junction_len": args.min_junction_len,
        "build_check": build_status,
    }, indent=2))


if __name__ == "__main__":
    main()
