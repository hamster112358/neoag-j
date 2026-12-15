from __future__ import annotations

from pathlib import Path

from ..utils import safe_id, split_ws_or_tab, value_or_blank
from ..evidence_provenance import ProvenanceRecord, provenance_from_file, without_provenance, write_evidence_tsv
from ..schemas import NETMHCSTABPAN_EVIDENCE_FIELDS


def parse_netmhcstabpan(path: str | Path, sample_id: str = "") -> list[dict[str, str]]:
    """Parse NetMHCstabpan output (IEDB API TSV or consolidated benchmark TSV)."""
    p = Path(path)
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    for line in p.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = split_ws_or_tab(line)
        low = [x.lower() for x in parts]
        if "peptide" in low and any(x in low for x in ["hla", "allele", "hla_allele"]):
            header = parts
            continue
        if header:
            rec = {header[i]: parts[i] for i in range(min(len(header), len(parts)))}
        elif len(parts) >= 8 and parts[5].isalpha():
            rec = {
                "allele": parts[0],
                "peptide": parts[5],
                "score": parts[6],
                "percentile_rank": parts[7],
            }
        elif len(parts) >= 4:
            rec = {
                "Peptide": parts[0],
                "HLA": parts[1],
                "score": parts[2],
                "percentile_rank": parts[3],
            }
        else:
            continue
        peptide = rec.get("Peptide") or rec.get("peptide") or ""
        allele = (
            rec.get("HLA")
            or rec.get("allele")
            or rec.get("Allele")
            or rec.get("hla_allele")
            or ""
        )
        if not peptide or not allele:
            continue
        # Review C1-12a (closed 2026-12-15): the old ``a or b`` chains treated a
        # literal "0" as absent and substituted 0.0/99.0, conflating a real zero
        # with a missing prediction.  value_or_blank keeps "0" and leaves a
        # genuinely absent field blank instead of writing a sentinel.
        rank = value_or_blank(
            rec.get("percentile_rank"),
            rec.get("Percentile_rank"),
            rec.get("%Rank"),
            rec.get("rank"),
            rec.get("netmhcstabpan_rank"),
        )
        score = value_or_blank(
            rec.get("score"),
            rec.get("Score"),
            rec.get("netmhcstabpan_score"),
        )
        rows.append({
            "sample_id": sample_id or rec.get("sample_id", ""),
            "peptide": peptide,
            "hla_allele": allele,
            "peptide_hla_key": safe_id(f"{peptide}_{allele}"),
            "netmhcstabpan_score": score,
            "netmhcstabpan_rank": rank if rank else "99",
            "source_file": str(p),
        })
    return rows


def write_netmhcstabpan_evidence(path, rows, provenance: ProvenanceRecord | None = None):
    src = rows[0].get("source_file") if rows else path
    prov = provenance or provenance_from_file("netmhcstabpan", src, mode="passthrough")
    write_evidence_tsv(path, rows, without_provenance(NETMHCSTABPAN_EVIDENCE_FIELDS), prov)
