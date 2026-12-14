# Biological logic | Gene fusions | S2 Sequence reconstruction
# Locate each partner breakpoint in its selected GENCODE transcript model.
# Use transcriptional strand and exon order when interpreting the genomic coordinate.
# A coordinate inside the gene span is insufficient to identify an exonic or coding junction.

"""Load the selected GENCODE transcript models and annotate breakpoints."""

from __future__ import annotations

import gzip
import re
from pathlib import Path


def versionless_transcript(value: object) -> str:
    """Return the first ENST token without its version suffix."""
    return str(value).strip().split(",")[0].split(".")[0]


def parse_gtf_attributes(value: str) -> dict[str, str]:
    """Parse the first value for each quoted GTF attribute."""
    return {
        match.group(1): match.group(2) for match in re.finditer(r'([^;\s]+)\s+"([^"]*)"\s*;', value)
    }


def open_text(path: Path):
    """Open a plain or gzip-compressed GTF as text."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def load_transcript_models(
    gtf_path: Path,
    transcript_ids: set[str],
) -> dict[str, dict[str, object]]:
    """Stream the requested transcript/CDS records from pinned GENCODE."""
    requested_by_base: dict[str, str] = {}
    for value in transcript_ids:
        versioned = str(value).strip().split(",")[0]
        if not versioned:
            continue
        base = versionless_transcript(versioned)
        prior = requested_by_base.setdefault(base, versioned)
        if prior != versioned:
            raise ValueError(
                "Conflicting requested versions for one Fusion transcript: "
                f"{base};versions={sorted({prior, versioned})}"
            )

    models: dict[str, dict[str, object]] = {}
    with open_text(gtf_path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "CDS"}:
                continue
            attributes = parse_gtf_attributes(fields[8])
            versioned = attributes.get("transcript_id", "").strip()
            base = versionless_transcript(versioned)
            if base not in requested_by_base:
                continue
            current = {
                "transcript_id": base,
                "transcript_id_versioned": versioned,
                "gene_id": attributes.get("gene_id", "").split(".")[0],
                "gene_biotype": attributes.get("gene_type", attributes.get("gene_biotype", "")),
                "contig": fields[0],
                "strand": fields[6],
            }
            model = models.setdefault(base, {**current, "cds_intervals": []})
            drift = [field for field in current if str(model.get(field, "")) != str(current[field])]
            if drift:
                raise ValueError(
                    "Conflicting GENCODE transcript model records: "
                    f"transcript={base};line={line_number};fields={drift}"
                )
            if fields[2] == "CDS":
                model["cds_intervals"].append((int(fields[3]), int(fields[4])))
    return models


def parse_breakpoint(value: object) -> tuple[str, int] | None:
    """Parse one caller 1-based breakpoint coordinate."""
    text = str(value).strip()
    if ":" not in text:
        return None
    contig, position = text.rsplit(":", 1)
    try:
        coordinate = int(position)
    except ValueError:
        return None
    if not contig or coordinate <= 0:
        return None
    return contig, coordinate


def transcript_evidence(
    transcript_id: object,
    breakpoint: object,
    models: dict[str, dict[str, object]],
) -> dict[str, str]:
    """Annotate exact transcript identity, strand, contig and CDS overlap."""
    declared = str(transcript_id).strip()
    if declared == "intergenic":
        return {
            "gene_biotype": "intergenic",
            "breakpoint_region": "intergenic",
            "transcript_strand": "not_applicable",
            "transcript_contig": "not_applicable",
            "transcript_id_reference": "intergenic",
        }
    model = models.get(versionless_transcript(declared))
    parsed = parse_breakpoint(breakpoint)
    if model is None:
        return {
            "gene_biotype": "",
            "breakpoint_region": "unresolved",
            "transcript_strand": "unresolved",
            "transcript_contig": "unresolved",
            "transcript_id_reference": "unresolved",
        }
    region = "non_CDS"
    if parsed is None:
        region = "unresolved"
    else:
        contig, position = parsed
        if contig != model["contig"]:
            region = "contig_mismatch"
        elif any(start <= position <= end for start, end in model["cds_intervals"]):
            region = "CDS"
    return {
        "gene_biotype": str(model["gene_biotype"]),
        "breakpoint_region": region,
        "transcript_strand": str(model["strand"]),
        "transcript_contig": str(model["contig"]),
        "transcript_id_reference": str(model["transcript_id_versioned"]),
    }


def classify_orf_stratum(row: dict[str, object]) -> str:
    """Retain the reviewed primary/review/hold/exclude route."""
    status = str(row.get("reconstruction_status", "pass"))
    if status in {"exclude", "hold"}:
        return status
    primary = all(
        [
            row.get("gene_biotype1") == "protein_coding",
            row.get("gene_biotype2") == "protein_coding",
            row.get("reading_frame") == "in-frame",
            bool(str(row.get("transcript_id1", "")).strip()),
            bool(str(row.get("transcript_id2", "")).strip()),
            row.get("breakpoint1_region") == "CDS",
            row.get("breakpoint2_region") == "CDS",
            int(row.get("nt_marker_count", 0)) == 1,
            bool(row.get("coding_nt_recovered")),
            bool(row.get("translation_check_pass")),
            bool(row.get("junction_check_pass")),
        ]
    )
    if primary:
        return "primary"
    if bool(row.get("translation_check_pass")) and bool(row.get("junction_check_pass")):
        return "review"
    return "hold"
