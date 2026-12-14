# Biological logic | Gene fusions | S2 Sequence reconstruction
# Require exactly one nucleotide junction marker in the Arriba transcript.
# Use the caller peptide to locate a compatible reading frame and validate the
# translation across that junction.
# Distinguish a junction between codons from a junction inside a codon and retain
# ambiguity reasons.

"""Reconstruct caller-supported Fusion coding contexts around one junction."""

from __future__ import annotations

from Bio.Seq import Seq

ALLOWED_NT = frozenset("ACGTN")
ARRIBA_INTRON_MARKER = "___"
ARRIBA_MISSING_SEQUENCE_MARKER = "..."
ARRIBA_AMBIGUOUS_BASE_MARKER = "?"
VALID_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def clean_nt(value: str) -> str:
    return "".join(character for character in value.upper() if character in ALLOWED_NT)


def normalize_arriba_fusion_transcript(value: str) -> str:
    """Normalize documented Arriba markers without crossing missing sequence."""
    transcript = "".join(str(value).split())
    transcript = transcript.split(ARRIBA_MISSING_SEQUENCE_MARKER, 1)[0]
    transcript = transcript.replace(ARRIBA_INTRON_MARKER, "")
    transcript = transcript.replace(ARRIBA_AMBIGUOUS_BASE_MARKER, "N")
    return transcript.upper()


def clean_caller_peptide(value: str) -> str:
    """Normalize documented Arriba peptide syntax without deleting unknowns."""
    peptide = "".join(str(value).split()).upper()
    if peptide in {"", "."}:
        return ""
    peptide = peptide.replace("|", "")
    return peptide.split("*", 1)[0]


def translate_nt(sequence: str, frame: int = 0) -> str:
    coding = sequence[frame : len(sequence) - ((len(sequence) - frame) % 3)]
    return str(Seq(coding).translate()) if coding else ""


def orient_reference_nt(reference_nt: str, strand: str) -> str:
    """Orient a reference interval into transcript 5-prime to 3-prime order."""
    sequence = reference_nt.upper()
    if strand == "+":
        return sequence
    if strand == "-":
        return str(Seq(sequence).reverse_complement()).upper()
    raise ValueError(f"unsupported strand: {strand}")


def find_all_offsets(sequence: str, query: str) -> list[int]:
    """Return every overlapping query offset in deterministic order."""
    offsets: list[int] = []
    start = 0
    while query:
        offset = sequence.find(query, start)
        if offset < 0:
            break
        offsets.append(offset)
        start = offset + 1
    return offsets


def translation_frame_candidates(transcript_nt: str, caller_protein: str) -> list[tuple[int, int]]:
    """Enumerate every frame/offset match instead of taking the first."""
    if not transcript_nt or not caller_protein:
        return []
    exact = [
        (frame, offset)
        for frame in range(3)
        for offset in find_all_offsets(translate_nt(transcript_nt, frame), caller_protein)
    ]
    if exact:
        return exact
    seed = caller_protein[: min(20, len(caller_protein))]
    return [
        (frame, offset)
        for frame in range(3)
        for offset in find_all_offsets(translate_nt(transcript_nt, frame), seed)
    ]


def recover_translation_frame(transcript_nt: str, caller_protein: str) -> tuple[int, int] | None:
    """Return a frame/offset only when the caller peptide match is unique."""
    candidates = translation_frame_candidates(transcript_nt, caller_protein)
    return candidates[0] if len(candidates) == 1 else None


def recover_junction_translation_frame(
    transcript_nt: str, caller_protein: str, junction_nt0: int
) -> tuple[str, tuple[int, int] | None]:
    """Select the unique translated caller interval containing the junction."""
    candidates = translation_frame_candidates(transcript_nt, caller_protein)
    if not candidates:
        return "translation_frame_not_recovered", None
    containing = []
    for frame, aa_offset in candidates:
        coding_start = frame + aa_offset * 3
        coding_end = coding_start + len(caller_protein) * 3
        if coding_start < junction_nt0 < coding_end:
            containing.append((frame, aa_offset))
    if not containing:
        return "junction_outside_caller_coding_context", None
    if len(containing) > 1:
        return "ambiguous_junction_translation_context", None
    return "pass", containing[0]


def reconstruction_result(status: str, reason: str, **values: object) -> dict[str, object]:
    result: dict[str, object] = {
        "reconstruction_status": status,
        "exclusion_reason": reason,
        "fusion_transcript_clean": "",
        "caller_protein_clean": "",
        "coding_nt": "",
        "protein": "",
        "translation_frame": "",
        "caller_aa_offset": "",
        "nt_marker_count": 0,
        "junction_nt0": "",
        "junction_overlap_class": "",
        "junction_boundary_aa0": "",
        "junction_codon_aa0": "",
        "coding_nt_recovered": False,
        "translation_check_pass": False,
        "junction_check_pass": False,
    }
    result.update(values)
    return result


def reconstruct_caller_context(fusion_transcript: str, caller_peptide: str) -> dict[str, object]:
    """Recover a translated caller context and exact junction coordinate."""
    normalized = normalize_arriba_fusion_transcript(fusion_transcript)
    marker_count = normalized.count("|")
    if marker_count != 1:
        return reconstruction_result("hold", "ambiguous_nt_marker", nt_marker_count=marker_count)
    invalid = set(normalized) - ALLOWED_NT - {"|"}
    if invalid:
        return reconstruction_result(
            "exclude", "invalid_fusion_transcript", nt_marker_count=marker_count
        )
    left_raw, right_raw = normalized.split("|")
    left_nt, right_nt = clean_nt(left_raw), clean_nt(right_raw)
    transcript_nt = left_nt + right_nt
    if not transcript_nt or any(base not in ALLOWED_NT for base in transcript_nt):
        return reconstruction_result(
            "exclude", "invalid_fusion_transcript", nt_marker_count=marker_count
        )
    caller_protein = clean_caller_peptide(caller_peptide)
    if not caller_protein:
        return reconstruction_result(
            "exclude",
            "missing_caller_peptide",
            fusion_transcript_clean=transcript_nt,
            nt_marker_count=marker_count,
            junction_nt0=len(left_nt),
        )
    if not set(caller_protein) <= VALID_AA:
        return reconstruction_result(
            "exclude",
            "invalid_caller_peptide",
            fusion_transcript_clean=transcript_nt,
            caller_protein_clean=caller_protein,
            nt_marker_count=marker_count,
            junction_nt0=len(left_nt),
        )
    recovery_status, recovered = recover_junction_translation_frame(
        transcript_nt, caller_protein, len(left_nt)
    )
    if recovered is None:
        return reconstruction_result(
            ("exclude" if recovery_status == "translation_frame_not_recovered" else "hold"),
            recovery_status,
            fusion_transcript_clean=transcript_nt,
            caller_protein_clean=caller_protein,
            nt_marker_count=marker_count,
            junction_nt0=len(left_nt),
        )
    frame, aa_offset = recovered
    coding_start = frame + aa_offset * 3
    coding_end = coding_start + len(caller_protein) * 3
    coding_nt = transcript_nt[coding_start:coding_end]
    translation_pass = (
        len(coding_nt) == len(caller_protein) * 3 and translate_nt(coding_nt) == caller_protein
    )
    relative_junction_nt0 = len(left_nt) - coding_start
    if relative_junction_nt0 < 0 or relative_junction_nt0 > len(coding_nt):
        return reconstruction_result(
            "hold",
            "junction_outside_caller_coding_context",
            fusion_transcript_clean=transcript_nt,
            caller_protein_clean=caller_protein,
            coding_nt=coding_nt,
            protein=caller_protein,
            translation_frame=frame,
            caller_aa_offset=aa_offset,
            nt_marker_count=marker_count,
            junction_nt0=len(left_nt),
            coding_nt_recovered=bool(coding_nt),
            translation_check_pass=translation_pass,
        )
    remainder = relative_junction_nt0 % 3
    boundary_aa0: int | str = relative_junction_nt0 // 3 if remainder == 0 else ""
    codon_aa0: int | str = "" if remainder == 0 else relative_junction_nt0 // 3
    return reconstruction_result(
        "pass" if translation_pass else "exclude",
        "" if translation_pass else "translation_mismatch",
        fusion_transcript_clean=transcript_nt,
        caller_protein_clean=caller_protein,
        coding_nt=coding_nt,
        protein=caller_protein,
        translation_frame=frame,
        caller_aa_offset=aa_offset,
        nt_marker_count=marker_count,
        junction_nt0=relative_junction_nt0,
        junction_overlap_class=("between_codon" if remainder == 0 else "within_codon"),
        junction_boundary_aa0=boundary_aa0,
        junction_codon_aa0=codon_aa0,
        coding_nt_recovered=bool(coding_nt),
        translation_check_pass=translation_pass,
        junction_check_pass=True,
    )


def validate_reconstruction(reconstruction: dict[str, object]) -> None:
    """Independently validate frame, translation and the junction coordinate."""
    if reconstruction.get("reconstruction_status") != "pass":
        raise ValueError(str(reconstruction.get("exclusion_reason") or "reconstruction_not_pass"))
    if int(reconstruction.get("nt_marker_count", 0)) != 1:
        raise ValueError("fusion context must contain exactly one junction marker")
    frame = int(reconstruction.get("translation_frame", -1))
    if frame not in {0, 1, 2}:
        raise ValueError(f"invalid recovered translation frame: {frame}")
    protein = str(reconstruction.get("protein", ""))
    coding_nt = str(reconstruction.get("coding_nt", ""))
    if not protein or not coding_nt or len(coding_nt) != len(protein) * 3:
        raise ValueError("fusion context AA/NT lengths are not reversible")
    if translate_nt(coding_nt) != protein:
        raise ValueError("fusion context coding NT does not translate to caller protein")
    junction_nt0 = int(reconstruction.get("junction_nt0", -1))
    if not 0 < junction_nt0 < len(coding_nt):
        raise ValueError("fusion context junction NT offset does not span coding context")
    boundary = reconstruction.get("junction_boundary_aa0", "")
    codon = reconstruction.get("junction_codon_aa0", "")
    if (boundary == "") == (codon == ""):
        raise ValueError("fusion context must have exactly one junction AA representation")
    remainder = junction_nt0 % 3
    if remainder == 0:
        if int(boundary) != junction_nt0 // 3 or codon != "":
            raise ValueError("between-codon junction AA/NT coordinates disagree")
    elif int(codon) != junction_nt0 // 3 or boundary != "":
        raise ValueError("within-codon junction AA/NT coordinates disagree")
    if not reconstruction.get("translation_check_pass") or not reconstruction.get(
        "junction_check_pass"
    ):
        raise ValueError("fusion context translation or junction QC is false")
