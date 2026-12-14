# Biological logic | Gene fusions | S0 Event frequency
# Describe the input and output files used for the fusion analysis and verify the recorded
# artifacts when a stage is reused.
# File row counts refer to their own table grain.
# They cannot substitute for deduplicated patients or distinct breakpoint events.

"""File integrity manifests for formal stage inputs and outputs."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path


def sha256_file(path: Path, chunk_bytes: int = 1024 * 1024) -> str:
    """Hash one regular file without loading it into memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_bytes), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_file_sha256(
    path: Path,
    expected_sha256: str,
    artifact_label: str,
) -> str:
    """Fail closed unless a runtime file has the contract-approved content hash."""
    expected = str(expected_sha256).strip().lower()
    if len(expected) != 64 or any(char not in "0123456789abcdef" for char in expected):
        raise ValueError(f"Invalid expected SHA256 for {artifact_label}: {expected_sha256!r}")
    actual = sha256_file(Path(path))
    if actual != expected:
        raise ValueError(
            f"{artifact_label} SHA256 mismatch: expected={expected}; actual={actual}; "
            f"path={Path(path)}"
        )
    return actual


def count_tsv_rows(path: Path) -> int:
    """Count TSV data rows without materializing the table."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        first = handle.readline()
        if not first:
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _ in handle)


def directory_metrics(path: Path) -> tuple[int, int, str]:
    """Return file count, byte count and a deterministic recursive content digest."""
    root = Path(path).resolve()
    if not root.is_dir():
        raise NotADirectoryError(root)
    files = sorted(
        (item for item in root.rglob("*") if item.is_file()),
        key=lambda item: item.relative_to(root).as_posix(),
    )
    if not files:
        raise ValueError(f"Declared artifact directory is empty: {root}")
    digest = hashlib.sha256()
    total_bytes = 0
    for item in files:
        relative = item.relative_to(root).as_posix()
        size = item.stat().st_size
        total_bytes += size
        digest.update(relative.encode("utf-8"))
        digest.update(b"\0")
        digest.update(str(size).encode("ascii"))
        digest.update(b"\0")
        digest.update(sha256_file(item).encode("ascii"))
        digest.update(b"\n")
    return len(files), total_bytes, digest.hexdigest()


def manifest_rows(
    project_root: Path,
    artifacts: dict[str, Path],
    run_id: str,
    source_id: str,
    stage_id: str,
) -> list[dict[str, object]]:
    """Build a sorted manifest for a declared artifact universe."""
    root = Path(project_root).resolve()
    rows: list[dict[str, object]] = []
    for artifact_id, path in sorted(artifacts.items()):
        resolved = Path(path).resolve()
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {resolved}")
        relative = (
            resolved.relative_to(root).as_posix() if root in resolved.parents else str(resolved)
        )
        if resolved.is_dir():
            file_count, size_bytes, digest = directory_metrics(resolved)
            row_count: object = f"directory_files={file_count}"
        else:
            size_bytes = resolved.stat().st_size
            digest = sha256_file(resolved)
            row_count = count_tsv_rows(resolved) if resolved.suffix == ".tsv" else ""
        rows.append(
            {
                "run_id": run_id,
                "source_id": source_id,
                "stage_id": stage_id,
                "artifact_id": artifact_id,
                "artifact_path": relative,
                "file_size_bytes": size_bytes,
                "row_count": row_count,
                "sha256": digest,
            }
        )
    return rows


def verify_manifest_artifacts(
    project_root: Path, manifest_path: Path, *, allow_external: bool = False
) -> int:
    """Verify every artifact described by a formal stage output manifest.

    The completion seal binds the manifest file itself. This second check binds
    the manifest rows to the current files, so a modified output cannot be
    admitted merely because an older manifest and ``.done`` still agree.
    """
    root = Path(project_root).resolve()
    manifest = Path(manifest_path)
    required = {
        "run_id",
        "source_id",
        "stage_id",
        "artifact_id",
        "artifact_path",
        "file_size_bytes",
        "row_count",
        "sha256",
    }
    with manifest.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(required - set(reader.fieldnames or ()))
        if missing:
            raise ValueError(f"Stage output manifest missing columns {missing}: {manifest}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"Stage output manifest has no artifact rows: {manifest}")

    seen_keys: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(rows, start=2):
        manifest_key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in manifest_key):
            raise ValueError(f"Blank stage output manifest key at {manifest}:{row_number}")
        if manifest_key in seen_keys:
            raise ValueError(
                f"Duplicate stage output manifest key at {manifest}:{row_number}: {manifest_key}"
            )
        seen_keys.add(manifest_key)

        declared = Path(str(row["artifact_path"]).strip())
        if not str(declared):
            raise ValueError(f"Blank artifact_path at {manifest}:{row_number}")
        resolved = declared.resolve() if declared.is_absolute() else (root / declared).resolve()
        if not allow_external and resolved != root and root not in resolved.parents:
            raise ValueError(
                f"Stage output artifact escapes project root at {manifest}:{row_number}: {declared}"
            )
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(
                f"Stage output artifact is missing at {manifest}:{row_number}: {resolved}"
            )

        if resolved.is_dir():
            file_count, observed_size, observed_sha256 = directory_metrics(resolved)
            observed_row_count = f"directory_files={file_count}"
        else:
            observed_size = resolved.stat().st_size
            observed_sha256 = sha256_file(resolved)
            observed_row_count = str(count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        declared_values = {
            "file_size_bytes": str(row["file_size_bytes"]).strip(),
            "row_count": str(row["row_count"]).strip(),
            "sha256": str(row["sha256"]).strip(),
        }
        observed_values = {
            "file_size_bytes": str(observed_size),
            "row_count": observed_row_count,
            "sha256": observed_sha256,
        }
        drift = [
            field
            for field in ("file_size_bytes", "row_count", "sha256")
            if declared_values[field] != observed_values[field]
        ]
        if drift:
            raise ValueError(
                f"Stage output artifact differs from manifest at "
                f"{manifest}:{row_number}: {resolved}; fields={','.join(drift)}"
            )
    return len(rows)
