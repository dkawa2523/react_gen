"""Verified local originals shared by acquired and calculated scientific records."""

from __future__ import annotations

from collections.abc import Iterator
from copy import deepcopy
from dataclasses import dataclass
from hashlib import file_digest, sha256
from pathlib import Path
from typing import BinaryIO

from reactgen import yamlio


@dataclass(frozen=True)
class ScientificAsset:
    path: str
    sha256: str
    original_path: str | None = None

    def payload(self) -> dict[str, str]:
        result = {"path": self.path, "sha256": self.sha256}
        if self.original_path is not None:
            result["original_path"] = self.original_path
        return result


def calculation_assets(record: dict) -> tuple[ScientificAsset, ...]:
    if "calculation_assets" not in record:
        return ()
    entries = record["calculation_assets"]
    if not isinstance(entries, list) or not entries:
        raise ValueError("calculation_assets must be a nonempty list")
    assets = []
    for entry in entries:
        if not isinstance(entry, dict) or not {"path", "sha256"} <= entry.keys() <= {
            "path",
            "sha256",
            "original_path",
        }:
            raise ValueError("calculation asset must declare path and sha256")
        path, digest = entry["path"], entry["sha256"]
        if not isinstance(path, str) or not path.strip():
            raise ValueError("calculation asset path must be nonempty text")
        if (
            not isinstance(digest, str)
            or len(digest) != 64
            or any(char not in "0123456789abcdef" for char in digest)
        ):
            raise ValueError("calculation asset sha256 must be a lowercase SHA-256 digest")
        original = entry.get("original_path")
        if original is not None and (not isinstance(original, str) or not original.strip()):
            raise ValueError("calculation asset original_path must be nonempty text")
        assets.append(ScientificAsset(path, digest, original))
    return tuple(dict.fromkeys(assets))


def document_references(document: object) -> tuple[dict, ...]:
    """Explicit original-document roles, independent of placement and interpretation."""
    if not isinstance(document, dict):
        return ()
    references = [document.get(key) for key in ("report", "input", "endpoint_report")]
    branches = document.get("irc_originals")
    if isinstance(branches, dict):
        references.extend(branches.values())
    return tuple(
        reference
        for reference in references
        if isinstance(reference, dict) and isinstance(reference.get("sha256"), str)
    )


def verified_asset(
    asset: ScientificAsset,
    base: Path,
    checked: dict[Path, str],
    *,
    kind: str = "calculation",
    read_content: bool = True,
    observations: dict[Path, str] | None = None,
) -> tuple[Path, bytes | None]:
    """Verify a local original, optionally retaining bytes for semantic parsing.

    ``None`` means no bytes were requested or this boundary already checked the
    file; it never means a missing original. Missing or changed files raise.
    """
    root = base.resolve()
    written = Path(asset.path)
    path = (root / written).resolve()
    if written.anchor or ".." in written.parts or not path.is_relative_to(root):
        raise ValueError(f"{kind} asset is outside its evidence directory: {asset.path}")
    content = None
    if path not in checked:
        try:
            if read_content:
                content = path.read_bytes()
                digest = sha256(content).hexdigest()
            else:
                digest = sha256_file(path)
        except OSError as error:
            raise ValueError(f"{kind} asset cannot be read: {asset.path}") from error
        if observations is not None:
            observations[path] = digest
        if digest != asset.sha256:
            raise ValueError(f"{kind} asset checksum mismatch: {asset.path}")
        checked[path] = digest
    if checked[path] != asset.sha256:
        raise ValueError(f"{kind} asset checksum mismatch: {asset.path}")
    return path, content


def sha256_file(path: Path) -> str:
    """Hash an original without retaining its full contents."""
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


@dataclass(frozen=True)
class ScientificAssetFile:
    """A bounded-memory copy input, verified again while writing its exact bytes."""

    path: Path
    sha256: str

    def write_to(self, destination: BinaryIO) -> None:
        digest = sha256()
        with self.path.open("rb") as source:
            while block := source.read(1024 * 1024):
                destination.write(block)
                digest.update(block)
        if digest.hexdigest() != self.sha256:
            raise ValueError(f"scientific asset checksum mismatch while copying: {self.path}")


def write_asset_content(destination: BinaryIO, content: bytes | ScientificAssetFile) -> None:
    """Write generated document bytes or stream a checksum-bound original."""
    if isinstance(content, ScientificAssetFile):
        content.write_to(destination)
    else:
        destination.write(content)


class ScientificAssetCopy:
    """Prepare portable references without retaining raw originals in memory."""

    def __init__(self, source: Path, destination: Path) -> None:
        self.source = source
        self.destination = destination
        self.checked: dict[Path, str] = {}
        self.content: dict[str, bytes | ScientificAssetFile] = {}

    def portable(self, record: dict) -> dict:
        assets = calculation_assets(record)
        if not assets and not tuple(_acquisitions(record)):
            return record
        record = deepcopy(record)
        references = []
        for asset in assets:
            path, _ = verified_asset(asset, self.source, self.checked, read_content=False)
            relative = Path("assets/calculations") / f"{asset.sha256}{path.suffix.lower()}"
            self.content.setdefault(asset.sha256, ScientificAssetFile(path, asset.sha256))
            references.append(
                ScientificAsset(
                    relative.as_posix(), asset.sha256, asset.original_path or asset.path
                )
            )
        if assets:
            record["calculation_assets"] = [entry.payload() for entry in dict.fromkeys(references)]
        for acquisition in {id(item): item for item in _acquisitions(record)}.values():
            self._acquisition(acquisition)
        return record

    def _acquisition(self, acquisition: dict) -> None:
        asset = _raw_asset(acquisition)
        path, _ = verified_asset(
            asset, self.source, self.checked, kind="acquisition", read_content=False
        )
        relative = Path("assets/acquisitions") / asset.sha256 / path.name
        self.content.setdefault(asset.sha256, ScientificAssetFile(path, asset.sha256))
        acquisition["original_raw_path"] = acquisition.get("original_raw_path", asset.path)
        acquisition["raw_path"] = relative.as_posix()
        manifest = acquisition.get("source_manifest")
        if manifest is not None and not isinstance(manifest, dict):
            raise ValueError("acquisition source_manifest must be a mapping")
        if "manifest_asset" in acquisition:
            previous = _checked_reference(acquisition["manifest_asset"], "manifest")
            _, original = verified_asset(
                ScientificAsset(previous["path"], previous["sha256"]),
                self.source,
                {},
                kind="acquisition manifest",
            )
            if original is None:
                raise ValueError("acquisition manifest could not be read")
            if manifest is not None and yamlio.load(original) != manifest:
                raise ValueError("acquisition manifest differs from source_manifest")
            content, digest = original, previous["sha256"]
        elif manifest is not None:
            content = yamlio.dump(manifest, sort_keys=True, allow_unicode=True).encode("utf-8")
            digest = sha256(content).hexdigest()
        else:
            return
        reference = ScientificAsset(f"assets/acquisitions/{digest}/manifest.yaml", digest)
        self.content.setdefault(digest, content)
        acquisition["manifest_asset"] = reference.payload()

    def files_for(self, records: list[dict]) -> dict[Path, bytes | ScientificAssetFile]:
        files = {}
        root = self.destination.resolve()
        for asset in {asset for record in records for asset in scientific_assets(record)}:
            target = root / asset.path
            if not target.resolve().is_relative_to(root):
                raise ValueError(f"scientific asset destination is outside evidence: {asset.path}")
            if target.exists():
                if not target.is_file() or sha256_file(target) != asset.sha256:
                    raise ValueError(
                        f"scientific asset destination has different content: {target}"
                    )
            else:
                files[target] = self.content[asset.sha256]
        return files


def _acquisitions(value: object) -> Iterator[dict]:
    """Visit explicitly declared local originals and the recorded HTTP attempts.

    Captured-input and storage-reference fields declare a local original, whose
    path and checksum are required even when an earlier copy's path is removed.
    An upstream filename, checksum or URL alone is source metadata. Its source
    manifest also remains a declaration rather than a local reference.
    """
    if isinstance(value, dict):
        for key, item in value.items():
            if key == "acquisition" and isinstance(item, dict):
                if item.keys() & {"raw_path", "input_name", "original_raw_path", "manifest_asset"}:
                    yield item
                yield from _acquisitions(item.get("http_attempts", []))
            elif key not in {"source_manifest", "acquisition"}:
                yield from _acquisitions(item)
    elif isinstance(value, list):
        for item in value:
            yield from _acquisitions(item)


def _checked_reference(value: object, kind: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"acquisition {kind} asset must declare path and sha256")
    path, digest = value.get("path"), value.get("sha256")
    if not isinstance(path, str) or not path.strip():
        raise ValueError(f"acquisition {kind} asset path must be nonempty text")
    if (
        not isinstance(digest, str)
        or len(digest) != 64
        or any(char not in "0123456789abcdef" for char in digest)
    ):
        raise ValueError(f"acquisition {kind} asset requires a lowercase SHA-256 digest")
    return value


def _raw_asset(acquisition: dict) -> ScientificAsset:
    reference = _checked_reference(
        {"path": acquisition.get("raw_path"), "sha256": acquisition.get("sha256")}, "raw"
    )
    return ScientificAsset(reference["path"], reference["sha256"])


def scientific_assets(record: dict) -> tuple[ScientificAsset, ...]:
    """Return declared local dependencies for copying, without following remote paths."""
    assets = list(calculation_assets(record))
    for acquisition in _acquisitions(record):
        assets.append(_raw_asset(acquisition))
        if "manifest_asset" in acquisition:
            reference = _checked_reference(acquisition["manifest_asset"], "manifest")
            assets.append(ScientificAsset(reference["path"], reference["sha256"]))
    return tuple(dict.fromkeys(assets))


def rebase_scientific_record(
    record: dict, source: Path, destination: Path, checked: dict[Path, str]
) -> dict:
    """Reference the same verified originals from an ancestor evidence directory."""
    root = destination.resolve()

    def relocate(asset: ScientificAsset, kind: str) -> str:
        path, _ = verified_asset(asset, source, checked, kind=kind, read_content=False)
        if not path.is_relative_to(root):
            raise ValueError(f"{kind} asset is outside the run: {asset.path}")
        return path.relative_to(root).as_posix()

    projected = deepcopy(record)
    if assets := calculation_assets(projected):
        projected["calculation_assets"] = [
            ScientificAsset(
                relocate(asset, "calculation"), asset.sha256, asset.original_path or asset.path
            ).payload()
            for asset in assets
        ]
    for acquisition in _acquisitions(projected):
        asset = _raw_asset(acquisition)
        acquisition.setdefault("original_raw_path", asset.path)
        acquisition["raw_path"] = relocate(asset, "acquisition")
        if "manifest_asset" in acquisition:
            reference = _checked_reference(acquisition["manifest_asset"], "manifest")
            asset = ScientificAsset(reference["path"], reference["sha256"])
            reference["path"] = relocate(asset, "acquisition manifest")
    return projected
