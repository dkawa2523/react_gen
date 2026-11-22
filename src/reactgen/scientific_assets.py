"""Verified local originals shared by acquired and calculated scientific records."""

from __future__ import annotations

from collections.abc import Iterator
from copy import deepcopy
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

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


def verified_asset(
    asset: ScientificAsset, base: Path, checked: dict[Path, str], *, kind: str = "calculation"
) -> tuple[Path, bytes | None]:
    """Bind a local reference and read its content at most once per input boundary."""
    root = base.resolve()
    written = Path(asset.path)
    path = (root / written).resolve()
    if written.anchor or ".." in written.parts or not path.is_relative_to(root):
        raise ValueError(f"{kind} asset is outside its evidence directory: {asset.path}")
    content = None
    if path not in checked:
        try:
            content = path.read_bytes()
        except OSError as error:
            raise ValueError(f"{kind} asset cannot be read: {asset.path}") from error
        digest = sha256(content).hexdigest()
        if digest != asset.sha256:
            raise ValueError(f"{kind} asset checksum mismatch: {asset.path}")
        checked[path] = digest
    if checked[path] != asset.sha256:
        raise ValueError(f"{kind} asset checksum mismatch: {asset.path}")
    return path, content


class ScientificAssetCopy:
    """Stage verified bytes once so a caller can commit them with its records."""

    def __init__(self, source: Path, destination: Path) -> None:
        self.source = source
        self.destination = destination
        self.checked: dict[Path, str] = {}
        self.content: dict[str, bytes] = {}

    def portable(self, record: dict) -> dict:
        assets = calculation_assets(record)
        if not assets and not tuple(_acquisitions(record)):
            return record
        record = deepcopy(record)
        references = []
        for asset in assets:
            path, content = verified_asset(asset, self.source, self.checked)
            relative = Path("assets/calculations") / f"{asset.sha256}{path.suffix.lower()}"
            if content is not None:
                self.content.setdefault(asset.sha256, content)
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
        path, content = verified_asset(asset, self.source, self.checked, kind="acquisition")
        relative = Path("assets/acquisitions") / asset.sha256 / path.name
        if content is not None:
            self.content.setdefault(asset.sha256, content)
        acquisition["original_raw_path"] = acquisition.get("original_raw_path", asset.path)
        acquisition["raw_path"] = relative.as_posix()
        manifest = acquisition.get("source_manifest")
        if manifest is not None:
            if not isinstance(manifest, dict):
                raise ValueError("acquisition source_manifest must be a mapping")
            content = yamlio.dump(manifest, sort_keys=True, allow_unicode=True).encode("utf-8")
            digest = sha256(content).hexdigest()
            if previous := acquisition.get("manifest_asset"):
                _checked_reference(previous, "manifest")
                _, original = verified_asset(
                    ScientificAsset(previous["path"], previous["sha256"]),
                    self.source,
                    self.checked,
                    kind="acquisition manifest",
                )
                original = original or self.content.get(previous["sha256"])
                if original is None:
                    raise ValueError("acquisition manifest bytes were not retained")
                if yamlio.load(original) != manifest:
                    raise ValueError("acquisition manifest differs from source_manifest")
                content, digest = original, previous["sha256"]
            reference = ScientificAsset(f"assets/acquisitions/{digest}/manifest.yaml", digest)
            self.content.setdefault(digest, content)
            acquisition["manifest_asset"] = reference.payload()

    def files_for(self, records: list[dict]) -> dict[Path, bytes]:
        files = {}
        root = self.destination.resolve()
        for asset in {asset for record in records for asset in scientific_assets(record)}:
            target = root / asset.path
            if not target.resolve().is_relative_to(root):
                raise ValueError(f"scientific asset destination is outside evidence: {asset.path}")
            if target.exists():
                if not target.is_file() or sha256(target.read_bytes()).hexdigest() != asset.sha256:
                    raise ValueError(
                        f"scientific asset destination has different content: {target}"
                    )
            else:
                files[target] = self.content[asset.sha256]
        return files


def _acquisitions(value: object) -> Iterator[dict]:
    """Visit explicitly declared local originals and the recorded HTTP attempts.

    A local original declares both its path and checksum. Request metadata and
    upstream manifests are source declarations, not local file references.
    """
    if isinstance(value, dict):
        for key, item in value.items():
            if key == "acquisition" and isinstance(item, dict):
                if "raw_path" in item or "sha256" in item:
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
        if value := acquisition.get("manifest_asset"):
            reference = _checked_reference(value, "manifest")
            assets.append(ScientificAsset(reference["path"], reference["sha256"]))
    return tuple(dict.fromkeys(assets))
