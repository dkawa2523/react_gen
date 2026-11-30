"""Download the release file a source names in the catalog.

The URL is data, not code: a source that publishes a direct file records it as
``file:`` and this fetches it.

What it must not do is trust a 200. A site that serves a single-page app
answers every path with its own HTML, so a fetch that only checked the status
would write a web page into the registry and call it data. The body is checked
against the format the catalog declares, and a mismatch is refused.

`expect="html"` is the one case where a web page is the data: NIST CCCBDB
publishes its lists as tables on a page and has no file to download. Asking for
it explicitly keeps the refusal working everywhere else -- a source that was
supposed to hand over a release file still cannot quietly hand over a page.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from acquire import http, sources
from acquire.results import Acquired, finish, http_originals, source_issue
from reactgen import yamlio
from reactgen.data_requests import DataAttempt, DataRequest, DataResult
from reactgen.output import require_empty_output

TIMEOUT_S = 120
HTML_MARKERS = (b"<!doctype html", b"<html", b"<!DOCTYPE HTML")

# A line the real file has and a web page does not.
LOOKS_LIKE = {
    "csv": lambda body: b"," in body.split(b"\n")[0],
}


@dataclass(frozen=True)
class Fetched:
    url: str
    body: bytes | None = None
    sha256: str | None = None
    error: str | None = None
    attempt_status: str | None = None
    response: http.Response | None = None

    @property
    def ok(self) -> bool:
        return self.body is not None


def fetch(url: str, expect: str | None = None) -> Fetched:
    """Retrieve one file and check it is the format the catalog promised."""

    if not url.startswith("https://"):
        return Fetched(
            url, error="the catalog must give an https url", attempt_status="not_supported"
        )
    response = http.get(url, timeout_s=TIMEOUT_S)
    if response.body is None:
        return Fetched(
            url,
            error=response.error,
            attempt_status="not_found" if response.failure_kind == "not_found" else "failed",
            response=response,
        )
    body = response.body
    problem = _wrong_content(body, expect)
    if problem:
        return Fetched(url, error=problem, attempt_status="failed", response=response)
    return Fetched(response.url, body, hashlib.sha256(body).hexdigest(), response=response)


def _wrong_content(body: bytes, expect: str | None) -> str | None:
    head = body[:400].lower()
    if expect != "html" and any(marker.lower() in head for marker in HTML_MARKERS):
        return "the server answered with a web page, not the release file"
    looks_right = LOOKS_LIKE.get(expect or "")
    if looks_right and not looks_right(body[:4000]):
        return f"the body does not look like {expect}"
    return None


def fetch_file(
    source: str, catalog: Path, out: Path, requests: tuple[DataRequest, ...] = ()
) -> DataResult:
    """Fetch a catalog release as source_file, without declaring scientific values."""
    out = Path(out)
    require_empty_output(out)
    document = sources.source_catalog(Path(catalog))
    entry = next(
        (row for row in document["sources"] if sources.catalog_identifier(row) == source), None
    )
    data = Acquired()
    unsupported = tuple(
        DataAttempt(
            request,
            "not_supported",
            "file download does not identify or convert scientific quantities",
            source,
        )
        for request in requests
        if request.target != source or request.quantity != "source_file"
    )
    if entry is None or not entry.get("file"):
        attempts = (
            DataAttempt(
                DataRequest(source, "source_file"),
                "not_supported",
                "catalog names no direct file",
                source,
            ),
            *unsupported,
        )
        return finish(Path(out), source, data, attempts)
    got = fetch(entry["file"], entry.get("format"))
    http_attempts: list[dict] = []
    if got.response is not None:
        data.pages, http_attempts = http_originals((got.response,), source)
        data.source["acquisition"] = {"http_attempts": http_attempts}
    if got.body is None:
        status, reason = source_issue(got, got.error or "no response body")
        return finish(
            Path(out),
            source,
            data,
            (DataAttempt(DataRequest(source, "source_file"), status, reason, source), *unsupported),
        )
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    # A URL is not a local filename. One acquisition owns one empty output,
    # and this reserved input name cannot collide with its published outputs.
    # The manifest and common raw assets retain the full content hash.
    path = out / "original.bin"
    path.write_bytes(got.body)
    manifest = out / "acquisition.yaml"
    manifest.write_text(
        yamlio.dump(
            {
                "source_id": source,
                **{
                    name: entry[name]
                    for name in ("provider", "collection", "release")
                    if entry.get(name) is not None
                },
                "requested_url": entry["file"],
                "final_url": got.url,
                "sha256": got.sha256,
                "retrieved_at": datetime.now(UTC).isoformat(),
                "format": entry.get("format"),
                "format_version": entry.get("format_version"),
                "file": path.name,
                **({"http_attempts": http_attempts} if http_attempts else {}),
                **{
                    name: entry[name]
                    for name in ("rights", "notice", "license", "licence")
                    if name in entry
                },
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    data.artifacts = {"file": path, "acquisition": manifest}
    return finish(
        out,
        source,
        data,
        (DataAttempt(DataRequest(source, "source_file"), "produced", source=source), *unsupported),
    )
