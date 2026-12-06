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

from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from acquire import http, snapshot, sources
from acquire.results import http_originals, source_issue
from reactgen import yamlio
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
    error: str | None = None
    attempt_status: str | None = None
    response: http.Response | None = None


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
    return Fetched(response.url, body, response=response)


def _wrong_content(body: bytes, expect: str | None) -> str | None:
    head = body[:400].lower()
    if expect != "html" and any(marker.lower() in head for marker in HTML_MARKERS):
        return "the server answered with a web page, not the release file"
    looks_right = LOOKS_LIKE.get(expect or "")
    if looks_right and not looks_right(body[:4000]):
        return f"the body does not look like {expect}"
    return None


def fetch_file(source: str, catalog: Path, out: Path) -> dict:
    """Save the catalog original and acquisition receipt for an explicit converter."""
    if not source.strip():
        raise ValueError("fetch source ID must be nonempty text")
    out = Path(out)
    require_empty_output(out)
    entries = sources.read_catalog(catalog)["sources"]
    entry: dict = next((row for row in entries if row["source_id"] == source), {})
    receipt = {
        "source_id": source,
        **{
            name: entry[name]
            for name in (
                "provider",
                "collection",
                "release",
                "format",
                "format_version",
                "rights",
                "notice",
                "license",
                "licence",
            )
            if name in entry
        },
    }
    if url := entry.get("file"):
        receipt["requested_url"] = url
        got = fetch(url, entry.get("format"))
        primary: tuple[snapshot.RawInput, ...] = ()
        if got.body is None:
            status, reason = source_issue(got, got.error or "no response body")
            receipt.update(status=status, reason=reason)
        else:
            # The URL need not name a local file. Only accepted bytes become the original.
            filename = "original.bin"
            raw, location = snapshot.raw_input(filename, got.body)
            location["raw_path"] = filename
            primary = ((raw, location),)
            receipt.update(
                status="downloaded",
                file=filename,
                sha256=location["sha256"],
                final_url=got.url,
                retrieved_at=datetime.now(UTC).isoformat(),
            )
        pages: tuple[snapshot.RawInput, ...] = ()
        if got.response is not None:
            pages, attempts = http_originals((got.response,), source, primary)
            receipt["http_attempts"] = attempts
        snapshot.write_originals(out, (*primary, *pages))
    else:
        receipt.update(status="not_supported", reason="catalog names no direct file")
    snapshot.write_bytes(
        out / "acquisition.yaml", yamlio.dump(receipt, sort_keys=False).encode("utf-8")
    )
    return receipt
