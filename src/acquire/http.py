"""Finite HTTPS retrieval shared by explicit external-data operations."""

from __future__ import annotations

import time
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field, replace
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime
from http.client import HTTPException, IncompleteRead
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.parse import urljoin, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

USER_AGENT = "reactgen-acquire/1.0"
MAX_ATTEMPTS = 3
MAX_REDIRECTS = 5
BACKOFF_S = 0.5
MAX_RETRY_WAIT_S = 10.0
_last_request: dict[str, float] = {}
_rate_lock = Lock()


class _ExplicitRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


# Automatic redirects would bypass request pacing and discard original bodies.
urlopen = build_opener(_ExplicitRedirect()).open


@dataclass(frozen=True)
class Attempt:
    number: int
    url: str
    status: int | None
    kind: str
    reason: str
    started_at: str
    retry_wait_s: float = 0.0
    body: bytes | None = field(default=None, repr=False)
    final_url: str | None = None
    redirect_url: str | None = None

    def document(self) -> dict:
        return {
            "number": self.number,
            "url": self.url,
            "final_url": self.final_url or self.url,
            "status": self.status,
            "kind": self.kind,
            "reason": self.reason,
            "started_at": self.started_at,
            "retry_wait_s": self.retry_wait_s,
            **({"redirect_url": self.redirect_url} if self.redirect_url is not None else {}),
        }


@dataclass(frozen=True)
class Response:
    url: str
    body: bytes | None
    attempts: tuple[Attempt, ...]
    error: str | None = None
    failure_kind: str | None = None


_responses: ContextVar[dict[str, Response] | None] = ContextVar(
    "acquisition_responses", default=None
)


@contextmanager
def session() -> Iterator[None]:
    """Reuse successful original responses only during one explicit run."""
    token = _responses.set({})
    try:
        yield
    finally:
        _responses.reset(token)


def get(url: str, *, timeout_s: float = 30.0) -> Response:
    """Keep each response, retrying only transient failures within a fixed budget.

    PubChem property, synonym, fallback and retry requests share a host-wide
    minimum start interval. A long Retry-After stops
    the bounded operation instead of retrying before the server permits it.
    """
    if not _https(url):
        raise ValueError("external acquisition requires an https URL")
    responses = _responses.get()
    if responses is not None and url in responses:
        return responses[url]
    attempts: list[Attempt] = []
    redirects = retries = 0
    current = url
    while True:
        _pace(urlsplit(current).hostname or "")
        attempt, retry_after = _once(current, timeout_s, len(attempts) + 1)
        if attempt.kind == "ok":
            result = Response(attempt.final_url or attempt.url, attempt.body, (*attempts, attempt))
            if responses is not None:
                responses[url] = result
            return result
        if attempt.redirect_url is not None:
            attempts.append(attempt)
            destination = urljoin(current, attempt.redirect_url)
            redirects += 1
            if not _https(destination) or redirects > MAX_REDIRECTS:
                reason = (
                    "redirect destination must use https"
                    if not _https(destination)
                    else "HTTP redirect limit exceeded"
                )
                return Response(current, None, tuple(attempts), reason, "redirect")
            current = destination
            continue
        delay = _retry_delay(attempt, retry_after, retries) if retries < MAX_ATTEMPTS - 1 else None
        if delay is None:
            attempts.append(attempt)
            return Response(attempt.url, None, tuple(attempts), attempt.reason, attempt.kind)
        attempts.append(replace(attempt, retry_wait_s=delay))
        retries += 1
        time.sleep(delay)


def _https(url: str) -> bool:
    parsed = urlsplit(url)
    return parsed.scheme == "https" and bool(parsed.hostname)


def _pace(host: str) -> None:
    interval = 0.25 if host == "pubchem.ncbi.nlm.nih.gov" else 0.0
    if not interval:
        return
    with _rate_lock:
        delay = interval - (time.monotonic() - _last_request.get(host, float("-inf")))
        if delay > 0:
            time.sleep(delay)
        _last_request[host] = time.monotonic()


def _once(url: str, timeout_s: float, number: int) -> tuple[Attempt, str | None]:
    started = datetime.now(UTC).isoformat()
    request = Request(url, headers={"User-Agent": USER_AGENT})  # noqa: S310 - https checked in get
    try:
        with urlopen(request, timeout=timeout_s) as response:
            body = response.read()
            final_url = response.geturl()
            status = response.getcode()
        return Attempt(number, url, status, "ok", "", started, body=body, final_url=final_url), None
    except HTTPError as error:
        body = _error_body(error)
        kind = "not_found" if error.code == 404 else f"http_{error.code}"
        attempt = Attempt(
            number,
            url,
            error.code,
            kind,
            str(error),
            started,
            body=body,
            final_url=error.geturl(),
            redirect_url=(
                error.headers.get("Location")
                if error.code in {301, 302, 303, 307, 308} and error.headers
                else None
            ),
        )
        return attempt, error.headers.get("Retry-After") if error.headers else None
    except (URLError, OSError, HTTPException) as error:
        cause = error.reason if isinstance(error, URLError) else error
        kind = "timeout" if isinstance(cause, TimeoutError) else "network"
        return Attempt(
            number,
            url,
            None,
            kind,
            f"{type(error).__name__}: {error}",
            started,
            body=error.partial if isinstance(error, IncompleteRead) else None,
        ), None


def _error_body(error: HTTPError) -> bytes | None:
    try:
        return error.read()
    except IncompleteRead as problem:
        return problem.partial
    except (OSError, HTTPException, AttributeError):
        return None
    finally:
        error.close()


def _retry_delay(attempt: Attempt, retry_after: str | None, retries: int) -> float | None:
    if attempt.kind not in {"timeout", "network"} and attempt.status not in {
        429,
        500,
        502,
        503,
        504,
    }:
        return None
    delay = BACKOFF_S * 2**retries
    if retry_after is not None:
        try:
            server_delay = float(retry_after)
        except ValueError:
            try:
                date = parsedate_to_datetime(retry_after)
                server_delay = (date - datetime.now(UTC)).total_seconds()
            except (TypeError, ValueError, OverflowError):
                server_delay = 0.0
        delay = max(delay, server_delay)
    return delay if 0 <= delay <= MAX_RETRY_WAIT_S else None
