"""Local RDKit feature loading, independent of graph and calculation outcomes.

Only recognised dependency failures become unavailable capabilities. Callers
decide whether that means an unresolved graph operation or a failed job.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from functools import cache
from importlib import import_module
from typing import Any


class RDKitUnavailable(RuntimeError):
    """A required optional module or native binary cannot be loaded."""


_usage: ContextVar[dict[str, str] | None] = ContextVar("rdkit_usage", default=None)


@contextmanager
def rdkit_usage() -> Iterator[dict[str, str]]:
    """Collect successful RDKit use within one analysis, including cached loads."""
    backends: dict[str, str] = {}
    token = _usage.set(backends)
    try:
        yield backends
    finally:
        _usage.reset(token)


def rdkit_modules(*features: str) -> tuple[Any, ...]:
    """Load just the requested features, preserving known native failure causes."""
    modules = []
    for feature in features:
        module, failure = _load_module("rdkit." + feature)
        if failure is not None:
            raise RDKitUnavailable(failure)
        modules.append(module)
        if (usage := _usage.get()) is not None:
            usage["rdkit"] = rdkit_version()
    return tuple(modules)


def rdkit_version() -> str:
    """Report the loaded package version, rather than an unrelated distribution."""
    module, failure = _load_module("rdkit")
    if failure is not None:
        raise RDKitUnavailable(failure)
    return str(module.__version__)


@cache
def _load_module(name: str) -> tuple[Any, str | None]:
    """Cache success and known failure for this process; unknown errors propagate."""
    try:
        return import_module(name), None
    except ModuleNotFoundError as error:
        if error.name is None or not (
            error.name in {"rdkit", "numpy"} or error.name.startswith(("rdkit.", "numpy."))
        ):
            raise
        return None, f"optional RDKit feature {name} requires module {error.name}: {error}"
    except ImportError as error:
        if not any(
            text in str(error).lower()
            for text in (
                "dll load failed",
                "application control",
                "cannot open shared object file",
                "undefined symbol",
                "dlopen(",
            )
        ):
            raise
        return None, f"optional RDKit binary dependency for {name} could not load: {error}"
    except OSError as error:
        if getattr(error, "winerror", None) not in {126, 193, 206, 577}:
            raise
        return None, f"optional RDKit binary dependency for {name} could not load: {error}"
