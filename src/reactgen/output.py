"""Filesystem precondition for independently published operation results."""

import os
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path


def require_empty_output(directory: Path) -> None:
    """Keep earlier results and inputs outside a new operation's output."""
    if directory.exists() and (not directory.is_dir() or any(directory.iterdir())):
        raise ValueError(f"output directory must be new or empty: {directory}")


@contextmanager
def single_writer(lock: Path, destination: Path) -> Iterator[None]:
    """Hold an OS lock through read, merge and commit. Keep its stable inode on release."""
    with lock.open("a+b") as stream:
        if sys.platform == "win32":
            import msvcrt

            if not stream.seek(0, os.SEEK_END):
                stream.write(b"\0")
                stream.flush()
            stream.seek(0)
            try:
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError as error:
                raise BlockingIOError(
                    f"destination already has an active writer: {destination}"
                ) from error
        else:
            import fcntl

            try:
                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as error:
                raise BlockingIOError(
                    f"destination already has an active writer: {destination}"
                ) from error
        try:
            yield
        finally:
            if sys.platform == "win32":
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
