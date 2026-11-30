"""Scientific producer tests run their fake engines at the producer boundary."""

import pytest

from reactgen import yamlio
from reactgen.data_requests import DataResult
from reactgen_compute import operations


@pytest.fixture
def engine_producer(monkeypatch):
    """Exercise actual producer/report conversion without testing subprocess transport.

    Isolation has its own real-child tests. This fixture is not an application
    option and is requested only by tests that install a local fake engine.
    """

    def produce(operation, input_path, raw, out, options, requests, outputs, resources):
        completed = operations._execute(operation, input_path, out, options)
        original = out / operations.PRODUCERS[operation].INPUT_FILE
        return DataResult(
            operations._artifacts(operation, out, original),
            operations.PRODUCERS[operation].outcomes(out, requests, outputs),
            "completed" if completed else "failed",
        )

    monkeypatch.setattr(operations, "_run_engine", produce)


@pytest.fixture
def renamed_calculation_snapshot():
    """Relocate verified bytes without preserving meaningful file names or suffixes."""

    def rename(snapshot):
        document = yamlio.load(snapshot.read_bytes())
        for record in document["records"]:
            for asset in record["calculation_assets"]:
                original = snapshot.parent / asset["path"]
                name = "opaque/" + asset["sha256"]
                relocated = snapshot.parent / name
                relocated.parent.mkdir(exist_ok=True)
                relocated.write_bytes(original.read_bytes())
                asset["path"] = name
                asset.pop("original_path", None)
        output = snapshot.with_name("renamed.yaml")
        output.write_text(yamlio.dump(document), encoding="utf-8")
        return output

    return rename
