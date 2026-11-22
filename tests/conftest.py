"""Scientific producer tests run their fake engines at the producer boundary."""

import pytest

from reactgen.data_requests import DataResult
from reactgen_compute import operations


@pytest.fixture
def engine_producer(monkeypatch):
    """Exercise actual producer/report conversion without testing subprocess transport.

    Isolation has its own real-child tests. This fixture is not an application
    option and is requested only by tests that install a local fake engine.
    """

    def produce(operation, input_path, raw, out, options, requests, outputs, resources):
        operations._execute(operation, input_path, out, options)
        original = out / operations.PRODUCERS[operation].INPUT_FILE
        return DataResult(
            operations._artifacts(operation, out, original),
            operations.PRODUCERS[operation].outcomes(out, requests, outputs),
        )

    monkeypatch.setattr(operations, "_run_engine", produce)
