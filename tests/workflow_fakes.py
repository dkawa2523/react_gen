"""Scientific fixture producers obey the same prepared-output contract as adapters."""

from acquire.results import record_quantities
from reactgen import yamlio
from reactgen.data_requests import DataAttempt, DataResult, PreparedJob, source_quantity


def operation_result(
    job: PreparedJob,
    artifacts=None,
    *,
    statuses=None,
    reason="",
    source="",
    identified_target=None,
) -> DataResult:
    """Declare each unique output once; the workflow binds full request coverage."""
    slots = dict(zip(job.outputs, job.requests, strict=True))
    statuses = statuses or {}
    snapshot = (artifacts or {}).get("snapshot")
    rows = yamlio.load(snapshot.read_bytes())["records"] if snapshot is not None else ()
    return DataResult(
        {} if artifacts is None else artifacts,
        tuple(
            DataAttempt(
                request,
                statuses.get(slot, "produced"),
                reason,
                source or job.operation,
                identified_target=identified_target,
                output=slot,
                records=tuple(
                    index
                    for index, row in enumerate(rows)
                    if source_quantity(request.quantity) in record_quantities(row, "")
                )
                if statuses.get(slot, "produced") == "produced"
                else (),
            )
            for slot, request in slots.items()
        ),
    )
