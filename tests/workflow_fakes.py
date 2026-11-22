"""Scientific fixture producers obey the same prepared-output contract as adapters."""

from reactgen.data_requests import DataAttempt, DataResult, PreparedJob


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
            )
            for slot, request in slots.items()
        ),
    )
