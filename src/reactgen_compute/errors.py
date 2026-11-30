"""Input rejection at a calculation producer's parsing boundary."""


class CalculationInputError(ValueError):
    """The declared job is invalid; execution has not started."""


class CalculationFailed(RuntimeError):
    """A required scientific calculation did not complete successfully."""


class CalculationModelUnavailable(RuntimeError):
    """An identified physical target lies outside the selected model's domain."""
