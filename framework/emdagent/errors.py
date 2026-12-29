"""Failures reported by the provider or the decision contract."""


class PolicyError(RuntimeError):
    def __init__(self, message, audit=None, failure_class="plan_rejected"):
        super().__init__(message)
        self.audit = audit
        self.failure_class = failure_class


class ProviderError(RuntimeError):
    pass
