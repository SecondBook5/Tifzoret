"""Compatibility imports for scripts created before the genetics integration.

The audit helpers were renamed when the engine stopped naming any one study.
They are now :func:`attach_audit` and :func:`record_audit`, and each takes an
audit profile as its second argument; see :mod:`tifzoret.contrast_audit`.
"""

from .contrast_audit import attach_audit, record_audit

__all__ = ["attach_audit", "record_audit"]
