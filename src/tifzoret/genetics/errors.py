"""Exception hierarchy.

All Hachlafa failures derive from :class:`HachlafaError` so a caller can
distinguish "this analysis is misconfigured" from an internal bug or a tool
crash. The CLI catches :class:`HachlafaError` and prints it without a traceback;
anything else is a bug and keeps its traceback.
"""

from __future__ import annotations


class HachlafaError(Exception):
    """Base class for all expected, user-actionable Hachlafa failures."""


class ConfigError(HachlafaError):
    """The configuration is missing, unreadable, or violates its schema."""


class SampleSheetError(HachlafaError):
    """The sample sheet is missing, malformed, or inconsistent with the config."""


class CapabilityError(HachlafaError):
    """A module was requested that cannot run given the inputs and configuration."""


class ReferenceError(HachlafaError):
    """The reference genome is unusable, or incompatible with the alignments."""
