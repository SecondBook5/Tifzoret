"""Compatibility imports for scripts created before the genetics integration."""

from .pten_audit import attach_pten, record_pten_audit

__all__ = ["attach_pten", "record_pten_audit"]
