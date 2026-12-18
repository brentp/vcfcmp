"""Indel repeat-sliding and canonicalization utilities."""

from ._hapmatch import repeat as _repeat

canonical_edit = _repeat.canonical_edit
flex_span = _repeat.flex_span
is_symbolic = _repeat.is_symbolic
repeat_span = _repeat.repeat_span
trim = _repeat.trim

__all__ = [
    "canonical_edit",
    "flex_span",
    "is_symbolic",
    "repeat_span",
    "trim",
]
