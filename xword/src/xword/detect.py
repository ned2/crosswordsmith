"""Format detection ladder (spec §7). `--from` always overrides."""

from __future__ import annotations

import json
import re

from . import XwordError

NATIVE = "native"
IPUZ = "ipuz"
EXOLVE = "exolve"
XD = "xd"
PUZ = "puz"

FORMATS = (NATIVE, IPUZ, EXOLVE, XD, PUZ)
PUZ_MAGIC = b"ACROSS&DOWN\0"

_XD_HEADER_RE = re.compile(
    r"^\s*##\s*(?:\[\s*)?(?:metadata|grid|clues)(?:\s*\])?\s*$",
    re.IGNORECASE,
)


def _is_ipuz_url(value: object) -> bool:
    return isinstance(value, str) and "ipuz.org" in value


def detect(text: str) -> str:
    """Return the format name for `text`, or raise a clear XwordError."""
    try:
        obj = json.loads(text)
    except (json.JSONDecodeError, UnicodeDecodeError):
        obj = None
    if isinstance(obj, dict):
        # ipuz first (S4): the signal is a version/kind VALUE containing the
        # ipuz.org host, not the mere presence of a `version` key.
        kind = obj.get("kind")
        if _is_ipuz_url(obj.get("version")) or (
            isinstance(kind, list) and any(_is_ipuz_url(k) for k in kind)
        ):
            return IPUZ
        if {"grid", "words", "gridLength"} <= obj.keys():
            return NATIVE
    lines = text.splitlines()
    if (lines and lines[0].strip().upper() == "<ACROSS PUZZLE>") or any(
        _XD_HEADER_RE.match(line) for line in lines
    ):
        return XD
    if any(
        stripped.startswith(("exolve-begin", "exolve-width"))
        for stripped in (line.strip() for line in lines)
    ):
        return EXOLVE
    raise XwordError(
        "unrecognised input: not ipuz (no ipuz.org version/kind), not native "
        "(no grid+words+gridLength), not .xd (no <ACROSS PUZZLE> or section "
        "header), not Exolve (no exolve-begin/exolve-width marker), and not "
        ".puz (no ACROSS&DOWN magic); use --from to name the format explicitly"
    )


def detect_bytes(data: bytes) -> str:
    """Detect binary ``.puz`` before decoding all other formats as UTF-8."""
    if data[2 : 2 + len(PUZ_MAGIC)] == PUZ_MAGIC:
        return PUZ
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise XwordError(
            "unrecognised input: not .puz (no ACROSS&DOWN magic) and bytes are "
            "not valid UTF-8 for ipuz, native, .xd, or Exolve; use --from to "
            "name the format explicitly"
        ) from exc
    return detect(text)
