"""Data plane: `parse(fmt) -> Board` and `Board -> serialize(fmt)` (spec §5.2)."""

from __future__ import annotations

from .. import XwordError
from ..board import Board
from ..detect import EXOLVE, FORMATS, IPUZ, NATIVE, PUZ, XD, detect, detect_bytes
from . import exolve, ipuz, native, puz, xd

_PARSERS = {
    NATIVE: native.parse,
    IPUZ: ipuz.parse,
    EXOLVE: exolve.parse,
    PUZ: puz.parse,
    XD: xd.parse,
}
_SERIALIZERS = {
    NATIVE: native.serialize,
    IPUZ: ipuz.serialize,
    EXOLVE: exolve.serialize,
    XD: xd.serialize,
}


def parse_board(data: str | bytes, fmt: str | None = None) -> Board:
    """Parse input into a Board, detecting the format unless `fmt` is given."""
    if fmt is None:
        try:
            fmt = detect_bytes(data) if isinstance(data, bytes) else detect(data)
        except XwordError as detection_error:
            try:
                text = data.decode("utf-8") if isinstance(data, bytes) else data
                return xd.parse(text)
            except (UnicodeDecodeError, XwordError):
                raise detection_error
    if fmt not in _PARSERS:
        raise XwordError(f"unknown format {fmt!r}; expected one of {', '.join(FORMATS)}")
    if fmt == PUZ:
        if not isinstance(data, bytes):
            raise XwordError(".puz input is binary; pass bytes rather than decoded text")
        return _PARSERS[fmt](data)
    if isinstance(data, bytes):
        try:
            data = data.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise XwordError(f"{fmt} input is not valid UTF-8: {exc}") from exc
    return _PARSERS[fmt](data)


def serialize_board(board: Board, fmt: str) -> str:
    if fmt == PUZ:
        raise XwordError(
            ".puz is read-only in xword; use kotwords for outbound binary writes"
        )
    if fmt not in _SERIALIZERS:
        raise XwordError(f"unknown format {fmt!r}; expected one of {', '.join(FORMATS)}")
    return _SERIALIZERS[fmt](board)
