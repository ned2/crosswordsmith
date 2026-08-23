"""Read-only Across Lite ``.puz`` adapter via pinned pypuz (spec §9.1)."""

from __future__ import annotations

from typing import Any

from .. import XwordError
from ..board import (
    ACROSS,
    DOWN,
    Board,
    Cell,
    derive_words,
    enumeration_from_cells,
    grid_answer,
    validate_grid,
)

_MISSING_EXTRA = (
    ".puz input needs the optional puz extra. Install it with "
    "`pip install 'xword[puz]'` (or run via `uv run --extra puz xword …`)."
)


def _pypuz() -> Any:
    """Lazy-import pypuz's byte reader, mapping its one dependency failure."""
    try:
        from pypuz.file_types import puz
    except ImportError as exc:
        raise XwordError(_MISSING_EXTRA) from exc
    return puz


def parse(data: bytes) -> Board:
    if not isinstance(data, bytes):
        raise XwordError(".puz input is binary; pass bytes rather than decoded text")

    puz = _pypuz()
    try:
        return _parse_puzzle(data, puz)
    except ImportError as exc:
        raise XwordError(_MISSING_EXTRA) from exc
    except XwordError:
        raise
    except Exception as exc:
        raise XwordError(f"invalid .puz input: {exc}") from exc


def _parse_puzzle(data: bytes, puz: Any) -> Board:
    source = puz.load(data)
    if source.is_solution_locked():
        raise XwordError("locked .puz solutions are not supported")

    expected = source.width * source.height
    if source.width <= 0 or source.height <= 0 or len(source.solution) != expected:
        raise XwordError(
            f"invalid .puz grid: {source.width}x{source.height} dimensions do not "
            f"match {len(source.solution)} solution cells"
        )

    rebus = source.rebus() if source.has_rebus() else None
    markup = source.markup().markup if source.has_markup() else []
    flat = []
    for index, value in enumerate(source.solution):
        if value in (".", ":"):
            flat.append(None)
            continue
        token = (
            rebus.get_rebus_solution(index)
            if rebus is not None and rebus.is_rebus_square(index)
            else value
        )
        flat.append(
            Cell(
                letter=token,
                circle=bool(
                    index < len(markup) and markup[index] & puz.GridMarkup.Circled
                ),
            )
        )
    grid = [
        flat[offset : offset + source.width]
        for offset in range(0, expected, source.width)
    ]
    validate_grid(grid)
    words = derive_words(grid)

    meta = {
        key: value
        for key in ("title", "author")
        if (value := getattr(source, key, ""))
    }
    warnings = [
        f".puz source field {key!r} has no Board home; dropped"
        for key in ("copyright", "notes")
        if getattr(source, key, "")
    ]
    for name, flag in (
        ("previously incorrect", puz.GridMarkup.PreviouslyIncorrect),
        ("incorrect", puz.GridMarkup.Incorrect),
        ("revealed", puz.GridMarkup.Revealed),
    ):
        count = sum(bool(value & flag) for value in markup)
        if count:
            warnings.append(
                f".puz GEXT flag {name!r} has no Board home; dropped from "
                f"{count} cell{'s' if count != 1 else ''}"
            )
    board = Board(
        height=source.height,
        width=source.width,
        grid=grid,
        words=words,
        meta=meta,
        parse_warnings=warnings,
    )

    by_key = {(word.number, word.direction): word for word in words}
    numbering = source.clue_numbering()
    for direction, clues in ((ACROSS, numbering.across), (DOWN, numbering.down)):
        for clue in clues:
            key = (int(clue["num"]), direction)
            word = by_key.get(key)
            if word is None:
                raise XwordError(
                    f"invalid .puz clue {clue['num']}{direction[0].upper()}: "
                    "no derived word"
                )
            word.clue = clue["clue"]
            word.answer = grid_answer(board, word)
            word.enumeration = enumeration_from_cells(word.cells)
    return board
