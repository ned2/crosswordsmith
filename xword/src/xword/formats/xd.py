"""Parser for the stdlib-only ``.xd`` v3.0 interchange format (spec §9.2)."""

from __future__ import annotations

import re
import string
from typing import Any

from .. import XwordError
from ..board import (
    ACROSS,
    DOWN,
    Board,
    Cell,
    derive_words,
    enumeration_cell_count,
    enumeration_from_answer,
    enumeration_from_cells,
    grid_answer,
    validate_grid,
)

SHADE_COLOR = "gray"

_HEADER_RE = re.compile(r"^\s*##\s+(?:\[\s*)?([^\]]+?)(?:\s*\])?\s*$")
_META_RE = re.compile(r"^([^:]+):\s*(.*)$")
_CLUE_RE = re.compile(r"^([A-Za-z]?)(\d+)\.\s*(.*?)\s+~\s+(.*)$")
_CLUE_META_RE = re.compile(r"^([A-Za-z]?)(\d+)\s+\^([^:]+):\s*(.*)$")
_MARKUP_RE = re.compile(r"\{([/*_-])(.*?)\1\}")


def parse(text: str) -> Board:
    if not isinstance(text, str):
        raise XwordError(".xd input must be UTF-8 text")
    sections = _split_sections(text)
    metadata, special, rebus, warnings = _parse_metadata(sections.get("metadata", []))
    grid = _parse_grid(sections.get("grid"), special, rebus)
    words = derive_words(grid)
    board = Board(
        height=len(grid),
        width=len(grid[0]),
        grid=grid,
        words=words,
        meta=metadata,
        parse_warnings=warnings,
    )

    if any(line.strip() for line in sections.get("notes", [])):
        board.parse_warnings.append(".xd Notes section has no Board home; dropped")
    _parse_clues(sections.get("clues"), board)
    return board


def serialize(board: Board) -> str:
    """Emit the canonical explicit-header `.xd` form (D6 / spec §9.2)."""
    if len(board.grid) != board.height or any(
        len(row) != board.width for row in board.grid
    ):
        raise XwordError("Board dimensions do not match its grid")

    features: dict[tuple[int, int], tuple[bool, bool]] = {}
    circle_cells: set[tuple[int, int]] = set()
    shaded_cells: set[tuple[int, int]] = set()
    for row, cells in enumerate(board.grid):
        for col, cell in enumerate(cells):
            if cell is None:
                continue
            circle, shaded = _xd_cell_features(cell)
            features[(row, col)] = (circle, shaded)
            if circle:
                circle_cells.add((row, col))
            if shaded:
                shaded_cells.add((row, col))

    if circle_cells and shaded_cells and circle_cells != shaded_cells:
        raise XwordError(
            ".xd has one global Special header and cannot preserve different "
            "circle and shaded cell sets; use ipuz or exolve"
        )

    reserved_special_letters = {
        cell.letter.lower()
        for row, cells in enumerate(board.grid)
        for col, cell in enumerate(cells)
        if cell is not None
        and any(features[(row, col)])
        and cell.letter is not None
        and len(cell.letter) == 1
        and cell.letter.upper() in string.ascii_uppercase
    }
    rebus_symbols: dict[tuple[str, bool], str] = {}
    rebus_entries: dict[str, str] = {}
    grid_lines: list[str] = []
    for row, cells in enumerate(board.grid):
        encoded: list[str] = []
        for col, cell in enumerate(cells):
            if cell is None:
                encoded.append("#")
                continue
            special = any(features[(row, col)])
            if cell.letter is None:
                if special:
                    raise XwordError(
                        ".xd cannot mark an unfilled cell as circled/shaded; use "
                        "ipuz or exolve"
                    )
                encoded.append(".")
                continue
            letter = cell.letter.upper()
            if len(letter) == 1 and letter in string.ascii_uppercase:
                encoded.append(letter.lower() if special else letter)
                continue
            if any(ch.isspace() for ch in letter) or "=" in letter:
                raise XwordError(
                    f".xd Rebus header cannot encode token {cell.letter!r}; use "
                    "ipuz or exolve"
                )
            rebus_key = (letter, special)
            if rebus_key not in rebus_symbols:
                if special:
                    available = (
                        token
                        for token in string.ascii_lowercase
                        if token not in reserved_special_letters
                        and token not in rebus_entries
                    )
                    symbol = next(available, "")
                    if not symbol:
                        raise XwordError(
                            ".xd has no unambiguous lowercase token left for a "
                            "Special rebus; use ipuz or exolve"
                        )
                else:
                    number = 1 + sum(token.isdigit() for token in rebus_entries)
                    if number > 9:
                        raise XwordError(
                            ".xd canonical output supports at most 9 distinct "
                            "ordinary rebus tokens; use ipuz or exolve"
                        )
                    symbol = str(number)
                rebus_symbols[rebus_key] = symbol
                rebus_entries[symbol] = letter
            encoded.append(rebus_symbols[rebus_key])
        grid_lines.append("".join(encoded))

    metadata = _serialize_metadata(board.meta, rebus_entries, circle_cells, shaded_cells)
    clue_lines = _serialize_clues(board)
    sections = [
        "## Metadata\n" + "\n".join(metadata),
        "## Grid\n" + "\n".join(grid_lines),
        "## Clues\n" + "\n".join(clue_lines),
    ]
    return "\n\n".join(sections) + "\n"


def _xd_cell_features(cell: Cell) -> tuple[bool, bool]:
    style: dict[str, Any] = dict(cell.style or {})
    barred = style.pop("barred", None)
    if cell.bar_right or cell.bar_below or barred:
        raise XwordError(".xd cannot represent barred cells; use ipuz or exolve")
    if cell.prefilled:
        raise XwordError(".xd cannot represent prefilled cells; use ipuz or exolve")

    shape = style.pop("shapebg", None)
    if shape not in (None, "", "circle"):
        raise XwordError(
            f".xd cannot represent cell shape {shape!r}; use ipuz or exolve"
        )
    circle = cell.circle or shape == "circle"

    color = style.pop("color", None)
    shaded = color not in (None, "")
    if shaded and (not isinstance(color, str) or color.casefold() != SHADE_COLOR):
        raise XwordError(
            ".xd has binary shading and cannot preserve a non-canonical cell "
            "color; use ipuz or exolve"
        )
    if style:
        raise XwordError(
            f".xd cannot represent cell styling keys {', '.join(sorted(style))}; "
            "use ipuz or exolve"
        )
    return circle, shaded


def _serialize_metadata(
    board_meta: dict[str, Any],
    rebus_entries: dict[str, str],
    circle_cells: set[tuple[int, int]],
    shaded_cells: set[tuple[int, int]],
) -> list[str]:
    lines: list[str] = []
    for key, label in (("title", "Title"), ("author", "Author")):
        if key in board_meta:
            value = board_meta[key]
            if not isinstance(value, str):
                raise XwordError(f".xd {label} metadata must be text")
            if "\n" in value or "\r" in value:
                raise XwordError(
                    f".xd {label} metadata cannot contain a line break; use "
                    "ipuz or exolve"
                )
            lines.append(f"{label}: {value}")

    remaining: dict[str, str] = {}
    for key, value in board_meta.items():
        if key in {"title", "author"}:
            continue
        if not isinstance(value, str):
            raise XwordError(f".xd metadata key {key!r} must have a text value")
        remaining[key] = value
    if rebus_entries:
        remaining["Rebus"] = " ".join(
            f"{symbol}={rebus_entries[symbol]}"
            for symbol in sorted(
                rebus_entries,
                key=lambda token: (0, int(token))
                if token.isdigit()
                else (1, token),
            )
        )
    flags = [
        name
        for name, cells in (("circle", circle_cells), ("shaded", shaded_cells))
        if cells
    ]
    if flags:
        remaining["Special"] = " ".join(flags)
    lines.extend(
        f"{key}: {remaining[key]}" for key in sorted(remaining, key=str.casefold)
    )
    return lines


def _serialize_clues(board: Board) -> list[str]:
    groups: list[list[str]] = []
    for direction, prefix in ((ACROSS, "A"), (DOWN, "D")):
        lines: list[str] = []
        for word in sorted(
            (word for word in board.words if word.direction == direction),
            key=lambda word: word.number,
        ):
            clue = word.clue or ""
            if _MARKUP_RE.search(clue):
                raise XwordError(
                    f".xd cannot encode literal clue markup for {prefix}{word.number} "
                    "without changing it; use ipuz or exolve"
                )
            if "\\" in clue or "\n" in clue or "\r" in clue or " ~ " in clue:
                raise XwordError(
                    f".xd cannot encode clue text for {prefix}{word.number} "
                    "without changing it; use ipuz or exolve"
                )
            answer = word.answer or grid_answer(board, word)
            if answer is None:
                raise XwordError(
                    f".xd requires a full answer for {prefix}{word.number}; use "
                    "ipuz or exolve"
                )
            lines.append(f"{prefix}{word.number}. {clue} ~ {answer}")
        groups.append(lines)
    if groups[0] and groups[1]:
        return groups[0] + [""] + groups[1]
    return groups[0] + groups[1]


def _split_sections(text: str) -> dict[str, list[str]]:
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    if lines and lines[0].strip().upper() == "<ACROSS PUZZLE>":
        lines = lines[1:]
    if any(_HEADER_RE.match(line) for line in lines):
        return _split_explicit(lines)
    return _split_implicit(lines)


def _split_explicit(lines: list[str]) -> dict[str, list[str]]:
    sections: dict[str, list[str]] = {}
    current: str | None = None
    seen_header = False
    for line in lines:
        header = _HEADER_RE.match(line)
        if header:
            seen_header = True
            name = header.group(1).strip().lower()
            current = name if name in {"metadata", "grid", "clues", "notes"} else None
            if current is not None:
                if current in sections:
                    raise XwordError(f"duplicate .xd section {current!r}")
                sections[current] = []
            continue
        if current is not None:
            sections[current].append(line)
        elif line.strip() and not seen_header:
            raise XwordError(".xd content appears before its first explicit section header")
    if "grid" not in sections or "clues" not in sections:
        raise XwordError(".xd input requires Grid and Clues sections")
    return sections


def _split_implicit(lines: list[str]) -> dict[str, list[str]]:
    groups: list[list[str]] = []
    current: list[str] = []
    blanks = 0
    for line in lines:
        if not line.strip():
            blanks += 1
            continue
        if blanks >= 2 and current:
            groups.append(current)
            current = []
        elif blanks == 1 and current:
            current.append("")
        blanks = 0
        current.append(line)
    if current:
        groups.append(current)
    if len(groups) not in (3, 4):
        raise XwordError(
            "implicit .xd input requires Metadata, Grid, and Clues blocks "
            "separated by at least two blank lines"
        )
    return {
        "metadata": groups[0],
        "grid": groups[1],
        "clues": groups[2],
        **({"notes": groups[3]} if len(groups) == 4 else {}),
    }


def _parse_metadata(
    lines: list[str],
) -> tuple[dict[str, str], set[str], dict[str, str], list[str]]:
    metadata: dict[str, str] = {}
    warnings: list[str] = []
    semantic: dict[str, str] = {}
    seen: set[str] = set()
    for line in lines:
        if not line.strip():
            continue
        match = _META_RE.match(line.strip())
        if not match:
            raise XwordError(f"invalid .xd metadata line: {line!r}")
        key, value = match.group(1).strip(), match.group(2).strip()
        folded = key.casefold()
        if folded in seen:
            raise XwordError(f"duplicate .xd metadata key {key!r}")
        seen.add(folded)
        if folded in {"title", "author"}:
            metadata[folded] = value
        elif folded in {"special", "rebus"}:
            semantic[folded] = value
        elif folded == "cluegroup":
            raise XwordError(
                ".xd Cluegroup metadata is unsupported; only Across/Down clue "
                "groups have a Board home"
            )
        else:
            warnings.append(f".xd metadata key {key!r} has no Board home; dropped")

    special = {
        token
        for token in re.split(r"[,\s]+", semantic.get("special", "").lower())
        if token
    }
    unknown_special = special - {"circle", "shaded"}
    if unknown_special:
        raise XwordError(
            f"unsupported .xd Special flag {sorted(unknown_special)[0]!r}; "
            "expected circle and/or shaded"
        )
    return metadata, special, _parse_rebus(semantic.get("rebus", "")), warnings


def _parse_rebus(value: str) -> dict[str, str]:
    if not value:
        return {}
    rebus: dict[str, str] = {}
    for item in value.split():
        if "=" not in item:
            raise XwordError(f"invalid .xd Rebus mapping {item!r}")
        token, expansion = item.split("=", 1)
        if len(token) != 1 or not expansion:
            raise XwordError(f"invalid .xd Rebus mapping {item!r}")
        if token in string.ascii_uppercase or token in "#_.":
            raise XwordError(f"reserved .xd rebus grid token {token!r}")
        if token in rebus:
            raise XwordError(f"duplicate .xd Rebus token {token!r}")
        rebus[token] = expansion.upper()
    return rebus


def _parse_grid(
    lines: list[str] | None, special: set[str], rebus: dict[str, str]
) -> list[list[Cell | None]]:
    if lines is None:
        raise XwordError(".xd input has no Grid section")
    rows = [line.strip() for line in lines if line.strip()]
    if not rows:
        raise XwordError("empty .xd grid")
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        raise XwordError("ragged .xd grid")

    grid: list[list[Cell | None]] = []
    for row_number, row in enumerate(rows, start=1):
        cells: list[Cell | None] = []
        for col_number, token in enumerate(row, start=1):
            if token in "#_":
                cells.append(None)
                continue
            if token == ".":
                cells.append(Cell())
                continue
            is_special = token in string.ascii_lowercase
            if is_special and not special:
                raise XwordError(
                    f"lowercase .xd cell at row {row_number}, column {col_number} "
                    "requires a Special header"
                )
            if token in rebus:
                letter = rebus[token]
            elif token in string.ascii_uppercase:
                letter = token
            elif is_special:
                letter = token.upper()
            else:
                raise XwordError(
                    f"rebus grid token {token!r} at row {row_number}, column "
                    f"{col_number} has no Rebus header mapping"
                )
            cells.append(
                Cell(
                    letter=letter,
                    circle=is_special and "circle" in special,
                    style={"color": SHADE_COLOR}
                    if is_special and "shaded" in special
                    else None,
                )
            )
        grid.append(cells)
    validate_grid(grid)
    return grid


def _parse_clues(lines: list[str] | None, board: Board) -> None:
    if lines is None:
        raise XwordError(".xd input has no Clues section")
    by_key = {(word.number, word.direction): word for word in board.words}
    seen: set[tuple[int, str]] = set()
    markup_clues = 0
    for raw_line in lines:
        line = raw_line.strip()
        if not line:
            continue
        metadata = _CLUE_META_RE.match(line)
        if metadata:
            group = _clue_group(metadata.group(1))
            number = int(metadata.group(2))
            key = metadata.group(3).strip()
            board.parse_warnings.append(
                f".xd clue {group[0].upper()}{number} metadata key {key!r} "
                "has no Board home; dropped"
            )
            continue

        clue_match = _CLUE_RE.match(line)
        if not clue_match:
            if re.match(r"^\d+\.", line):
                raise XwordError(".xd uniclues have no Board home")
            raise XwordError(f"invalid .xd clue line: {raw_line!r}")
        direction = _clue_group(clue_match.group(1))
        number = int(clue_match.group(2))
        word = by_key.get((number, direction))
        if word is None:
            raise XwordError(
                f".xd clue {clue_match.group(1).upper()}{number} has no derived word"
            )
        key = (number, direction)
        if key in seen:
            raise XwordError(
                f"duplicate .xd clue {clue_match.group(1).upper()}{number}"
            )
        seen.add(key)

        clue = re.sub(r"\s*\\\s*", " ", clue_match.group(3)).strip()
        clue, substitutions = _MARKUP_RE.subn(lambda match: match.group(2), clue)
        if substitutions:
            markup_clues += 1
        answer = clue_match.group(4).strip()
        if not answer:
            raise XwordError(
                f".xd clue {clue_match.group(1).upper()}{number} has no answer"
            )
        solution = grid_answer(board, word)
        if solution is not None and _answer_letters(answer) != solution.upper():
            raise XwordError(
                f".xd clue {clue_match.group(1).upper()}{number} answer does not "
                "match the grid"
            )
        word.clue = clue
        word.answer = answer
        enumeration = enumeration_from_answer(answer)
        word.enumeration = (
            enumeration
            if enumeration_cell_count(enumeration) == len(word.cells)
            else enumeration_from_cells(word.cells)
        )

    missing = sorted(set(by_key) - seen, key=lambda item: (item[0], item[1]))
    if missing:
        number, direction = missing[0]
        raise XwordError(f".xd Clues section is missing {direction} clue {number}")
    if markup_clues:
        board.parse_warnings.append(
            f".xd clue markup stripped from {markup_clues} "
            f"clue{'s' if markup_clues != 1 else ''}"
        )


def _clue_group(group: str) -> str:
    if not group:
        raise XwordError(".xd uniclues have no Board home")
    upper = group.upper()
    if upper == "A":
        return ACROSS
    if upper == "D":
        return DOWN
    raise XwordError(f".xd clue group {upper!r} has no Board home; expected A or D")


def _answer_letters(answer: str) -> str:
    return "".join(ch for ch in answer if ch not in " -'.").upper()
