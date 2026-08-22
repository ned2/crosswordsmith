"""Parser for the stdlib-only ``.xd`` v3.0 interchange format (spec §9.2)."""

from __future__ import annotations

import re
import string

from .. import XwordError
from ..board import (
    ACROSS,
    DOWN,
    Board,
    Cell,
    derive_words,
    enumeration_from_answer,
    grid_answer,
    validate_grid,
)

SHADE_COLOR = "gray"

_HEADER_RE = re.compile(r"^\s*##\s*(?:\[\s*)?([^\]]+?)(?:\s*\])?\s*$")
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
        word.enumeration = enumeration_from_answer(answer)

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
