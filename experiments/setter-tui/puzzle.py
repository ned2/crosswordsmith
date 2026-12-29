"""SPIKE: the puzzle being set. Knows nothing about Textual or the engine."""

from __future__ import annotations

import subprocess
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from xword.board import Board, Cell, derive_words
from xword.formats import native

ROOT = Path(__file__).parents[2]
FOLD = str.maketrans({"Æ": "AE", "Œ": "OE", "Ø": "O", "Ł": "L", "Đ": "D", "Ð": "D", "Þ": "TH"})
Slot = tuple[str, int, int]  # (dir, row, col) of its first cell


def clean_words(text: str, size: int) -> tuple[list[str], list[str]]:
    """The words typed, one per line: (usable in capitals, problems)."""
    words: list[str] = []
    problems: list[str] = []
    for line in text.replace(",", "\n").splitlines():
        plain = unicodedata.normalize("NFKD", line.upper().translate(FOLD))
        word = "".join(ch for ch in plain if "A" <= ch <= "Z")
        if not line.strip() or word in words:
            continue
        if any(ch.isalnum() and not "A" <= ch <= "Z" for ch in plain):
            problems.append(f"{line.strip()}: only letters A to Z can go in a grid")
        elif not 3 <= len(word) <= size:
            problems.append(f"{line.strip()}: needs 3 to {size} letters")
        else:
            words.append(word)
    return words, problems


@dataclass
class Candidate:
    """A grid the engine found, already filled once."""

    touching: int
    score: float
    mask: list[str]
    placed: dict[Slot, str]
    fill: dict[Slot, str]

    @classmethod
    def from_json(cls, grid: dict[str, Any]) -> Candidate:
        return cls(grid["touching"], grid["score"], grid["mask"],
                   words_by_slot(grid["placed"]), words_by_slot(grid["fill"]))

    def wanted_cells(self) -> set[tuple[int, int]]:
        return {cell for slot, text in self.placed.items() for cell in cells_of(slot, len(text))}


def words_by_slot(words: list[dict[str, Any]]) -> dict[Slot, str]:
    return {(w["dir"], w["row"], w["col"]): w["text"] for w in words}


def cells_of(slot: Slot, length: int) -> list[tuple[int, int]]:
    d, r, c = slot
    return [(r, c + i) if d == "across" else (r + i, c) for i in range(length)]


@dataclass
class Puzzle:
    mask: list[str]
    wanted: dict[Slot, str]
    answers: dict[Slot, str]
    locked: set[Slot] = field(default_factory=set)
    rejected: list[str] = field(default_factory=list)
    seed: int = 0

    def __post_init__(self) -> None:
        self.size = len(self.mask)
        self.cells: dict[Slot, list[tuple[int, int]]] = {}
        self.numbers: dict[tuple[int, int], int] = {}
        self.slot_number: dict[Slot, int] = {}
        for word in derive_words(self._grid({})):
            slot = (word.direction, *word.cells[0])
            self.cells[slot] = word.cells
            self.slot_number[slot] = word.number
            self.numbers[word.cells[0]] = word.number
        self.locked |= set(self.wanted)

    @classmethod
    def from_candidate(cls, c: Candidate) -> Puzzle:
        return cls(c.mask, dict(c.placed), dict(c.fill))

    def _grid(self, letters: dict[tuple[int, int], str]) -> list[list[Cell | None]]:
        return [[None if ch == "#" else Cell(letter=letters.get((r, c)))
                 for c, ch in enumerate(row)] for r, row in enumerate(self.mask)]

    def letters(self) -> dict[tuple[int, int], str]:
        return {cell: ch for slot, text in self.answers.items()
                for cell, ch in zip(self.cells[slot], text, strict=True)}

    def slot_at(self, cell: tuple[int, int], direction: str) -> Slot | None:
        """The slot through a cell in that direction, else in the other one."""
        through = [s for s, cells in self.cells.items() if cell in cells]
        return next((s for s in through if s[0] == direction), through[0] if through else None)

    def locked_cells(self) -> set[tuple[int, int]]:
        return {cell for slot in self.locked for cell in self.cells[slot]}

    def toggle_lock(self, slot: Slot) -> None:
        self.locked ^= {slot}

    def reject(self, slot: Slot) -> None:
        self.rejected.append(self.answers[slot])

    def refill_request(self) -> dict[str, Any]:
        self.seed += 1
        return {
            "mask": self.mask, "letters": [], "ban": self.rejected, "seed": self.seed,
            "words": [{"dir": d, "row": r, "col": c, "text": self.answers[d, r, c]}
                      for d, r, c in sorted(self.locked)],
        }

    def take_fill(self, words: list[dict[str, Any]]) -> int:
        """Show a new fill. Returns how many answers changed."""
        new = words_by_slot(words)
        changed = sum(self.answers[s] != t for s, t in new.items())
        self.answers = new
        return changed

    def to_native(self) -> str:
        grid = self._grid(self.letters())
        words = derive_words(grid)
        for word in words:
            word.answer = self.answers[(word.direction, *word.cells[0])]
        return native.serialize(Board(self.size, self.size, grid, words))

    def save(self, folder: Path) -> list[Path]:
        """Canonical layout JSON, then ipuz and Exolve through the shipped CLI."""
        folder.mkdir(parents=True, exist_ok=True)
        n = 1
        while (folder / f"puzzle-{n}.json").exists():
            n += 1
        layout = folder / f"puzzle-{n}.json"
        layout.write_text(self.to_native())
        out = [layout]
        for fmt in ("ipuz", "exolve"):
            path = layout.with_suffix("." + fmt)
            subprocess.run([str(ROOT / "crosswordsmith"), "export", "--to", fmt,
                            "--out", str(path), str(layout)], check=True, capture_output=True)
            out.append(path)
        return out
