"""SPIKE: a minimal setter's TUI. `uv run app.py [--dict FILE] [--out FOLDER] [--seconds N]`."""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Any

from rich.style import Style
from rich.text import Text
from textual import on
from textual.app import App, ComposeResult
from textual.binding import Binding
from textual.containers import Horizontal, ItemGrid, Vertical, VerticalScroll
from textual.events import Click
from textual.geometry import Region
from textual.message import Message
from textual.reactive import reactive
from textual.screen import Screen
from textual.validation import Integer
from textual.widgets import Footer, Input, Label, ProgressBar, Select, Static, TextArea

from engine import HERE, Engine
from puzzle import Candidate, Puzzle, Slot, clean_words

BLACK, WHITE, WANTED = "#20242c", "#e8e6df", "#e0a030"
INK, LOCKED, CURSOR, CURRENT = "#15181d", "#f3d9a0", "#4aa3ff", "#bcdcff"
SECONDS, LONGEST = 6, 600  # how long to look, unless told otherwise, and the most allowed
WANT = 18  # how many grids to show at a time
SUPER = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


class Thumb(Static, can_focus=True):
    """One grid, two rows of cells per line of text; your words are coloured."""

    BINDINGS = [Binding("enter", "pick", "Use this grid")]

    class Picked(Message):
        def __init__(self, candidate: Candidate):
            super().__init__()
            self.candidate = candidate

    def __init__(self, candidate: Candidate, words: list[str]):
        self.candidate = candidate
        placed = set(candidate.placed.values())
        self.missing = [w for w in words if w not in placed]
        super().__init__(self.picture(len(words)))

    def picture(self, total: int) -> Text:
        c = self.candidate
        wanted, n = c.wanted_cells(), len(c.mask)

        def colour(r: int, col: int) -> str | None:
            if r == n:
                return None  # half a line left over under an odd number of rows
            if c.mask[r][col] == "#":
                return BLACK
            return WANTED if (r, col) in wanted else WHITE

        text = Text(f"{len(c.placed)} of {total} words\n" if total else "\n", no_wrap=True)
        for r in range(0, n, 2):
            for col in range(n):
                text.append("▀", Style(color=colour(r, col), bgcolor=colour(r + 1, col)))
            text.append("\n")
        text.append(("no " + self.missing[0] if len(self.missing) == 1 else
                     f"{len(self.missing)} left out" if self.missing else "")[:n])
        return text

    def action_pick(self) -> None:
        self.post_message(self.Picked(self.candidate))

    def on_click(self) -> None:
        self.action_pick()

    def about(self) -> str:
        if self.missing:
            return "Left out: " + ", ".join(self.missing)
        return ("Holds all your words. " if self.candidate.placed else "") + "Enter to use it."

    def on_focus(self) -> None:
        self.screen.reached(self)


class ChooseScreen(Screen[None]):
    BINDINGS = [
        Binding("f5,ctrl+g", "find", "Find grids", priority=True),
        Binding("f6", "more", "More grids", priority=True),
        Binding("escape", "cancel", "Stop"),
        Binding("left", "app.focus_previous", "", show=False),
        Binding("right", "app.focus_next", "", show=False),
    ]
    job: int | None = None
    seed = 0
    grid_size = 15
    words: list[str] = []
    settled = 0  # thumbs from earlier searches: only the ones after these still change
    opening = False
    seconds = SECONDS  # what the search now running was given
    began = 0.0

    def __init__(self, seconds: int = SECONDS):
        super().__init__()
        self.first_seconds = seconds

    def on_mount(self) -> None:
        self.set_interval(0.1, self.tick)

    def on_screen_resume(self) -> None:
        self.opening = False

    def compose(self) -> ComposeResult:
        with Horizontal():
            with Vertical(id="side"):
                yield Label("Words you want, one per line")
                yield TextArea(id="words")
                yield Select([("15 x 15", 15), ("13 x 13", 13)], value=15, allow_blank=False, id="size")
                yield Label("Seconds to look")
                yield Input(str(self.first_seconds), type="integer", max_length=len(str(LONGEST)), id="seconds",
                            validators=[Integer(1, LONGEST)])
            with Vertical():
                yield Label("Type some words, or none, then press F5.", id="status")
                yield ProgressBar(id="progress", show_percentage=False, show_eta=False)
                with VerticalScroll(can_focus=False):
                    yield ItemGrid(id="thumbs", min_column_width=17)
        yield Footer()

    def tick(self) -> None:
        """Show the bar only while looking. It just moves, with no length, while the word list
        loads and once the time is up but the best grids are still being chosen."""
        bar = self.query_one(ProgressBar)
        bar.visible = self.job is not None
        if bar.visible:
            spent = time.monotonic() - self.began
            timed = self.app.ready and spent < self.seconds
            bar.update(total=self.seconds if timed else None, progress=spent)

    def engine_ready(self) -> None:
        if self.job is not None:  # F5 came first: its time starts now
            self.began = time.monotonic()
            self.say("Looking...")

    def time_to_look(self) -> int | None:
        """The seconds typed in, or None, having said so, if they will not do."""
        box = self.query_one("#seconds", Input)
        result = box.validate(box.value)
        if box.value and (result is None or result.is_valid):
            return int(box.value)
        self.notify(f"Seconds to look must be a whole number from 1 to {LONGEST}.", severity="warning")
        box.focus()
        return None

    async def action_find(self) -> None:
        if (seconds := self.time_to_look()) is None:
            return
        size = self.query_one("#size", Select).value
        words, problems = clean_words(self.query_one("#words", TextArea).text, size)
        if problems:
            self.notify("\n".join(problems), severity="warning")
            if not words:
                return
        self.action_cancel()
        self.job = None  # nothing more from the old search may arrive while the thumbs go
        self.grid_size, self.words = size, words
        await self.query_one("#thumbs").remove_children()
        self.look(seconds)

    def action_more(self) -> None:
        if self.job is None and self.query(Thumb) and (seconds := self.time_to_look()) is not None:
            self.look(seconds)

    def look(self, seconds: int) -> None:
        """Search for grids that differ from those already here, and add them at the end."""
        shown = [t.candidate.mask for t in self.query(Thumb)]
        self.settled, self.seed = len(shown), self.seed + 1
        self.seconds, self.began = seconds, time.monotonic()
        self.say("Looking..." if self.app.ready else "Loading the word list, then looking...")
        self.job = self.app.ask("search", self.on_search, size=self.grid_size, words=self.words, want=WANT,
                                seconds=seconds, seed=self.seed, shown=shown)

    def action_cancel(self) -> None:
        if self.job is not None:
            self.app.engine.cancel(self.job)

    def reached(self, thumb: Thumb) -> None:
        """A grid has the focus. If the search could still take it away, end the search."""
        if self.job is not None and thumb in list(self.query(Thumb))[self.settled:]:
            self.action_cancel()
            self.job = None
            self.say("Stopped looking, so these stay put. " + thumb.about() + " F6 finds more.")
        elif self.job is None:
            self.say(thumb.about())

    async def on_search(self, event: dict[str, Any]) -> None:
        if event["id"] != self.job:
            return  # from a search that was stopped or replaced
        if event["event"] == "grids":
            thumbs = [Thumb(Candidate.from_json(g), self.words) for g in event["grids"]]
            with self.app.batch_update():
                for old in list(self.query(Thumb))[self.settled:]:
                    await old.remove()
                await self.query_one("#thumbs").mount(*thumbs)
            if self.job is not None and len(self.query(Thumb)) > self.settled:  # none if the app is closing
                self.say(self.summary() + " Still looking...")
            return
        self.job = None
        if event["event"] == "error":
            self.say(event["message"])
        elif len(self.query(Thumb)) > self.settled:
            self.say(self.summary() + " Tab to one, Enter to use it. F6 finds more.")
        else:
            self.say("Stopped." if event["outcome"] == "cancelled" else
                     "No more found. F6 looks again." if self.settled else
                     "No grid found around these words.")

    def summary(self) -> str:
        new = list(self.query(Thumb))[self.settled:]
        full, all_words = sum(not t.missing for t in new), len(self.words)
        text = f"{len(new)} {'more ' if self.settled else ''}grid{'' if len(new) == 1 else 's'}"
        if not all_words:
            return text + "."
        if full:
            return text + (", all" if full == len(new) else f", {full}") + " with every word."
        return text + f". The best holds {max(len(t.candidate.placed) for t in new)} of your {all_words} words."

    def say(self, text: str) -> None:
        self.query_one("#status", Label).update(text)

    @on(Thumb.Picked)
    def picked(self, message: Thumb.Picked) -> None:
        if self.opening:
            return  # the second half of a double click
        self.opening = True
        self.action_cancel()
        self.app.push_screen(EditScreen(Puzzle.from_candidate(message.candidate)))


class GridView(Static, can_focus=True):
    """The puzzle in boxed cells, 4 columns by 2 rows each."""

    cursor: reactive[tuple[int, int]] = reactive((0, 0))
    direction: reactive[str] = reactive("across")

    BINDINGS = [
        Binding("up", "move(-1,0)", show=False), Binding("down", "move(1,0)", show=False),
        Binding("left", "move(0,-1)", show=False), Binding("right", "move(0,1)", show=False),
        Binding("tab", "turn", "Across/down"),
    ]

    class Moved(Message):
        pass

    def __init__(self, puzzle: Puzzle):
        super().__init__()
        self.puzzle = puzzle
        self.set_reactive(GridView.cursor, next(iter(puzzle.numbers)))

    @property
    def slot(self) -> Slot | None:
        return self.puzzle.slot_at(self.cursor, self.direction)

    def action_move(self, dr: int, dc: int) -> None:
        r, c = self.cursor
        n = self.puzzle.size
        while 0 <= (r := r + dr) < n and 0 <= (c := c + dc) < n:
            if self.puzzle.mask[r][c] != "#":
                self.cursor = (r, c)
                return

    def action_turn(self) -> None:
        self.direction = "down" if self.direction == "across" else "across"

    def on_click(self, event: Click) -> None:
        cell = (min(event.y // 2, self.puzzle.size - 1), min(event.x // 4, self.puzzle.size - 1))
        if self.puzzle.mask[cell[0]][cell[1]] == "#":
            return
        if cell == self.cursor:
            self.action_turn()
        self.cursor = cell

    def watch_cursor(self) -> None:
        self.redraw()
        r, c = self.cursor
        if isinstance(self.parent, VerticalScroll):
            self.parent.scroll_to_region(Region(c * 4, r * 2, 5, 3), animate=False)

    def watch_direction(self) -> None:
        self.redraw()

    def redraw(self) -> None:
        self.update(self.picture())
        self.post_message(self.Moved())

    def picture(self) -> Text:
        p, n = self.puzzle, self.puzzle.size
        letters, locked = p.letters(), p.locked_cells()
        current = set(p.cells[self.slot]) if self.slot else set()

        def black(r: int, c: int) -> bool:
            return not (0 <= r < n and 0 <= c < n) or p.mask[r][c] == "#"

        line = Style(color="#8a8578", bgcolor=WHITE)
        solid = Style(color=BLACK, bgcolor=BLACK)
        text = Text(no_wrap=True)
        for r in range(n + 1):
            for c in range(n + 1):  # the border above this row of cells
                touching = [black(r + dr, c + dc) for dr in (-1, 0) for dc in (-1, 0)]
                text.append("┼", solid if all(touching) else line)
                if c < n:
                    text.append("───", solid if black(r - 1, c) and black(r, c) else line)
            text.append("\n")
            if r == n:
                break
            for c in range(n + 1):
                text.append("│", solid if black(r, c - 1) and black(r, c) else line)
                if c == n:
                    break
                if black(r, c):
                    text.append("   ", solid)
                    continue
                cell = (r, c)
                back = (CURSOR if cell == self.cursor else CURRENT if cell in current
                        else LOCKED if cell in locked else WHITE)
                number = str(p.numbers.get(cell, "")).translate(SUPER)
                text.append(f"{number:<2}", Style(color=INK, bgcolor=back))
                text.append(letters.get(cell, " "),
                            Style(color=INK, bgcolor=back, bold=True, underline=cell in locked))
            text.append("\n")
        text.rstrip()
        return text


class EditScreen(Screen[None]):
    BINDINGS = [
        Binding("space", "lock", "Lock/unlock"),
        Binding("r", "refill", "Refill the rest"),
        Binding("x", "reject", "Reject this answer"),
        Binding("s", "save", "Save"),
        Binding("escape", "back", "Stop / back"),
    ]
    job: int | None = None
    trying: str | None = None  # the answer X has just rejected

    def __init__(self, puzzle: Puzzle):
        super().__init__()
        self.puzzle = puzzle

    def compose(self) -> ComposeResult:
        yield Label("Your words are locked. Lock what you like, then refill the rest.", id="status")
        with Horizontal():
            with VerticalScroll(id="board", can_focus=False):
                yield GridView(self.puzzle)
            with VerticalScroll(id="answers", can_focus=False):
                yield Static(id="list")
        yield Footer()

    def on_mount(self) -> None:
        self.query_one(GridView).focus()
        self.redraw()

    @on(GridView.Moved)
    def redraw_list(self) -> None:
        p, here = self.puzzle, self.query_one(GridView).slot
        text = Text()
        for direction in ("across", "down"):
            text.append(direction.capitalize() + "\n", "bold")
            slots = sorted((s for s in p.cells if s[0] == direction), key=p.slot_number.__getitem__)
            for s in slots:
                mark = "●" if s in p.locked else " "
                text.append(f"{p.slot_number[s]:>2} {mark} {p.answers[s]}\n", "reverse" if s == here else "")
        self.query_one("#list", Static).update(text)

    def redraw(self) -> None:
        self.query_one(GridView).redraw()

    def say(self, text: str) -> None:
        self.query_one("#status", Label).update(text)

    def action_lock(self) -> None:
        if self.job is None and (slot := self.query_one(GridView).slot):
            self.puzzle.toggle_lock(slot)
            self.redraw()

    def action_reject(self) -> None:
        slot = self.query_one(GridView).slot
        if self.job is not None or slot is None:
            return
        if slot in self.puzzle.locked:
            self.say("That answer is locked. Unlock it first.")
            return
        self.trying = self.puzzle.answers[slot]
        self.puzzle.reject(slot)
        self.action_refill()

    def action_refill(self) -> None:
        if self.job is None:
            self.say("Filling... Escape stops.")
            self.job = self.app.ask("fill", self.on_fill, **self.puzzle.refill_request())

    def on_fill(self, event: dict[str, Any]) -> None:
        self.job = None
        outcome = event.get("outcome")
        if outcome == "filled":
            changed = self.puzzle.take_fill(event["fill"])
            self.say(f"{changed} answers changed.")
        else:
            if self.trying:  # still in the grid, so not rejected after all
                self.puzzle.rejected.remove(self.trying)
            self.say({"infeasible": "Nothing else in the word list fits. Unlock something, or keep what you have.",
                      "cancelled": "Stopped. The grid is as it was.",
                      "not_proven": "Gave up. The grid is as it was."}.get(outcome) or event["message"])
        self.trying = None
        self.redraw()

    def action_back(self) -> None:
        if self.job is not None:
            self.app.engine.cancel(self.job)
        else:
            self.app.pop_screen()

    def action_save(self) -> None:
        try:
            paths = self.puzzle.save(self.app.out)
        except Exception as error:
            self.say(f"Could not save: {error}")
        else:
            self.say("Saved " + ", ".join(p.name for p in paths) + f" in {self.app.out}")


class SetterApp(App[None]):
    ready = False  # the engine has loaded its word list
    TITLE = "crosswordsmith setter (spike)"
    CSS = """
    #side { width: 30; padding: 0 1; }
    #words { height: 1fr; }
    #status { padding: 0 1; height: auto; }
    #progress { width: 100%; padding: 0 1; visibility: hidden; }
    #progress Bar { width: 1fr; }
    ItemGrid { height: auto; grid-gutter: 1 2; padding: 0 1; }
    Thumb { width: 17; height: 12; border: blank; }
    Thumb:focus { border: round $accent; }
    #board { width: 65; }
    GridView { width: 61; height: auto; margin: 0 1; }
    #answers { width: 1fr; }
    """

    def __init__(self, dictionary: Path, out: Path, seconds: int = SECONDS):
        super().__init__()
        self.engine, self.out, self.seconds = Engine(dictionary), out, seconds

    def on_mount(self) -> None:
        self.engine.start()
        self.choose = ChooseScreen(self.seconds)
        self.push_screen(self.choose)
        self.ask("stats", self.on_ready)  # answered once the word list is loaded

    def on_ready(self, event: dict[str, Any]) -> None:
        self.ready = True
        self.choose.engine_ready()

    def ask(self, op: str, callback: Any, **args: Any) -> int:
        """Send a request; the callback runs on the interface thread."""
        return self.engine.submit(op, lambda e: self.call_later(callback, e), **args)

    def on_unmount(self) -> None:
        self.engine.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dict", type=Path, default=HERE / "data" / "brit.txt")
    parser.add_argument("--out", type=Path, default=HERE / "saved")
    parser.add_argument("--seconds", type=int, default=SECONDS, help=f"how long to look for grids, 1 to {LONGEST}")
    args = parser.parse_args()
    if not 1 <= args.seconds <= LONGEST:
        parser.error(f"--seconds must be from 1 to {LONGEST}")
    SetterApp(args.dict, args.out, args.seconds).run()


if __name__ == "__main__":
    main()
