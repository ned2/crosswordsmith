"""SPIKE tests, against the real engine: uv run pytest -q"""

import json
import queue
import random
import subprocess
import time

import pytest
from textual.widgets import ProgressBar

from app import ChooseScreen, EditScreen, GridView, SetterApp, Thumb
from engine import HERE, Engine
from puzzle import Candidate, Puzzle, clean_words

DICT = HERE / "data" / "both.txt"
WORDS = ["CLASSICIST", "ANTIQUATES", "REMADE", "INSPIRED", "LADED"]
OPEN_9 = ["." * 9] * 9  # no black squares: far too hard to fill, so good for cancelling


@pytest.fixture(scope="module")
def known():
    return {line.split(";")[0].strip().upper() for line in open(DICT)}


@pytest.fixture(scope="module")
def engine():
    e = Engine(DICT)
    yield e
    e.close()


def search(words, **more):
    return dict(op="search", size=15, words=words, want=12, seconds=6, seed=1, shown=[]) | more


def last_grids(events):
    """What the last `grids` event of a search showed."""
    assert events[-1]["event"] == "done", events[-1]
    sets = [e["grids"] for e in events if e["event"] == "grids"]
    return [Candidate.from_json(g) for g in sets[-1]] if sets else []


def run(engine, op, **args):
    q = queue.Queue()
    engine.submit(op, q.put, **args)
    events = [q.get(timeout=60)]
    while events[-1]["event"] not in ("done", "error"):
        events.append(q.get(timeout=60))
    return events


@pytest.fixture(scope="module")
def grids(engine):
    return last_grids(run(engine, **search(WORDS)))


def check_filled(puzzle, known, extra=()):
    """Every slot answered, crossings agree, all answers known and different."""
    assert set(puzzle.answers) == set(puzzle.cells)
    seen = {}
    for slot, text in puzzle.answers.items():
        for cell, ch in zip(puzzle.cells[slot], text, strict=True):
            assert seen.setdefault(cell, ch) == ch
        assert text in known or text in extra
    assert len(set(puzzle.answers.values())) == len(puzzle.answers)
    for r, row in enumerate(puzzle.mask):
        for c, ch in enumerate(row):
            assert (ch == "#") == ((r, c) not in seen)


def test_every_grid_offered_is_properly_filled(grids, known):
    assert len(grids) == 12
    for g in grids:
        assert sorted(g.placed.values()) == sorted(WORDS)
        assert g.placed.items() <= g.fill.items()
        check_filled(Puzzle.from_candidate(g), known)


def test_words_not_in_the_dictionary_can_be_placed(engine, known):
    odd = ["ZEDLETCHERQ", "CLASSICIST"]
    assert odd[0] not in known
    found = last_grids(run(engine, **search(odd)))
    assert found and all(sorted(g.placed.values()) == sorted(odd) for g in found)
    for g in found:
        check_filled(Puzzle.from_candidate(g), known, extra=odd)


def differs(a, b):
    return sum(x != y for p, q in zip(a, b, strict=True) for x, y in zip(p, q, strict=True))


def test_grids_look_right_and_differ(grids):
    for i, g in enumerate(grids):
        assert [row[::-1] for row in g.mask[::-1]] == g.mask  # half-turn symmetry
        assert not any(g.mask[r][c:c + 2] == g.mask[r + 1][c:c + 2] == "##" for r in range(14) for c in range(14))
        assert g.touching <= 34
        assert all(differs(g.mask, other.mask) >= 12 for other in grids[:i])


def test_more_grids_are_new_ones(engine, grids):
    more = last_grids(run(engine, **search(WORDS, seed=2, shown=[g.mask for g in grids])))
    assert len(more) == 12
    assert all(differs(m.mask, g.mask) >= 12 for m in more for g in grids)


@pytest.mark.parametrize("size", [13, 15])
def test_no_words_at_all(engine, known, size):
    found = last_grids(run(engine, **search([], size=size)))
    assert len(found) == 12
    for g in found:
        assert len(g.mask) == size and not g.placed
        check_filled(Puzzle.from_candidate(g), known)


def test_too_many_words_leaves_some_out(engine, known):
    words = random.Random(5).sample([w for w in sorted(known) if w.isalpha() and 4 <= len(w) <= 12], 14)
    found = last_grids(run(engine, **search(words, seconds=6)))
    assert found and all(4 <= len(g.placed) <= 14 for g in found)


def test_the_first_grids_come_before_the_end(engine):
    q, start = queue.Queue(), time.perf_counter()
    engine.submit(callback=q.put, **search(WORDS))
    assert q.get(timeout=10)["event"] == "grids" and time.perf_counter() - start < 3
    while (e := q.get(timeout=20))["event"] != "done":
        pass
    assert time.perf_counter() - start < 8


def test_refill_keeps_locks_and_drops_rejected_words(engine, grids, known):
    p = Puzzle.from_candidate(grids[0])
    free = sorted(set(p.cells) - p.locked)
    p.toggle_lock(free[0])
    kept = {s: p.answers[s] for s in p.locked}
    for slot in free[1:4]:
        p.reject(slot)
        [done] = run(engine, "fill", **p.refill_request())
        assert done["outcome"] == "filled"
        p.take_fill(done["fill"])
        check_filled(p, known)
        assert kept.items() <= p.answers.items()
        assert not set(p.rejected) & set(p.answers.values())


def test_single_letters_can_be_locked(engine, grids):
    g = grids[0]
    p = Puzzle.from_candidate(g)
    request = p.refill_request() | {"letters": [{"row": r, "col": c, "letter": ch}
                                                for (r, c), ch in list(p.letters().items())[:20]]}
    [done] = run(engine, "fill", **request)
    before = p.letters()
    p.take_fill(done["fill"])
    assert all(p.letters()[x["row"], x["col"]] == x["letter"] for x in request["letters"])
    assert list(before)[:20] == [(x["row"], x["col"]) for x in request["letters"]]


def test_impossible_locks_are_reported(engine, grids):
    p = Puzzle.from_candidate(grids[0])
    request = p.refill_request()
    request["letters"] = [{"row": r, "col": c, "letter": "Q"} for r, c in p.cells[sorted(set(p.cells) - p.locked)[0]]]
    [done] = run(engine, "fill", **request)
    assert done["event"] == "error" or done["outcome"] == "infeasible"


def test_cancel_a_long_fill_and_carry_on(engine, grids):
    times = []
    for _ in range(8):
        q = queue.Queue()
        job = engine.submit("fill", q.put, mask=OPEN_9, words=[], letters=[], ban=[], seed=1)
        with pytest.raises(queue.Empty):
            q.get(timeout=1.0)
        start = time.perf_counter()
        engine.cancel(job)
        assert q.get(timeout=5)["outcome"] == "cancelled"
        times.append(time.perf_counter() - start)
        [done] = run(engine, "fill", **Puzzle.from_candidate(grids[0]).refill_request())
        assert done["outcome"] == "filled"
    print("cancel ms", [round(t * 1000) for t in times])
    assert max(times) < 1


def test_cancel_a_search(engine):
    run(engine, "stats")  # loaded: that is not part of a cancel
    times = []
    for wait_first in (0, 0.15, 1.5, 3):
        q = queue.Queue()
        job = engine.submit(callback=q.put, **search(WORDS + ["THEATRE", "COLOUR", "VIOLIN", "ORGANIST"], seconds=60))
        time.sleep(wait_first)
        start = time.perf_counter()
        engine.cancel(job)
        while (e := q.get(timeout=20))["event"] != "done":
            pass
        times.append(time.perf_counter() - start)
        assert e["outcome"] == "cancelled"
    print("cancel search ms", [round(t * 1000) for t in times])
    assert max(times) < 1


def test_early_cancels_leave_the_engine_working():
    for wait_first in (0.02, 0.05, 0.1, 0.15):  # each while a new engine runs its first search
        e, q = Engine(HERE / "data" / "brit.txt"), queue.Queue()
        run(e, "stats")
        job = e.submit(callback=q.put, **search(WORDS, seconds=60))
        time.sleep(wait_first)
        e.cancel(job)
        while (event := q.get(timeout=20))["event"] == "grids":
            pass
        assert event.get("outcome") == "cancelled", event
        assert len(last_grids(run(e, **search(WORDS, seconds=3)))) > 0
        e.close()


def test_bad_requests_get_an_error(engine):
    for bad in ({"size": 11}, {"words": "ADA"}, {"words": ["ada"]}, {"want": 0}, {"want": None}, {"seconds": "x"},
                {"seed": None}, {"shown": ["..."]}, {"shown": None}):
        assert run(engine, **search(["ADA"]) | bad)[-1]["event"] == "error", bad
    no_words = {k: v for k, v in search([]).items() if k != "words"}
    assert run(engine, **no_words)[-1]["event"] == "error"
    assert run(engine, "nonsense")[-1]["event"] == "error"
    assert run(engine, "fill", mask=["..."])[-1]["event"] == "error"
    good = dict(mask=["..."] * 3, words=[], letters=[], ban=[], seed=1)
    lower = [{"dir": "across", "row": 0, "col": 0, "text": "ada"}]
    for bad in ({"mask": "..."}, {"letters": None}, {"ban": "CAT"}, {"seed": None}, {"words": lower}):
        assert run(engine, "fill", **good | bad)[-1]["event"] == "error", bad
    no_seed = {k: v for k, v in good.items() if k != "seed"}
    assert run(engine, "fill", **no_seed)[-1]["event"] == "error"
    assert run(engine, "fill", **good)[-1]["outcome"] == "filled"


def test_engine_death_is_reported_and_it_restarts(known):
    e = Engine(HERE / "data" / "brit.txt", workers=1)
    q = queue.Queue()
    e.submit("fill", q.put, mask=OPEN_9, words=[], letters=[], ban=[], seed=1)
    e._proc.kill()
    assert q.get(timeout=10)["event"] == "error"
    assert run(e, "stats")[-1]["event"] == "done"
    e.close()


def test_clean_words():
    assert clean_words("Ørsted\nÆon Flux\nŁódź", 15) == (["ORSTED", "AEONFLUX", "LODZ"], [])
    assert clean_words("3D printer", 15)[0] == []
    words, problems = clean_words("Don't panic\ncafé, café\nab\n\n" + "x" * 16, 15)
    assert words == ["DONTPANIC", "CAFE"]
    assert len(problems) == 2


def test_save(grids, tmp_path, known):
    p = Puzzle.from_candidate(grids[0])
    layout, ipuz, exolve = p.save(tmp_path)
    assert {w["answer"] for w in json.loads(layout.read_text())["words"]} == set(p.answers.values())
    assert "exolve-begin" in exolve.read_text()
    assert json.loads(ipuz.read_text())["dimensions"] == {"width": 15, "height": 15}
    lint = subprocess.run([str(HERE.parents[1] / "crosswordsmith"), "lint", "--profile", "blocked-uk", str(layout)],
                          capture_output=True, text=True)
    assert json.loads(lint.stdout), lint.stderr
    assert p.save(tmp_path)[0].name == "puzzle-2.json"


async def wait(pilot, test, seconds=40):
    end = time.monotonic() + seconds
    while not test():
        assert time.monotonic() < end, "timed out"
        await pilot.pause(0.05)


async def test_the_whole_flow_in_the_app(tmp_path, known):
    app = SetterApp(DICT, tmp_path)
    async with app.run_test(size=(100, 40)) as pilot:
        app.screen.query_one("#words").text = "\n".join(WORDS)
        await pilot.press("f5")
        choose = app.screen
        await wait(pilot, lambda: choose.job is None and choose.query(Thumb))
        app.save_screenshot("choose.svg", str(HERE / "data"))
        before = [t.candidate.mask for t in choose.query(Thumb)]
        await pilot.press("f6")
        await wait(pilot, lambda: choose.job is None and len(choose.query(Thumb)) > len(before))
        masks = [t.candidate.mask for t in choose.query(Thumb)]
        assert masks[:len(before)] == before and len({tuple(m) for m in masks}) == len(masks)
        choose.query(Thumb).first().focus()
        await pilot.press("right", "enter")
        await wait(pilot, lambda: isinstance(app.screen, EditScreen))
        edit, view = app.screen, app.screen.query_one(GridView)
        p = edit.puzzle
        await pilot.pause()

        free = next(s for s in sorted(p.cells) if s not in p.locked and s[0] == "across")
        view.direction, view.cursor = "across", (free[1], free[2])
        await pilot.press("space")
        assert free in p.locked
        before, kept = dict(p.answers), {s: p.answers[s] for s in p.locked}
        await pilot.press("r")
        await wait(pilot, lambda: edit.job is None)
        assert p.answers != before and kept.items() <= p.answers.items()
        check_filled(p, known)

        await pilot.press("space", "x")
        await wait(pilot, lambda: edit.job is None)
        assert before[free] not in p.answers.values()
        app.save_screenshot("edit.svg", str(HERE / "data"))
        await pilot.press("s")
        assert len(list(tmp_path.iterdir())) == 3
        await pilot.press("escape")
        assert isinstance(app.screen, ChooseScreen)


async def test_reaching_a_grid_stops_the_search(tmp_path):
    app = SetterApp(DICT, tmp_path)
    async with app.run_test(size=(100, 40)) as pilot:
        choose = app.screen
        await pilot.press("f5")  # no words
        await wait(pilot, lambda: choose.query(Thumb))
        choose.query(Thumb).first().focus()
        await wait(pilot, lambda: choose.job is None, 2)
        thumbs = list(choose.query(Thumb))
        await pilot.pause(3)
        assert list(choose.query(Thumb)) == thumbs and app.focused is thumbs[0]
        # A new search while one is running shows only its own grids.
        choose.query_one("#words").text = "CLASSICIST"
        await pilot.press("f5")
        await pilot.pause(1)
        choose.query_one("#words").text = "ANTIQUATES"
        await pilot.press("f5")
        await wait(pilot, lambda: choose.job is None and choose.query(Thumb))
        assert all(set(t.candidate.placed.values()) == {"ANTIQUATES"} for t in choose.query(Thumb))


async def test_the_time_to_look_can_be_changed(tmp_path):
    app = SetterApp(DICT, tmp_path, seconds=30)
    async with app.run_test(size=(100, 40)) as pilot:
        choose, bar = app.screen, app.screen.query_one(ProgressBar)
        box = choose.query_one("#seconds")
        assert box.value == "30" and not bar.visible
        for bad in ("", "0", "601", "-"):
            box.value = bad
            await pilot.press("f5")
            assert choose.job is None and app.focused is box, bad
        await wait(pilot, lambda: app.ready)
        box.value = "3"
        start = time.monotonic()
        await pilot.press("f5")
        await wait(pilot, lambda: bar.visible and bar.total == 3 and 1 < bar.progress < 3, 5)
        await wait(pilot, lambda: choose.job is None)
        assert 2.5 < time.monotonic() - start < 20 and choose.query(Thumb)
        await wait(pilot, lambda: not bar.visible, 2)
        box.value = "60"  # F6 takes the new time too, and Escape ends it early
        await pilot.press("f6")
        await wait(pilot, lambda: bar.visible and bar.total == 60, 5)
        await pilot.press("escape")
        await wait(pilot, lambda: choose.job is None and not bar.visible, 5)


async def test_loading_the_word_list_does_not_use_up_the_bar(tmp_path, monkeypatch):
    held, on_ready = [], SetterApp.on_ready
    monkeypatch.setattr(SetterApp, "on_ready", lambda self, event: held.append(event))
    app = SetterApp(DICT, tmp_path)
    async with app.run_test(size=(100, 40)) as pilot:
        choose, bar = app.screen, app.screen.query_one(ProgressBar)
        await pilot.press("f5")
        await wait(pilot, lambda: bar.visible and held)
        await pilot.pause(1)
        assert bar.total is None  # moving, but not filling
        on_ready(app, held[0])
        choose.tick()
        assert bar.total == 6 and bar.progress < 1
        await wait(pilot, lambda: choose.job is None and choose.query(Thumb))


async def test_double_click_and_a_stopped_reject(tmp_path, monkeypatch):
    app = SetterApp(DICT, tmp_path)
    async with app.run_test(size=(100, 40)) as pilot:
        app.screen.query_one("#words").text = "\n".join(WORDS)
        await pilot.press("f5")
        await wait(pilot, lambda: app.screen.query(Thumb))
        await pilot.click(app.screen.query(Thumb).first(), times=2)
        await wait(pilot, lambda: isinstance(app.screen, EditScreen))
        await pilot.pause(0.3)
        assert sum(isinstance(s, EditScreen) for s in app.screen_stack) == 1
        edit, view = app.screen, app.screen.query_one(GridView)
        free = next(s for s in sorted(edit.puzzle.cells) if s not in edit.puzzle.locked)
        view.direction, view.cursor = free[0], (free[1], free[2])
        monkeypatch.setattr(edit.puzzle, "refill_request",
                            lambda: dict(mask=OPEN_9, words=[], letters=[], ban=[], seed=1))
        await pilot.press("x")
        await pilot.pause(1)
        assert edit.puzzle.rejected
        await pilot.press("escape")
        await wait(pilot, lambda: edit.job is None, 5)
        assert not edit.puzzle.rejected


async def test_a_small_terminal_scrolls_to_the_cursor(tmp_path, grids):
    app = SetterApp(DICT, tmp_path)
    async with app.run_test(size=(80, 24)) as pilot:
        await app.push_screen(EditScreen(Puzzle.from_candidate(grids[0])))
        view = app.screen.query_one(GridView)
        view.cursor = max(c for cells in view.puzzle.cells.values() for c in cells)
        await pilot.pause(0.2)
        board = app.screen.query_one("#board")
        assert board.scroll_offset.y > 0
        assert board.scroll_offset.y + board.size.height >= view.cursor[0] * 2 + 2


async def test_escape_stops_a_long_fill_and_leaves_the_grid_alone(tmp_path, monkeypatch):
    app = SetterApp(DICT, tmp_path)
    async with app.run_test(size=(80, 24)) as pilot:
        p = Puzzle(["..."] * 3, {}, {("across", 0, 0): "BIT", ("across", 1, 0): "ICE", ("across", 2, 0): "TEN",
                                     ("down", 0, 0): "BIT", ("down", 0, 1): "ICE", ("down", 0, 2): "TEN"})
        before = dict(p.answers)
        monkeypatch.setattr(p, "refill_request", lambda: dict(mask=OPEN_9, words=[], letters=[], ban=[], seed=1))
        await app.push_screen(EditScreen(p))
        await pilot.press("r")
        await wait(pilot, lambda: app.screen.job is not None)
        await pilot.pause(3)
        await pilot.press("right")  # the interface still answers
        assert app.screen.query_one(GridView).cursor == (0, 1)
        await pilot.press("escape")
        await wait(pilot, lambda: app.screen.job is None, 2)
        assert p.answers == before
        await pilot.press("escape")
        assert isinstance(app.screen, ChooseScreen)
