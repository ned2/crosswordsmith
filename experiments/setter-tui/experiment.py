"""Measure grid searches through the real server, as the app runs them.

uv run experiment.py LISTS OUT [size] [seconds]
LISTS holds wl(Count, Index, ['WORD', ...]). facts, one a line. OUT gets every grid
finally offered, in joint_check.py's format. Lists without A to Z words are skipped."""
import queue, re, statistics as st, sys, time
from collections import defaultdict
from app import SECONDS, WANT
from engine import HERE, Engine

lists = [(int(m[1]), m[2], re.findall(r"'([^']*)'", m[3]))
         for m in re.finditer(r"wl\((\d+), *(\d+), *\[(.*?)\]\)", open(sys.argv[1]).read())]
size = int(sys.argv[3]) if len(sys.argv) > 3 else 15
seconds = int(sys.argv[4]) if len(sys.argv) > 4 else SECONDS
engine = Engine(HERE / "data" / "brit.txt")
q = queue.Queue(); engine.submit("stats", q.put); q.get()
rows = defaultdict(list)
with open(sys.argv[2], "w") as out:
    for n, i, words in lists:
        if not all(re.fullmatch("[A-Z]+", w) for w in words):
            continue
        start, first, grids = time.perf_counter(), None, []
        engine.submit("search", q.put, size=size, words=words, want=WANT, seconds=seconds, seed=1, shown=[])
        while (e := q.get())["event"] == "grids":
            grids = e["grids"]; first = first or time.perf_counter() - start
        assert e["event"] == "done", e
        held = [len(g["placed"]) for g in grids]
        short = [sum(len(w["text"]) <= 4 for w in g["fill"]) for g in grids]
        rows[n].append((held.count(n), len(grids), max(held, default=0), first or 99, time.perf_counter() - start,
                        st.median(short or [0]), st.median(g["touching"] for g in grids) if grids else 0))
        for g, h in zip(grids, held):
            fill = " ".join(f"{w['dir']}:{w['row']}:{w['col']}:{w['text']}" for w in g["fill"])
            print(n, i, sep="/", end="|", file=out)
            print(h, "filled", g["score"], "/".join(g["mask"]), fill, sep="|", file=out)
print("words lists | full grid | 5+ full | full, median | offered, min | most held | first s, median (max) | all done s, max | short answers, median | touching, median")
for n, r in sorted(rows.items()):
    full, offered, best, first, done, short, touch = zip(*r)
    print(f"{n:5} {len(r):5} | {sum(f > 0 for f in full):9} | {sum(f > 4 for f in full):7} | {st.median(full):12} | {min(offered):12} | "
          f"{st.median(best)} ({min(best)}-{max(best)}) | {st.median(first):.2f} ({max(first):.2f}) | {max(done):.1f} | {st.median(short)} | {st.median(touch)}")
engine.close()
