"""Check joint_run.pl's output without sharing any code with it.
python3 joint_check.py LISTS OUT [size] [touch limit]   (limit 0: do not check looks)"""
import re, sys, unicodedata, statistics as st
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).parent
SLOTS = {15: (26, 34), 13: (20, 28)}


def read_lists(path):
    return {(int(n), int(i)): re.findall(r"'?([A-Z]+)'?", ws)
            for n, i, ws in re.findall(r"^wl\((\d+),(\d+),\[(.*?)\]\)", Path(path).read_text(), re.M)}


def fold(word):  # NÉE is in the word list, NEE goes in the grid
    return "".join(c for c in unicodedata.normalize("NFKD", word.upper()) if "A" <= c <= "Z")


def slots(rows):
    out = []
    for d, lines in (("across", rows), ("down", ["".join(c) for c in zip(*rows)])):
        for i, line in enumerate(lines):
            for m in re.finditer(r"\.{2,}", line):
                r, c = (i, m.start()) if d == "across" else (m.start(), i)
                out.append((d, r, c, len(m[0])))
    return out


def cells_of(slot):
    d, r, c, n = slot
    return [(r, c + k) if d == "across" else (r + k, c) for k in range(n)]


def looks(rows):
    n = len(rows); black = {(r, c) for r in range(n) for c in range(n) if rows[r][c] == "#"}
    touch = sum(((r, c + 1) in black) + ((r + 1, c) in black) for r, c in black)
    solid = sum({(r, c + 1), (r + 1, c), (r + 1, c + 1)} <= black for r, c in black)
    return touch, solid


def faults(rows, fill, held, wanted, dictionary, limit):
    n = len(rows); sl = slots(rows); bad = []
    white = {(r, c) for r in range(n) for c in range(n) if rows[r][c] == "."}
    if any(len(r) != n for r in rows): bad.append("not square")
    if any(rows[r][c] != rows[-1 - r][-1 - c] for r in range(n) for c in range(n)): bad.append("not symmetric")
    if min(s[3] for s in sl) < 3: bad.append("short slot")
    if not SLOTS[n][0] <= len(sl) <= SLOTS[n][1]: bad.append("slot count")
    todo, seen = [min(white)], {min(white)}
    while todo:
        r, c = todo.pop()
        for q in ((r + 1, c), (r - 1, c), (r, c + 1), (r, c - 1)):
            if q in white and q not in seen: seen.add(q); todo.append(q)
    if seen != white: bad.append("split")
    used = defaultdict(int)
    for s in sl:
        for p in cells_of(s): used[p] += 1
    for s in sl:
        x = [used[p] == 2 for p in cells_of(s)]
        if 2 * sum(x) < s[3]: bad.append("under half checked")
        if any(not a and not b and not c for a, b, c in zip(x, x[1:], x[2:])): bad.append("three unchecked in a row")
    letters, answers = {}, []
    for d, r, c, t in fill:
        answers.append(t)
        if (d, r, c, len(t)) not in sl: bad.append(f"{t} is not in a slot")
        for p, ch in zip(cells_of((d, r, c, len(t))), t):
            if letters.setdefault(p, ch) != ch: bad.append(f"clash at {p}")
    if len(answers) != len(sl): bad.append("unfilled slot")
    if len(set(answers)) != len(answers): bad.append("answer used twice")
    if any(a not in dictionary and a not in wanted for a in answers): bad.append("not a word")
    if len(set(wanted) & set(answers)) < held: bad.append("holds fewer than it says")
    t, solid = looks(rows)
    if limit and (t > limit or solid): bad.append(f"looks: {t} touching, {solid} solid")
    return bad


def load(out):
    by = defaultdict(list)
    for line in Path(out).read_text().splitlines():
        key, held, _, score, mask, fill = line.split("|")
        words = [(d, int(r), int(c), t) for d, r, c, t in (w.split(":") for w in fill.split())]
        by[tuple(map(int, key.split("/")))].append((int(held), int(score), mask.split("/"), words))
    return by


if __name__ == "__main__":
    lists, by = read_lists(sys.argv[1]), load(sys.argv[2])
    limit = int(sys.argv[4]) if len(sys.argv) > 4 else 34
    dictionary = {fold(w) for w in (HERE / "data/brit.txt").read_text().split()}
    wrong = 0
    for key, grids in by.items():
        for held, score, rows, fill in grids:
            if b := faults(rows, fill, held, lists[key], dictionary, limit):
                wrong += 1
                if wrong < 6: print("WRONG", key, b)
    print(f"{sum(map(len, by.values()))} grids checked, {wrong} wrong")
    for k in sorted({k for k, _ in lists}):
        ks = [x for x in lists if x[0] == k]
        full = [sum(g[0] == k for g in by[x]) for x in ks]
        held = [max((g[0] for g in by[x]), default=0) for x in ks]
        one = [sum(g[0] >= k - 1 for g in by[x]) for x in ks]
        tops = [by[x][0] for x in ks if by[x]]
        print(f"{k} words, {len(ks)} lists: a full grid {sum(f > 0 for f in full)}, 5 or more {sum(f >= 5 for f in full)}, median {st.median(full)}"
              f" | all or all but one {sum(o > 0 for o in one)} | most held {sorted(held)}"
              f" | best grid: touching {st.median(looks(t[2])[0] for t in tops)}, score {st.median(t[1] for t in tops)}")
