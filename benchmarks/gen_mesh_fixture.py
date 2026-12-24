#!/usr/bin/env python3
"""Generate a hard-but-satisfiable short-word crossword mesh fixture (idea I4).

Unlike the abandoned full-width lattice (I3), this builds a witness layout from
SHORT interlocking words by simulating the solver's own placement rules, so the
result is satisfiable AND reachable by construction (with one exception, see
START below):

  * seed a word across: at (0,0) by default, or with START=any at a random
    cell, so that the layout can grow in every direction;
  * repeatedly attach a short perpendicular word crossing an already-placed
    word, accepting it only if it passes the solver's checks (no flush-parallel
    neighbours on newly filled cells; the cells immediately before/after the
    word are empty or off-grid). Crossing cells reuse the existing letter.

Every word is therefore added by a legal solver move, i.e. the build order is a
valid placement order and a full layout exists.

Difficulty is tuned by:
  * a SMALL alphabet K -> many repeated letters -> baseline explores many
    spurious crossings (a branchy search) while MRV stays guided;
  * SHUFFLING the output word order, so input order is not the witness order
    and baseline cannot just replay the build.

START=any matters because a word at (0,0) can only be extended down and right:
every witness then has a word starting in its top-left corner. A search that
assumes such a word (as arrange did until issue #5) solves all of those and
still misses other layouts.

The default start also skips one solver rule: a word may swallow a shorter one
running the same way (DFF inside CADFF). Such a witness is not a legal layout.
Several committed fixtures contain one; they are known to be solvable because
arrange solves them. The rule is only applied with START=any, so that the
committed fixtures stay reproducible.

Deterministic: the same arguments always yield the same words.

Usage:  gen_mesh_fixture.py G N K LMIN LMAX SEED OUTFILE [corner|any]
"""
import sys
import random


def build(G, N, K, lmin, lmax, seed, start='corner'):
    rng = random.Random(seed)
    alpha = [chr(ord('A') + i) for i in range(K)]
    grid = {}                      # (r, c) -> letter
    runs = set()                   # (cell, direction) for every placed word
    words = []                     # (cells, direction, string)
    seen = set()

    def ok(r, c):
        return 0 <= r < G and 0 <= c < G

    def attempt(cells, direction):
        """Return the word string if these cells form a legal placement, else None."""
        (r0, c0), (r1, c1) = cells[0], cells[-1]
        prev = (r0, c0 - 1) if direction == 'across' else (r0 - 1, c0)
        nxt = (r1, c1 + 1) if direction == 'across' else (r1 + 1, c1)
        if ok(*prev) and prev in grid:
            return None
        if ok(*nxt) and nxt in grid:
            return None
        letters, to_fill, crossings = [], [], 0
        for (r, c) in cells:
            if (r, c) in grid:                 # crossing: reuse, no adjacency check
                letters.append(grid[(r, c)])
                crossings += 1
            else:
                nbs = [(r - 1, c), (r + 1, c)] if direction == 'across' \
                    else [(r, c - 1), (r, c + 1)]
                if any(ok(nr, nc) and (nr, nc) in grid for (nr, nc) in nbs):
                    return None
                ll = rng.choice(alpha)
                letters.append(ll)
                to_fill.append((r, c, ll))
        # The run must not swallow a shorter word: the solver rejects that.
        if start == 'any' and any((cell, direction) in runs for cell in cells):
            return None
        return ''.join(letters), to_fill, crossings

    def commit(cells, direction, to_fill):
        for (r, c, ll) in to_fill:
            grid[(r, c)] = ll
        runs.update((cell, direction) for cell in cells)

    # Seed across. The default start draws nothing from rng, which keeps the
    # committed fixtures reproducible.
    seed_len = rng.randint(lmin, lmax)
    r0, c0 = (0, 0) if start == 'corner' \
        else (rng.randrange(G), rng.randrange(G - seed_len + 1))
    seed_cells = [(r0, c0 + i) for i in range(seed_len)]
    s, to_fill, _ = attempt(seed_cells, 'across')
    commit(seed_cells, 'across', to_fill)
    words.append((seed_cells, 'across', s))
    seen.add(s)

    attempts, max_attempts = 0, N * 4000
    while len(words) < N and attempts < max_attempts:
        attempts += 1
        pcells, pdir, _ = rng.choice(words)
        (cr, cc) = rng.choice(pcells)
        ndir = 'down' if pdir == 'across' else 'across'
        wl = rng.randint(lmin, lmax)
        p = rng.randrange(wl)                   # crossing offset within new word
        if ndir == 'across':
            cells = [(cr, cc - p + i) for i in range(wl)]
        else:
            cells = [(cr - p + i, cc) for i in range(wl)]
        if any(not ok(r, c) for (r, c) in cells):
            continue
        res = attempt(cells, ndir)
        if res is None:
            continue
        s, to_fill, crossings = res
        if crossings == 0 or s in seen:         # must actually cross; no dup answers
            continue
        # Avoid prefix pairs in the word set. The solver now rejects collinear
        # "word inside a word" placements itself (crossword.pl no_word_merge/3,
        # idea I5), so this is no longer needed for correctness; it is kept as a
        # cheap heuristic to keep the *witness* a clean, non-overlapping layout
        # (so the instance stays comfortably satisfiable) and to keep the
        # committed fixture reproducible from these exact arguments.
        if any(w.startswith(s) or s.startswith(w) for w in seen):
            continue
        commit(cells, ndir, to_fill)
        words.append((cells, ndir, s))
        seen.add(s)

    strings = [w[2] for w in words]
    rng.shuffle(strings)                        # break the witness order for baseline
    return strings, len(grid), words, grid


def witness_metrics(placements, grid):
    """Layout quality of the PLANTED witness (a known-achievable ceiling for a
    quality engine fed this word set): checked fraction, fraction of words >=half
    checked, fill density, aspect."""
    cover = {}
    for (cells, direction, _s) in placements:
        for (r, c) in cells:
            cover.setdefault((r, c), set()).add(direction)
    filled = len(grid)
    checked = sum(1 for dirs in cover.values() if len(dirs) >= 2)
    meet = 0
    for (cells, _d, _s) in placements:
        cc = sum(1 for rc in cells if len(cover.get(rc, ())) >= 2)
        if cc >= -(-len(cells) // 2):           # ceil(L/2)
            meet += 1
    rows = [r for (r, _c) in grid]
    cols = [c for (_r, c) in grid]
    h = max(rows) - min(rows) + 1
    w = max(cols) - min(cols) + 1
    return {
        "checked_fraction": round(checked / filled, 3) if filled else 0.0,
        "frac_words_meeting_min_half": round(meet / len(placements), 3) if placements else 0.0,
        "fill_density": round(filled / (h * w), 3) if h and w else 0.0,
        "aspect": round(max(h, w) / min(h, w), 2) if h and w else 0.0,
    }


def main():
    G, N, K, lmin, lmax, seed, outfile = (
        int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]),
        int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7])
    start = sys.argv[8] if len(sys.argv) > 8 else 'corner'
    if start not in ('corner', 'any'):
        sys.exit("START must be corner or any, not %r" % start)
    words, filled, placements, grid = build(G, N, K, lmin, lmax, seed, start)
    with open(outfile, 'w') as f:
        f.write("%% Synthetic mesh fixture: %d words, grid %dx%d, alphabet %d, "
                "lengths %d-%d, seed %d.\n" % (len(words), G, G, K, lmin, lmax, seed))
        f.write("%% Generated by benchmarks/gen_mesh_fixture.py "
                "%d %d %d %d %d %d%s (idea I4).\n"
                % (G, N, K, lmin, lmax, seed, '' if start == 'corner' else ' <out> any'))
        f.write("%% Short interlocking words read off a witness layout: "
                "satisfiable by construction,\n")
        f.write("%% hard for baseline (small alphabet + shuffled order), "
                "tractable for MRV.\n")
        f.write("clues([\n")
        f.write(",\n".join("       ['%s']" % w for w in words))  # no trailing comma
        f.write("\n      ]).\n")
    wm = witness_metrics(placements, grid)
    print("wrote %s: %d words, grid %d, %d cells filled, alphabet %d"
          % (outfile, len(words), G, filled, K))
    print("  witness ceiling: checked_fraction=%s frac_words>=half=%s "
          "fill_density=%s aspect=%s"
          % (wm["checked_fraction"], wm["frac_words_meeting_min_half"],
             wm["fill_density"], wm["aspect"]))


if __name__ == '__main__':
    main()
