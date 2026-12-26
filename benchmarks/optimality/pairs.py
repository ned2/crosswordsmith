"""The same question as cells.py, stated with word positions instead of grid cells.

Finished-grid legality is a condition on PAIRS of words, so no cell variables are needed:
  * an across and a down word cross on equal letters, or neither touches the other
    (they may meet corner to corner);
  * parallel words on neighbouring lines share at most one column, because two shared columns would
    be a filled 2x2 block, which no placing order allows. That column needs one word through both,
    and that word must not be placed after both of them.
The longest word is fixed across at (0, 0) and an N x N window floats around it.
"""
import argparse, json, math, time
from itertools import combinations
from ortools.sat.python import cp_model


class Pairs:
    def __init__(self, words, N, rects=True, reward=True, order=True):
        assert len(set(words)) == len(words) and all(1 < len(w) <= N for w in words)
        self.words, self.N = words, N
        n, R = len(words), range(len(words))
        m = self.m = cp_model.CpModel()
        L = [len(w) for w in words]
        lead = max(R, key=lambda i: L[i])
        self.down = down = [m.new_bool_var(f"down{i}") for i in R]
        # pos[0] = column, pos[1] = row of the first letter
        self.pos = pos = [[m.new_int_var(-(N - 1), N - 1, f"{'xy'[k]}{i}") for i in R] for k in (0, 1)]
        self.low = low = [m.new_int_var(-(N - 1), 0, f"low{k}") for k in (0, 1)]
        m.add(down[lead] == 0)
        m.add(pos[0][lead] == 0)
        m.add(pos[1][lead] == 0)
        for i in R:
            for k in (0, 1):
                m.add(pos[k][i] >= low[k])
                m.add(pos[k][i] <= low[k] + N - 1)
            m.add(pos[0][i] + L[i] <= low[0] + N).only_enforce_if(down[i].negated())
            m.add(pos[1][i] + L[i] <= low[1] + N).only_enforce_if(down[i])
        lit = {}

        def le(k, i, j, c):             # literal: pos[k][i] + c <= pos[k][j]
            if (k, i, j, c) not in lit:
                v = lit[k, i, j, c] = m.new_bool_var("")
                m.add(pos[k][i] + c <= pos[k][j]).only_enforce_if(v)
                m.add(pos[k][i] + c > pos[k][j]).only_enforce_if(v.negated())
            return lit[k, i, j, c]

        def conj(*ls):
            v = m.new_bool_var("")
            for l in ls:
                m.add_implication(v, l)
            return v

        self.opt = opt = {}             # (i across, j down) -> {(a, b): literal}
        for i in R:
            for j in R:
                if i == j:
                    continue
                opt[i, j] = {}
                for a, ch in enumerate(words[i]):
                    for b, ch2 in enumerate(words[j]):
                        if ch == ch2:
                            v = opt[i, j][a, b] = m.new_bool_var("")
                            m.add_implication(v, down[i].negated())
                            m.add_implication(v, down[j])
                            m.add(pos[0][j] == pos[0][i] + a).only_enforce_if(v)
                            m.add(pos[1][i] == pos[1][j] + b).only_enforce_if(v)
                corners = []
                for left in (True, False):
                    for top in (True, False):
                        # j's column just outside i, and i's row just outside j
                        px = [le(0, i, j, -1), le(0, j, i, 1)] if left else [le(0, i, j, L[i]), le(0, j, i, -L[i])]
                        py = [le(1, j, i, -1), le(1, i, j, 1)] if top else [le(1, j, i, L[j]), le(1, i, j, -L[j])]
                        corners.append(conj(*px, *py))
                m.add_bool_or([down[i], down[j].negated(), *opt[i, j].values(), *corners,
                               le(0, j, i, 2), le(0, i, j, L[i] + 1), le(1, i, j, 2), le(1, j, i, L[j] + 1)])
        self.cr = cr = {}
        for i, j in combinations(R, 2):
            vs = [*opt[i, j].values(), *opt[j, i].values()]
            v = m.new_bool_var(f"x{i}_{j}")
            m.add(sum(vs) == v)
            m.add_at_most_one(vs)
            cr[i, j] = cr[j, i] = v

        o = [m.new_int_var(0, n - 1, f"o{i}") for i in R]
        first = {}
        for i, j in combinations(R, 2):
            v = m.new_bool_var("")
            first[i, j], first[j, i] = v, v.negated()
            m.add(o[i] + 1 <= o[j]).only_enforce_if(v)
            m.add(o[j] + 1 <= o[i]).only_enforce_if(v.negated())
        root = [m.new_bool_var("") for i in R]
        m.add_exactly_one(root)
        for i in R:
            m.add(o[i] == 0).only_enforce_if(root[i])
            m.add_exactly_one([conj(cr[i, j], first[j, i]) for j in R if j != i] + [root[i]])

        for i, j in combinations(R, 2):     # parallel pairs
            for d in (0, 1):                # 0: both across; al = along the words, ac = the other axis
                al, ac = d, 1 - d
                near = [le(ac, i, j, -1), le(ac, j, i, -1)]     # at most one line apart
                cases = [le(al, i, j, L[i] + 1), le(al, j, i, L[j] + 1), le(ac, i, j, 2), le(ac, j, i, 2)]
                for s, t in ((i, j), (j, i)):
                    for line in (le(ac, s, t, 1), le(ac, t, s, 1)):
                        # corner to corner, then one shared column with a word through both
                        cases.append(conj(line, *near, le(al, s, t, L[s]), le(al, t, s, -L[s])))
                        w = conj(line, *near, le(al, s, t, L[s] - 1), le(al, t, s, 1 - L[s]))
                        thru = []
                        for y in R:
                            if y not in (i, j):
                                c = conj(cr[y, i], cr[y, j])
                                if order:
                                    m.add_bool_or(c.negated(), first[y, i], first[y, j])
                                thru.append(c)
                        m.add_bool_or([w.negated(), *thru])
                        cases.append(w)
                same = [down[i], down[j]] if d == 0 else [down[i].negated(), down[j].negated()]
                m.add_bool_or(same + cases)
        m.add(sum(cr[i, j] for i, j in combinations(R, 2)) >= n - 1)
        self.X = sum(cr[i, j] for i, j in combinations(R, 2))
        self.cuts = 0
        if rects:
            self.cell_cuts()
            self.rect_cuts()
        if reward:
            ks, terms = [], []
            for i in R:
                C = sum(cr[i, j] for j in R if j != i)
                k = m.new_int_var(0, (L[i] + 1) // 2, f"k{i}")
                m.add(k <= C)
                terms.append(5 * k + C)
            self.obj = m.new_int_var(0, sum(5 * ((l + 1) // 2) + l for l in L), "obj")
            m.add(self.obj == sum(terms))
            m.maximize(self.obj)

    def cell_cuts(self):
        """One crossing per cell. Two words crossing neighbouring cells of a third would fill a 2x2
        block unless one ends and the other starts there."""
        for i, w in enumerate(self.words):
            for d in (0, 1):
                at = [[] for _ in w]            # (first letter?, last letter?, literal)
                for j, u in enumerate(self.words):
                    if j != i:
                        for (a, b), v in (self.opt[i, j] if d == 0 else self.opt[j, i]).items():
                            p, q = (a, b) if d == 0 else (b, a)
                            at[p].append((q == 0, q == len(u) - 1, v))
                for x in at:
                    self.m.add_at_most_one(v for *_, v in x)
                for x, y in zip(at, at[1:]):
                    mid = lambda z: [v for f, l, v in z if not f and not l]
                    self.m.add_at_most_one(mid(x) + [v for *_, v in y])
                    self.m.add_at_most_one([v for *_, v in x] + mid(y))
                    self.m.add_at_most_one(v for f, l, v in x + y if not l)
                    self.m.add_at_most_one(v for f, l, v in x + y if not f)

    def rect_cuts(self):
        """Two across words can both cross two down words only if the letters line up in a
        rectangle at least two cells wide and high. Where they can't, at most 3 of the 4 cross.

        Regions: with X crossings the layout encloses X-n+1 regions. Going round a region takes at
        least 6 stretches of word, or 4 for a rectangle; each stretch borders two regions, counting
        the outside, which takes at least 4. So X <= 2n - 5 + (number of rectangles)."""
        n = len(self.words)
        rect = []
        gaps = {}                       # (i, j, l): i across, crossed by downs j and l
        for (i, j), oj in self.opt.items():
            for l in range(n):
                if l not in (i, j):
                    gaps[i, j, l] = {}
                    for (a, b) in oj:
                        for (a2, b2) in self.opt[i, l]:
                            if abs(a2 - a) >= 2:
                                gaps[i, j, l].setdefault(a2 - a, set()).add((b, b2))
        for i, k in combinations(range(n), 2):
            for j, l in combinations([x for x in range(n) if x not in (i, k)], 2):
                g, h = gaps[i, j, l], gaps[k, j, l]
                ok = any(b - b1 == b2 - b3 and abs(b - b1) >= 2
                         for dx in g.keys() & h.keys() for b, b2 in g[dx] for b1, b3 in h[dx])
                q = [sum(self.opt[s, t].values()) for s in (i, k) for t in (j, l)]
                if any(isinstance(e, int) for e in q):
                    continue
                if ok:
                    v = self.m.new_bool_var("")
                    rect.append(v)
                    self.m.add(sum(q) <= 3 + v)
                    for e in q:
                        self.m.add(e >= v)
                else:
                    self.m.add(sum(q) <= 3)
                    self.cuts += 1
        if n >= 4:
            self.m.add(self.X <= max(n - 1, 2 * n - 5 + sum(rect)) if not rect else self.X <= 2 * n - 5 + sum(rect))

    def placed(self, val):
        lx, ly = (val(v) for v in self.low)
        return [dict(word=w, r=val(self.pos[1][i]) - ly, c=val(self.pos[0][i]) - lx,
                     d="down" if val(self.down[i]) else "across") for i, w in enumerate(self.words)]


def solver(workers, limit, log=False, mem=8000):
    s = cp_model.CpSolver()
    s.parameters.num_workers = workers
    s.parameters.max_time_in_seconds = limit
    s.parameters.max_memory_in_mb = mem
    s.parameters.log_search_progress = log
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input", help="JSON from engine.pl words")
    ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--mem", type=int, default=8000, help="soft memory limit in MB")
    ap.add_argument("--no-rects", action="store_true")
    ap.add_argument("--at-least", type=int, help="only look for rewards of at least this")
    ap.add_argument("--crossings", type=int, help="only ask whether this many crossings are possible")
    ap.add_argument("--out", help="write the best layout here, for engine.pl check")
    ap.add_argument("--log", action="store_true")
    a = ap.parse_args()
    q = json.load(open(a.input))
    t = time.time()
    M = Pairs(q["words"], q["n"], rects=not a.no_rects, reward=not a.crossings)
    if a.crossings:
        M.m.add(M.X >= a.crossings)
    if a.at_least:
        M.m.add(M.obj >= a.at_least)
    s = solver(a.workers, a.time, a.log, a.mem)

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            print(f"  {time.time()-t:7.1f}s found {int(self.objective_value)} limit {int(self.best_objective_bound)}", flush=True)
    st = s.solve(M.m, CB())
    line = f"{q['name']} words={len(q['words'])} n={q['n']} default={q['default']} status={s.status_name(st)}"
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        line += f" best={int(s.objective_value)}"
        if a.out:
            json.dump([dict(n=q["n"], placed=M.placed(s.value))], open(a.out, "w"))
    if st != cp_model.INFEASIBLE:
        line += f" limit={math.floor(s.best_objective_bound + 1e-6)}"
    print(line, f"time={time.time()-t:.1f}s cuts={M.cuts} at_least={a.at_least} crossings={a.crossings}", flush=True)


if __name__ == "__main__":
    main()
