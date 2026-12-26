"""Best possible `arrange` reward for a word list, as a CP-SAT model (offline yardstick only).

A layout is legal exactly when the finished grid is clean and some placing order exists:
  * every word is placed once; crossing letters agree; the cells just before and after a word are
    empty; two neighbouring filled cells always have one word through both;
  * every word but the first crosses an earlier one, and a word crossed at two neighbouring cells
    is not placed after both of those crossing words (core.pl adj_is_free/4).
Reward per word: 5*min(crossed cells, ceil(L/2)) + crossed cells (arrange.pl word_reward/5).
"""
import argparse, json, math, sys, time
from itertools import combinations
from ortools.sat.python import cp_model

ACROSS, DOWN = 0, 1


def cells(L, r, c, d):
    return [(r, c + i) if d == ACROSS else (r + i, c) for i in range(L)]


class Layout:
    def __init__(self, words, N, order=True, pack=True, mirror=True, reward=True, square=True):
        assert len(set(words)) == len(words)
        self.words, self.N = words, N
        m = self.m = cp_model.CpModel()
        n = len(words)
        grid = [(r, c) for r in range(N) for c in range(N)]
        self.p = p = {}
        cov = [{(i, x): [] for i in range(n) for x in grid} for _ in (0, 1)]
        let = [{x: {} for x in grid} for _ in (0, 1)]
        fill = [{x: [] for x in grid} for _ in (0, 1)]
        before = [{x: [] for x in grid} for _ in (0, 1)]   # word starts just after x
        after = [{x: [] for x in grid} for _ in (0, 1)]    # word ends just before x
        both = [{x: [] for x in grid} for _ in (0, 1)]     # word covers x and the next cell
        for i, w in enumerate(words):
            L = len(w)
            for d in (ACROSS, DOWN):
                for r in range(N if d == ACROSS else N - L + 1):
                    for c in range(N - L + 1 if d == ACROSS else N):
                        v = p[i, r, c, d] = m.new_bool_var(f"p{i}_{r}_{c}_{d}")
                        cs = cells(L, r, c, d)
                        for x, ch in zip(cs, w):
                            cov[d][i, x].append(v)
                            fill[d][x].append(v)
                            let[d][x].setdefault(ch, []).append(v)
                        for x in cs[:-1]:
                            both[d][x].append(v)
                        dr, dc = (0, 1) if d == ACROSS else (1, 0)
                        b, a = (r - dr, c - dc), (cs[-1][0] + dr, cs[-1][1] + dc)
                        if b in fill[d]: before[d][b].append(v)
                        if a in fill[d]: after[d][a].append(v)
        for i in range(n):
            m.add_exactly_one(v for (j, *_), v in p.items() if j == i)
        F = [{x: m.new_bool_var(f"f{d}_{x}") for x in grid} for d in (0, 1)]
        self.F = F
        for d in (0, 1):
            for x in grid:
                m.add(sum(fill[d][x]) == F[d][x])
                for side in (before, after):
                    if side[d][x]:
                        m.add_at_most_one(side[d][x] + [F[d][x]])
                        m.add_at_most_one(side[d][x] + [F[1 - d][x]])
                r, c = x
                y = (r, c + 1) if d == ACROSS else (r + 1, c)
                if y in F[d]:       # neighbours filled by perpendicular words need a word through both
                    m.add(F[1 - d][x] + F[1 - d][y] <= 1 + sum(both[d][x]))
                for ch, vs in let[d][x].items():
                    other = [v for k, us in let[1 - d][x].items() if k != ch for v in us]
                    if other:
                        m.add(sum(vs) + sum(other) <= 1)

        # crossings, by pair of words and cell: z[i,j,x] = i across and j down meet at x
        self.z = z = {}
        self.cross = cross = {}
        at = {x: [] for x in grid}
        byword = {(i, d, x): [] for i in range(n) for d in (0, 1) for x in grid}
        for i, j in combinations(range(n), 2):
            if not set(words[i]) & set(words[j]):
                continue
            both_ways = []
            for a, b in ((i, j), (j, i)):
                for x in grid:
                    if any(ch in words[b] for ch in words[a]) and cov[0][a, x] and cov[1][b, x]:
                        v = z[a, b, x] = m.new_bool_var("")
                        both_ways.append(v)
                        at[x].append(v)
                        byword[a, 0, x].append(v)
                        byword[b, 1, x].append(v)
            cross[i, j] = m.new_bool_var(f"x{i}_{j}")
            m.add(sum(both_ways) == cross[i, j])
        for (i, d, x), vs in byword.items():
            if vs:
                m.add(sum(vs) <= sum(cov[d][i, x]))
        self.X = {}
        for x in grid:
            X = self.X[x] = m.new_bool_var(f"X{x}")
            m.add(sum(at[x]) == X)
            m.add(X >= F[0][x] + F[1][x] - 1)
        cr = lambda i, j: cross.get((min(i, j), max(i, j)))
        nb = {i: [j for j in range(n) if j != i and cr(i, j) is not None] for i in range(n)}
        self.down = down = [m.new_bool_var(f"down{i}") for i in range(n)]
        for i in range(n):
            m.add(sum(v for (j, r, c, d), v in p.items() if j == i and d == DOWN) == down[i])
        for (i, j), v in cross.items():
            m.add(down[i] + down[j] == 1).only_enforce_if(v)
        if square:                      # implied by the order rule
            for r in range(N - 1):
                for c in range(N - 1):
                    q = [(r, c), (r + 1, c), (r, c + 1), (r + 1, c + 1)]
                    m.add(sum(F[0][x] + F[1][x] - self.X[x] for x in q) <= 3)
        # Connected, with an order. o[i] is the place of word i in the order.
        if n > 1:
            o = [m.new_int_var(0, n - 1, f"o{i}") for i in range(n)]
            first = {}                  # first[i,j]: i placed before j
            for i, j in cross:
                v = m.new_bool_var("")
                first[i, j], first[j, i] = v, v.negated()
                m.add(o[i] + 1 <= o[j]).only_enforce_if(v)
                m.add(o[j] + 1 <= o[i]).only_enforce_if(v.negated())
            root = [m.new_bool_var(f"root{i}") for i in range(n)]
            m.add_exactly_one(root)
            for i in range(n):
                m.add(o[i] == 0).only_enforce_if(root[i])
                m.add(o[i] >= 1).only_enforce_if(root[i].negated())
                par = []
                for j in nb[i]:
                    v = m.new_bool_var("")
                    par.append(v)
                    m.add_implication(v, cr(i, j))
                    m.add_implication(v, first[j, i])
                m.add_exactly_one(par + [root[i]])
            m.add(sum(cross.values()) >= n - 1)
            if order:
                a1 = {x: m.new_bool_var("") for x in grid}      # at crossing x, across came first
                for (a, b, x), v in z.items():
                    m.add_bool_or(v.negated(), a1[x].negated(), first[a, b])
                    m.add_bool_or(v.negated(), a1[x], first[b, a])
                for (r, c) in grid:
                    x = (r, c)
                    if c + 1 < N:
                        y = (r, c + 1)
                        m.add_bool_or(self.X[x].negated(), self.X[y].negated(), a1[x], a1[y])
                    if r + 1 < N:
                        y = (r + 1, c)
                        m.add_bool_or(self.X[x].negated(), self.X[y].negated(),
                                      a1[x].negated(), a1[y].negated())
        if pack:                        # against the top and left edges
            m.add_bool_or([F[d][0, c] for c in range(N) for d in (0, 1)])
            m.add_bool_or([F[d][r, 0] for r in range(N) for d in (0, 1)])
        if mirror:                      # the grid is square, so flip until the longest word is across
            m.add(down[max(range(n), key=lambda i: len(words[i]))] == 0)
        if reward:
            terms = []
            for i, w in enumerate(words):
                T = (len(w) + 1) // 2
                C = sum(cr(i, j) for j in nb[i])
                k = m.new_int_var(0, T, f"k{i}")
                m.add(k <= C)
                terms.append(5 * k + C)
            self.obj = m.new_int_var(0, sum(5 * ((len(w) + 1) // 2) + len(w) for w in words), "obj")
            m.add(self.obj == sum(terms))
            m.maximize(self.obj)

    def placed(self, val):
        return [dict(word=self.words[i], r=r, c=c, d=("across", "down")[d])
                for (i, r, c, d), v in self.p.items() if val(v)]


def solver(workers, limit, log=False):
    s = cp_model.CpSolver()
    s.parameters.num_workers = workers
    s.parameters.max_time_in_seconds = limit
    s.parameters.log_search_progress = log
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input", help="JSON from engine.pl words")
    ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--no-order", action="store_true", help="drop the placing-order rule (still a valid limit)")
    ap.add_argument("--hint", help="JSON file with a known layout in .placed")
    ap.add_argument("--out", help="write the best layout here, for engine.pl check")
    ap.add_argument("--log", action="store_true")
    a = ap.parse_args()
    q = json.load(open(a.input))
    M = Layout(q["words"], q["n"], order=not a.no_order)
    if a.hint:
        h = json.load(open(a.hint))["placed"]
        lw = max(q["words"], key=len)
        if next(x["d"] for x in h if x["word"] == lw) == "down":
            h = [dict(word=x["word"], r=x["c"], c=x["r"], d="across" if x["d"] == "down" else "down") for x in h]
        on = {(q["words"].index(x["word"]), x["r"], x["c"], int(x["d"] == "down")) for x in h}
        for k, v in M.p.items():
            M.m.add_hint(v, k in on)
    s = solver(a.workers, a.time, a.log)
    t = time.time()

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            print(f"  {time.time()-t:7.1f}s found {int(self.objective_value)} limit {int(self.best_objective_bound)}", flush=True)
    st = s.solve(M.m, CB())
    name = s.status_name(st)
    line = f"{q['name']} words={len(q['words'])} n={q['n']} default={q['default']} status={name}"
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        line += f" best={int(s.objective_value)}"
        if a.out:
            json.dump([dict(n=q["n"], placed=M.placed(s.boolean_value))], open(a.out, "w"))
    print(line, f"limit={math.floor(s.best_objective_bound + 1e-6)} time={time.time()-t:.1f}s"
          f" order={not a.no_order} hint={bool(a.hint)}", flush=True)


if __name__ == "__main__":
    main()
