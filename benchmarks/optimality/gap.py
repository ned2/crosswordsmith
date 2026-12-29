"""gap.py: how close the default and seeded layouts get to the proven best, on many short lists.

  gap.py draw SEED COUNT WORDS:SIZE > lists.json    random words of 4-10 letters from enable1.txt
  gap.py run lists.json FROM TO [--time S] [--jobs J] [--out results.json]

FROM TO is the range of --seed values. Each list gets S seconds on one solver thread, J lists at a time.
The engine checks every layout the solver finds. Lists without a proof are counted but left out of the
averages.
"""
import argparse, json, math, pathlib, random, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
here = pathlib.Path(__file__).resolve().parent
repo = here.parents[1]


def draw(seed, count, spec):
    n, size = map(int, spec.split(":"))
    ws = [w.strip().upper() for w in open(repo / "fixtures/dict/enable1.txt")]
    ws = [w for w in ws if w.isalpha() and 4 <= len(w) <= min(10, size)]
    rng = random.Random(seed)
    return [dict(name=f"s{seed}_{n}x{size}_{i}", n=size, words=rng.sample(ws, n)) for i in range(count)]


def solve(job):
    q, limit = job
    from ortools.sat.python import cp_model
    from pairs import Pairs, solver
    m = Pairs(q["words"], q["n"])
    s = solver(1, limit, mem=1500)
    st = s.solve(m.m)
    if st == cp_model.INFEASIBLE:
        return dict(status="INFEASIBLE")
    r = dict(status=s.status_name(st), limit=math.floor(s.best_objective_bound + 1e-6), time=round(s.wall_time, 1))
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        r |= dict(best=int(s.objective_value), placed=m.placed(s.value))
    return r


def engine(args, data):
    p = subprocess.run(["swipl", here / "engine.pl", args[0], repo, *map(str, args[1:])],
                       input=json.dumps(data), capture_output=True, text=True)
    if p.returncode or p.stderr:
        sys.exit(p.stderr or f"engine.pl failed: {p.returncode}")
    return p.stdout.splitlines()


def part(job):
    qs, a, b = job
    return [json.loads(l) for l in engine(["gap", a, b], qs)]


def main():
    if sys.argv[1] == "draw":
        print(json.dumps(draw(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])))
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("run"), ap.add_argument("lists"), ap.add_argument("a", type=int), ap.add_argument("b", type=int)
    ap.add_argument("--time", type=float, default=60)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--out")
    o = ap.parse_args()
    qs = json.load(open(o.lists))
    with ProcessPoolExecutor(o.jobs) as ex:
        es = [e for es in ex.map(part, [(qs[i:i + 5], o.a, o.b) for i in range(0, len(qs), 5)]) for e in es]
        ss = list(ex.map(solve, [(q, o.time) for q in qs]))
    found = [(q, s) for q, s in zip(qs, ss) if "best" in s]
    for (q, s), said in zip(found, engine(["check"], [dict(n=q["n"], placed=s["placed"]) for q, s in found]), strict=True):
        assert said == f"ok {s['best']}", (q["name"], s["best"], said)
    rows = [dict(q, **{k: v for k, v in e.items() if k != "name"}, **s) for q, e, s in zip(qs, es, ss, strict=True)]
    if o.out:
        json.dump(rows, open(o.out, "w"))
    for r in rows:
        assert max(r["default"], *r["seeds"]) <= r.get("limit", -1), r["name"]
    ok = [r for r in rows if r["status"] == "OPTIMAL"]
    print(f"{len(rows)} lists: {len(ok)} proven, {sum(r['status'] == 'INFEASIBLE' for r in rows)} without a layout,"
          f" slowest proof {max(r['time'] for r in ok)} s")
    k = len(ok)
    pct = lambda x: f"{100 * x / k:.1f}%"
    seeds = [[max(s, 0) / r["best"] for s in r["seeds"]] for r in ok]
    print(f"default: best on {sum(r['default'] == r['best'] for r in ok)} of {k}, average"
          f" {pct(sum(max(r['default'], 0) / r['best'] for r in ok))}, lowest {min(r['default'] / r['best'] for r in ok):.1%}")
    print(f"one seed: best on {pct(sum(sum(x == 1 for x in s) / len(s) for s in seeds))} of requests, average"
          f" {pct(sum(sum(s) / len(s) for s in seeds))}")
    for t in (4, 10, len(seeds[0])):
        if t <= len(seeds[0]):
            print(f"best of the first {t} seeds: best on {sum(max(s[:t]) == 1 for s in seeds)} of {k}, average"
                  f" {pct(sum(max(s[:t]) for s in seeds))}")
    gaps = {}
    for r in ok:
        gaps[r["best"] - r["default"]] = gaps.get(r["best"] - r["default"], 0) + 1
    print("reward missed by the default -> lists:", dict(sorted(gaps.items())))


if __name__ == "__main__":
    main()
