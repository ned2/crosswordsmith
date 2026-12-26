"""Prove a limit by cases: fix which words go down, and show no case reaches the target reward.

  split.py in_X.json --target T [--procs 8] [--time SECONDS_PER_CASE] [--sample K] [--budget SECONDS]
Every case infeasible proves the best reward is at most T-1. A case that finds a layout prints it.
The longest word is always across (flipping a square grid), so n words give 2^(n-1) cases.
"""
import argparse, json, random, time
from multiprocessing import Pool
from ortools.sat.python import cp_model
from pairs import Pairs, solver

M = None


def init(words, N, target, limit):
    global M, W, LIMIT
    W, LIMIT = words, limit
    M = Pairs(words, N)
    M.m.add(M.obj >= target)
    M.m.clear_objective()


def run(case):
    m = M.m.clone()
    for v, d in zip(M.down, case):
        m.add(v == d)
    s = solver(1, LIMIT)
    t = time.time()
    st = s.solve(m)
    P = M.placed(s.value) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    return case, s.status_name(st), time.time() - t, P


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input"); ap.add_argument("--target", type=int, required=True)
    ap.add_argument("--procs", type=int, default=8); ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--sample", type=int); ap.add_argument("--budget", type=float, default=1e9)
    ap.add_argument("--out"); a = ap.parse_args()
    q = json.load(open(a.input)); W = q["words"]; n = len(W)
    lead = max(range(n), key=lambda i: len(W[i]))
    cases = [c for c in ([(b >> i) & 1 for i in range(n)] for b in range(2 ** n)) if c[lead] == 0]
    total = len(cases)
    random.Random(7).shuffle(cases)
    cases = cases[:a.sample]
    t, tally, cpu, slow, found = time.time(), {}, 0, 0, None
    with Pool(a.procs, init, (W, q["n"], a.target, a.time)) as pool:
        for k, (case, st, dt, P) in enumerate(pool.imap_unordered(run, cases), 1):
            tally[st] = tally.get(st, 0) + 1; cpu += dt; slow = max(slow, dt)
            if P:
                found = P; print("FOUND a layout reaching", a.target, flush=True); break
            if k % 200 == 0:
                print(f"  {time.time()-t:.0f}s {k}/{len(cases)} {tally} cpu {cpu:.0f}s slowest {slow:.0f}s", flush=True)
            if time.time() - t > a.budget: break
        pool.terminate()
    if found and a.out:
        json.dump([dict(n=q["n"], placed=found)], open(a.out, "w"))
    done = sum(tally.values())
    proved = tally == {"INFEASIBLE": total}
    print(f"{q['name']} target={a.target} cases={done}/{total} {tally} time={time.time()-t:.0f}s cpu={cpu:.0f}s "
          f"slowest={slow:.0f}s " + (f"PROVED limit={a.target-1}" if proved else "not a proof"), flush=True)


if __name__ == "__main__":
    main()
