"""Layout counts from the model against tests/layout_search.plt; engine defaults against the model."""
import json, re, sys, time
from ortools.sat.python import cp_model
from cells import Layout, solver
repo, mode = sys.argv[1], sys.argv[2]
if mode == "counts":
    src = open(repo + "/tests/layout_search.plt").read()
    dump = []
    for n, ws, want in re.findall(r"^ls_count\((\d+), \[(.*?)\], (\d+)\)\.", src, re.M):
        n, ws, want, t = int(n), re.findall(r"'(\w+)'", ws), int(want), time.time()
        M = Layout(ws, n, pack=False, mirror=False, reward=False)
        got = 0
        while True:
            s = solver(8, 600)
            st = s.solve(M.m)
            if st != cp_model.FEASIBLE and st != cp_model.OPTIMAL: break
            got += 1
            dump.append(dict(n=n, placed=M.placed(s.boolean_value)))
            M.m.add_bool_or([v.negated() for v in M.p.values() if s.boolean_value(v)])
        print("OK  " if (got, st) == (want, cp_model.INFEASIBLE) else "DIFF", n, ws, "model", got, "test", want, s.status_name(st), f"{time.time()-t:.1f}s", flush=True)
    json.dump(dump, open("counts.json", "w"))
else:       # fix the engine's layout, solve, compare rewards
    for f in sys.argv[3:]:
        q = json.load(open(f))
        M = Layout(q["words"], q["n"], pack=False, mirror=False)
        for x in q["placed"]:
            M.m.add(M.p[q["words"].index(x["word"]), x["r"], x["c"], int(x["d"] == "down")] == 1)
        s = solver(8, 60); st = s.solve(M.m)
        r = int(s.objective_value) if st == cp_model.OPTIMAL else None
        print("OK  " if r == q["default"] else "DIFF", q["name"], "engine", q["default"], "model", r, s.status_name(st), flush=True)
