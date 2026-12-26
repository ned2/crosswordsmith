"""Is every engine layout allowed by pairs.py, with the same reward? (A model that is too strict
   would give limits that are too low.)  validate_fixed.py REPO SAMPLE in_X.json..."""
import json, os, random, subprocess, sys, time
from ortools.sat.python import cp_model
from pairs import Pairs, solver
from canon import canon
ENGINE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "engine.pl")
repo, k = sys.argv[1], int(sys.argv[2])
rng = random.Random(1)
for f in sys.argv[3:]:
    q = json.load(open(f)); t = time.time()
    Ps = [q["placed"]]
    if len(q["words"]) <= 8:
        out = subprocess.run(["swipl", ENGINE, "all", repo], input=json.dumps([dict(n=q["n"], words=q["words"])]),
                             capture_output=True, text=True, check=True).stdout
        Q = json.loads(out); total = len(Q); Ps += rng.sample(Q, min(k, total))
    else: total = "?"
    ws = sorted(q["words"], key=lambda w: (len(w), w), reverse=True)
    M = Pairs(ws, q["n"]); bad = 0; best = 0
    chk = subprocess.run(["swipl", ENGINE, "check", repo], input=json.dumps([dict(n=q["n"], placed=P) for P in Ps]),
                         capture_output=True, text=True, check=True).stdout.split("\n")
    for P, line in zip(Ps, chk):
        c = {w: (r, col, d) for w, r, col, d in canon(P)}
        r0, c0, _ = c[ws[0]]
        m = M.m.clone()
        for i, w in enumerate(ws):
            r, col, d = c[w]
            m.add(M.pos[0][i] == col - c0); m.add(M.pos[1][i] == r - r0); m.add(M.down[i] == int(d == "down"))
        s = solver(4, 60); st = s.solve(m)
        want = int(line.split()[1]); best = max(best, want)
        if st != cp_model.OPTIMAL or int(s.objective_value) != want:
            bad += 1; print("DIFF", s.status_name(st), want, P)
    print(q["name"], "layouts", total, "checked", len(Ps), "disagreements", bad, f"{time.time()-t:.0f}s", flush=True)
