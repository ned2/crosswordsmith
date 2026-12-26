"""Every layout pairs.py allows, against every layout the engine's all_layouts/3 finds.
   validate_pairs.py REPO {tests|random COUNT|FILE.json}"""
import json, os, random, re, subprocess, sys, time
from ortools.sat.python import cp_model
from canon import canon
from pairs import Pairs, solver

ENGINE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "engine.pl")
repo, what = sys.argv[1], sys.argv[2]



if what == "tests":
    src = open(repo + "/tests/layout_search.plt").read()
    jobs = [dict(n=int(n), words=re.findall(r"'(\w+)'", ws)) for n, ws in
            re.findall(r"^ls_count\((\d+), \[(.*?)\], \d+\)\.", src, re.M)]
elif what == "random":
    rng, jobs = random.Random(1), []
    while len(jobs) < int(sys.argv[3]):
        ab, k = rng.choice(["AB", "ABC", "ABCD"]), rng.randint(3, 8)
        n = rng.randint(3, 5)
        ws = list({"".join(rng.choice(ab) for _ in range(rng.randint(2, min(n, 5)))) for _ in range(k)})
        jobs.append(dict(n=n, words=sorted(ws)))
else:
    q = json.load(open(what)); jobs = [dict(n=q["n"], words=q["words"])]
eng = subprocess.run(["swipl", ENGINE, "all", repo], input=json.dumps(jobs), capture_output=True, text=True, check=True)
bad = total = feas = 0
t = time.time()
for job, line in zip(jobs, [l for l in eng.stdout.splitlines() if l.strip()], strict=True):
    Q = json.loads(line)
    want = {canon(P) for P in Q}
    # the model's own fixed word may differ from canon's; canon() makes the two sets comparable
    ws = sorted(job["words"], key=lambda w: (len(w), w), reverse=True)
    M = Pairs(ws, job["n"], reward=False, rects=True)
    got, cap = set(), 3000
    # Block each layout found by its positions relative to the fixed first word.
    while len(got) <= cap:
        s = solver(1 if len(ws) < 6 else 4, 300)
        st = s.solve(M.m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): break
        c = canon(M.placed(s.value)); assert c not in got; got.add(c)
        ne = []
        for i in range(1, len(ws)):
            for v in (M.pos[0][i], M.pos[1][i]):
                for sg in (1, -1):
                    b = M.m.new_bool_var(""); ne.append(b)
                    M.m.add(sg * v >= sg * s.value(v) + 1).only_enforce_if(b)
            ne.append(M.down[i] if not s.value(M.down[i]) else M.down[i].negated())
        M.m.add_bool_or(ne)
    ok = got == want and st == cp_model.INFEASIBLE and len(Q) == len(want)
    bad += not ok; total += len(want); feas += bool(want)
    if not ok or what != "random":
        print("OK  " if ok else "DIFF", job["n"], ws, "engine", len(want), "model", len(got),
              "only engine", len(want - got), "only model", len(got - want), s.status_name(st), f"{time.time()-t:.1f}s", flush=True)
print(f"{len(jobs)} lists, {feas} feasible, {total} layouts, {bad} disagreements, {time.time()-t:.0f}s")
