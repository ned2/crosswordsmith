#!/usr/bin/env python3
"""Interleaved timing. Usage: bench.py OUT.csv ROUNDS SUBJECT,... [ID-REGEX]

Each (subject, task) runs in a fresh process per round: warm-up, then enough
repetitions to fill about --target ms. CPU ms per repetition is reported by the
subject itself; whole-process user-mode instructions/cycles come from perf.
"""
import csv, os, re, subprocess, sys, time, statistics as st
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
SWI = ['swipl', 'prolog/p0.pl']; SWIO = ['swipl', '-O', 'prolog/p0.pl']
PGO = os.environ.get('PGO_SWIPL', 'swipl-pgo')
def merc(b): return [f'bin/{b}']
SUBJECTS = {'P0': SWI, 'P0-O': SWIO, 'P1': [PGO, 'prolog/p0.pl'], 'P1-O': [PGO, '-O', 'prolog/p0.pl'], 'C1-O': SWIO, 'C1': SWI}
TARGET = float(os.environ.get('TARGET_MS', 1500)); CORE = os.environ.get('CORE', '6')
def run(sub, tid, reps):
    cmd = SUBJECTS.get(sub.split('+')[0]) or merc(sub.split('+')[0])
    extra = ['warm'] if sub.endswith('+warm') else []
    env = dict(os.environ)
    if sub.startswith('C1'): env['C1'] = '1'
    p = subprocess.run(['taskset', '-c', CORE, 'perf', 'stat', '-x,', '-e', 'instructions:u,cycles:u', '--',
                        '/usr/bin/time', '-f', 'RSS %M', *cmd, 'bench', 'tasks/bench.txt', tid, str(reps), *extra],
                       capture_output=True, text=True, env=env)
    if p.returncode: raise SystemExit(f'{sub} {tid}: rc={p.returncode} {p.stderr[-500:]}')
    ms = [float(l.split()[0]) for l in p.stdout.splitlines()]; res = {l.split(' ', 1)[1] for l in p.stdout.splitlines()}
    assert len(res) == 1, res
    rss = int(re.search(r'RSS (\d+)', p.stderr).group(1))
    ins, cyc = (int(re.search(rf'^(\d+),,{e}', p.stderr, re.M).group(1)) for e in ('instructions:u', 'cycles:u'))
    return ms, res.pop(), rss, ins, cyc
def main():
    out, rounds, subs = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(',')
    rx = re.compile(sys.argv[4] if len(sys.argv) > 4 else '.')
    ids = [l.split()[1] for l in open('tasks/bench.txt') if rx.search(l.split()[1])]
    reps, answer, data = {}, {}, {}
    f = open(out, 'w', newline=''); w = csv.writer(f)
    w.writerow('subject task round reps ms_median ms_min result rss_kib instr_u cycles_u load1'.split())
    for t in ids:
        for s in subs:
            ms, res, *_ = run(s, t, 1)
            reps[s, t] = max(1, min(2000, int(TARGET / max(ms[0], 0.01))))
            assert answer.setdefault(t, res) == res, (t, s, res, answer[t])
    for r in range(rounds):
        for t in ids:
            order = subs[r % len(subs):] + subs[:r % len(subs)]
            for s in order:
                ms, res, rss, ins, cyc = run(s, t, reps[s, t]); assert res == answer[t]
                w.writerow([s, t, r, reps[s, t], f'{st.median(ms):.4f}', f'{min(ms):.4f}', res, rss, ins, cyc, os.getloadavg()[0]]); f.flush()
                data.setdefault((s, t), []).append(st.median(ms))
    base = subs[0]; geo = {s: [] for s in subs}
    print(f"{'task':28}" + ''.join(f'{s:>18}' for s in subs))
    for t in ids:
        b = st.median(data[base, t]); row = f'{t:28}'
        for s in subs:
            m = st.median(data[s, t]); geo[s].append(b / m); row += f'{m:10.3f} {b/m:6.2f}x'
        print(row)
    print(f"{'geomean':28}" + ''.join(f"{'':10} {st.geometric_mean(geo[s]):6.2f}x" for s in subs))
if __name__ == '__main__': main()
