#!/usr/bin/env python3
"""Whole-process wall time and peak memory: start-up alone, and one small request."""
import os, resource, statistics as st, subprocess, sys, time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
R = ['bench', 'tasks/bench.txt', 'short_nedsh_s1', '1']
P = ['swipl', '-O', 'prolog/p0.pl']
cases = {'swipl alone': ['swipl', '-f', 'none', '-g', 'true', '-t', 'halt'],
         'Prolog, engine loaded from source': P + ['noop'], 'Prolog, one request (run twice)': P + R}
for b in ['m1t@hlc.gc.tr', 'm2@hlc.gc']:
    cases[f'{b} alone'] = [f'bin/{b}']; cases[f'{b}, one request'] = [f'bin/{b}'] + R
for name, cmd in cases.items():
    ts = []
    for _ in range(21):
        t = time.perf_counter(); subprocess.run(cmd, stdout=subprocess.DEVNULL, check=True); ts.append((time.perf_counter() - t) * 1000)
    rss = subprocess.run(['/usr/bin/time', '-f', '%M', *cmd], capture_output=True, text=True).stderr.split()[-1]
    print(f'{name:36} {st.median(ts):8.1f} ms  {int(rss)/1024:7.1f} MiB')
