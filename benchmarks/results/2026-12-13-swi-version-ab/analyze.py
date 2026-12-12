#!/usr/bin/env python3
"""Aggregate run_ab.sh outputs: per-rung median across rounds, ratios vs v1110."""
import csv, glob, os, re, statistics as st, sys
from collections import defaultdict

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
ARMS = ['v10110', 'v1110', 'v1111', 'v1110on']
REF = 'v1110'

def rows(path):
    with open(path) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))

# (bench, keycol, [metric cols])
SPECS = {
    'startup': ('case', ['min_ms', 'med_ms']),
    'arr':     ('fixture', ['cmd_wall_min_ms', 'search_wall_min_ms', 'search_inf_min', 'cmd_rss_med_kib']),
    'arrreal': ('fixture', ['cmd_wall_min_ms', 'search_wall_min_ms', 'search_inf_min', 'cmd_rss_med_kib']),
    'probe':   ('fixture', ['search_wall_min_ms', 'search_inf_min', 'cmd_rss_med_kib']),
    'greedy':  ('rung', ['command_wall_med_ms', 'sweep_inf', 'command_rss_med_kib']),
    'fill':    ('rung', ['cmd_wall_med_ms', 'load_inf', 'search_inf_med', 'cmd_rss_med_kib']),
}

data = defaultdict(list)  # (bench, key, metric, arm) -> [values per round]
for path in sorted(glob.glob(os.path.join(OUT, '*.csv'))):
    m = re.match(r'(\w+)-(\w+)-(\d+)\.csv$', os.path.basename(path))
    bench, arm, _ = m.groups()
    if bench not in SPECS:
        continue
    key, metrics = SPECS[bench]
    for r in rows(path):
        for mt in metrics:
            data[(bench, r[key], mt, arm)].append(float(r[mt]))

def med(v):
    return st.median(v) if v else None

benches = sys.argv[1:] or list(SPECS)
for bench in benches:
    key, metrics = SPECS[bench]
    keys = sorted({k for (b, k, _, _) in data if b == bench})
    if not keys:
        continue
    for mt in metrics:
        print(f'\n== {bench}: {mt}  (median over rounds; % vs {REF})')
        print(f"{'':30}" + ''.join(f'{a:>16}' for a in ARMS))
        for k in keys:
            ref = med(data[(bench, k, mt, REF)])
            cells = []
            for a in ARMS:
                v = med(data[(bench, k, mt, a)])
                n = len(data[(bench, k, mt, a)])
                if v is None:
                    cells.append(f"{'-':>16}")
                elif a == REF or not ref:
                    cells.append(f'{v:>12.1f} n{n} ')
                else:
                    cells.append(f'{v:>9.1f}{100*(v/ref-1):+6.1f}%')
            print(f'{k[:30]:30}' + ''.join(cells))
