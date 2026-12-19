#!/usr/bin/env python3
"""Upstream member/2 fix A/B (8f44045e0): native search/command wall per rung (median over
rounds of per-run min) for {base, enum} code x {11.1.0, 11.1.1, 8f44045e0} swipl; % vs base code on 11.1.0."""
import csv, glob, os, re, statistics as st
from collections import defaultdict
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
ARMS = ['base-v1110on', 'base-v1111', 'enum-v1111', 'base-vbm', 'enum-vbm', 'enum-v1110on']
REF = 'base-v1110on'

def rows(p):
    with open(p) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))

nat = defaultdict(list)
for p in glob.glob(os.path.join(OUT, '*.csv')):
    m = re.match(r'(arr|arrreal|greedy)-(base|enum)-(v\w+)-(\d+)\.csv$', os.path.basename(p))
    if not m: continue
    bench, code, sw, _ = m.groups()
    for r in rows(p):
        if bench == 'greedy':
            nat[('greedy', r['rung'], 'cmd_wall', f'{code}-{sw}')].append(float(r['command_wall_med_ms']))
        else:
            nat[(bench, r['fixture'], 'search_wall', f'{code}-{sw}')].append(float(r['search_wall_min_ms']))
            nat[(bench, r['fixture'], 'cmd_wall', f'{code}-{sw}')].append(float(r['cmd_wall_min_ms']))

def show(bench, metric):
    keys = sorted({k[1] for k in nat if k[0] == bench and k[2] == metric},
                  key=lambda f: (st.median(nat[(bench, f, metric, REF)] or [0]), f))
    print(f'\n## native {bench} {metric} (ms; median over rounds; % vs {REF})')
    print(f"{'fixture':28}" + ''.join(f'{a:>22}' for a in ARMS))
    tot = defaultdict(float)
    for f in keys:
        ref = st.median(nat[(bench, f, metric, REF)])
        cells = []
        for a in ARMS:
            v = nat[(bench, f, metric, a)]
            if not v: cells.append(f"{'-':>22}"); continue
            m = st.median(v); tot[a] += m
            cells.append(f'{m:>12.1f} ({100*(m-ref)/ref:+5.1f}%)' if a != REF else f'{m:>22.1f}')
        print(f'{os.path.basename(f)[:28]:28}' + ''.join(cells))
    r = tot[REF]
    print(f"{'TOTAL':28}" + ''.join(f'{tot[a]:>12.1f} ({100*(tot[a]-r)/r:+5.1f}%)' if a != REF else f'{tot[a]:>22.1f}' for a in ARMS))

show('arr', 'search_wall'); show('arrreal', 'search_wall'); show('arr', 'cmd_wall'); show('greedy', 'cmd_wall')

