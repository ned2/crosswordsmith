#!/usr/bin/env python3
"""Three-way member/2 A/B on SWI 11.1.2 (base / jan / enum code variants).
Native: search wall per rung = median over rounds of each run's min, % vs base on
11.1.0 (reference) and vs base on 11.1.2. WASM: median of all reps per rung."""
import csv, glob, os, re, statistics as st
from collections import defaultdict
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
ARMS = ['base-v1110on', 'base-v1112', 'jan-v1112', 'enum-v1112']
REF, REF2 = 'base-v1110on', 'base-v1112'

def rows(p):
    with open(p) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))

nat = defaultdict(list)
for p in glob.glob(os.path.join(OUT, '*.csv')):
    m = re.match(r'(arr|arrreal|greedy)-(base|jan|enum)-(v\w+)-(\d+)\.csv$', os.path.basename(p))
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
    print(f'\n## native {bench} {metric} (ms; median over rounds; % vs {REF} | % vs {REF2})')
    print(f"{'fixture':26}" + ''.join(f'{a:>24}' for a in ARMS))
    tot = defaultdict(float)
    for f in keys:
        ref = st.median(nat[(bench, f, metric, REF)]); ref2 = st.median(nat[(bench, f, metric, REF2)])
        cells = []
        for a in ARMS:
            m = st.median(nat[(bench, f, metric, a)]); tot[a] += m
            if a == REF: cells.append(f'{m:>24.1f}')
            elif a == REF2: cells.append(f'{m:>14.1f} ({100*(m-ref)/ref:+5.1f}%)  ')
            else: cells.append(f'{m:>9.1f} ({100*(m-ref)/ref:+5.1f}|{100*(m-ref2)/ref2:+5.1f}%)')
        print(f'{os.path.basename(f)[:26]:26}' + ''.join(cells))
    r, r2 = tot[REF], tot[REF2]
    print(f"{'TOTAL':26}" + ''.join(
        f'{tot[a]:>24.1f}' if a == REF else
        f'{tot[a]:>14.1f} ({100*(tot[a]-r)/r:+5.1f}%)  ' if a == REF2 else
        f'{tot[a]:>9.1f} ({100*(tot[a]-r)/r:+5.1f}|{100*(tot[a]-r2)/r2:+5.1f}%)' for a in ARMS))

show('arr', 'search_wall'); show('arrreal', 'search_wall'); show('greedy', 'cmd_wall')

w = defaultdict(list); inf = {}
for p in glob.glob(os.path.join(OUT, 'wasm-*.csv')):
    code = re.match(r'wasm-(base|jan|enum)-\d+\.csv', os.path.basename(p)).group(1)
    for line in open(p):
        f, g, i, ms = line.strip().split(',')
        w[(f, code)].append(float(ms)); inf[(f, code)] = int(i)
codes = ['base', 'jan', 'enum']
print('\n## WASM (node, 11.1.2 build) search wall ms, median of all reps; % vs base')
print(f"{'fixture':24}" + ''.join(f'{c:>16}' for c in codes) + '   n')
tot = defaultdict(float)
for f in sorted({k[0] for k in w}, key=lambda f: (st.median(w[(f, 'base')] or [0]), f)):
    mb = st.median(w[(f, 'base')]); cells = []
    for c in codes:
        m = st.median(w[(f, c)]); tot[c] += m
        cells.append(f'{m:>16.1f}' if c == 'base' else f'{m:>8.1f} ({100*(m-mb)/mb:+5.1f}%)')
    print(f'{f[:24]:24}' + ''.join(cells) + f"   {len(w[(f, 'base')])}")
tb = tot['base']
print(f"{'TOTAL':24}" + ''.join(f'{tot[c]:>16.1f}' if c == 'base' else f'{tot[c]:>8.1f} ({100*(tot[c]-tb)/tb:+5.1f}%)' for c in codes))
