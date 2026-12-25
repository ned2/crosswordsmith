#!/usr/bin/env python3
"""Write check.txt and bench.txt. Fixture words come from `p0.pl dump` on stdin."""
import random, re, sys, pathlib
here = pathlib.Path(__file__).parent
root = here.parents[2]
fx = {l.split()[0]: l.split()[1:] for l in sys.stdin if l.strip()}
def size(name):
    m = re.search(r'_(\d+)x', name); return int(m.group(1)) if m else {'toc_demo':15,'bundled_17_clues':17,'benchmark_16_dense_words':17}[name]
NED = "ABOUT CREATIONS PUBLICATIONS BLOG CROSSWORD GITHUB".split()
def line(kind, id, n, words, limit='inf', seed=-1, first=1):
    return ' '.join([kind, id, str(n), str(limit), str(seed), str(first), *words])

# random English lists: 16 distinct 4-9 letter ENABLE words
ws = [w.strip().upper() for w in open(root/'fixtures/dict/enable1.txt')]
ws = [w for w in ws if 4 <= len(w) <= 9 and w.isalpha()]
eng = {f'english16_{i}': random.Random(1000+i).sample(ws, 16) for i in range(4)}

check, bench = [], []
for name, words in sorted(fx.items()):
    n = size(name)
    check.append(line('request', f'req_{name}', n, words) if name != 'toc_demo' else line('request', f'req_{name}_17', 17, words))
    for s in (1, 7):
        if name not in ('toc_demo',): check.append(line('request', f'req_{name}_s{s}', n, words, seed=s))
    check.append(line('search', f'se_{name}_first2', n, words, 1500, -1, 2))
    check.append(line('search', f'se_{name}_s5', n, words, 1500, 5, 3))
for name, words in eng.items():
    check.append(line('search', f'se_{name}', 15, words, 2000)); check.append(line('search', f'se_{name}_s9', 15, words, 2000, 9, 4))
for s in range(20): check.append(line('request', f'nedsh_s{s}', 13, NED, seed=s))
check.append(line('request', 'nedsh', 13, NED))
plt = (root/'tests/layout_search.plt').read_text()
for i, m in enumerate(re.finditer(r"^ls_count\((\d+), \[(.*?)\], \d+\)", plt, re.M)):
    w = re.findall(r"'(\w+)'", m.group(2)); n = int(m.group(1))
    check.append(line('enum', f'plt_{i}', n, w)); check.append(line('request', f'plt_{i}_req', n, w))
r = random.Random(42)
for i in range(400):
    k = r.choice([2, 2, 3, 4]); n = r.randint(3, 5); cnt = r.randint(2, 8 if i % 2 else 5)
    w = []
    while len(w) < cnt:
        x = ''.join(r.choice('ABCD'[:k]) for _ in range(r.randint(2, min(4, n))))
        if x not in w: w.append(x)
    if cnt <= 6: check.append(line('enum', f'rnd{i}_enum', n, w))
    check.append(line('search', f'rnd{i}_se', n, w, 3000, -1 if i % 3 else i, r.randint(1, cnt)))

bench += [line('search', 'long_toc_demo', 15, fx['toc_demo'], 50000),
          line('search', 'long_21x21_82w', 21, fx['ladder_21x21_82w'], 10000),
          line('search', 'long_spread_11x11', 11, fx['spread_11x11_16w'], 50000),
          line('search', 'long_09x09_17w', 9, fx['ladder_09x09_17w'], 'inf'),
          line('search', 'long_15x15_34w', 15, fx['ladder_15x15_34w'], 20000)]
bench += [line('search', f'long_{k}', 15, v, 20000) for k, v in eng.items()]
bench += [line('request', f'short_{k}', size(k), v) for k, v in sorted(fx.items()) if k != 'toc_demo']
bench += [line('request', 'short_nedsh_s1', 13, NED, seed=1), line('request', 'short_nedsh_s2', 13, NED, seed=2)]
for i, m in enumerate(re.finditer(r"^ls_count\((\d+), \[(.*?)\], \d+\)", plt, re.M)):
    w = re.findall(r"'(\w+)'", m.group(2))
    if len(w) >= 7: bench.append(line('enum', f'enum_plt_{i}', int(m.group(1)), w))
(here/'check.txt').write_text('\n'.join(check)+'\n'); (here/'bench.txt').write_text('\n'.join(bench)+'\n')
print(len(check), len(bench))
