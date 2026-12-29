"""Build layouts.html, a blind sheet of grids without letters, and layouts-key.json.
Reads joint_run.pl output from scratch/setter-joint/build and the 149 GNOME grids in
scratch/setter-joint/gnome-grids. The output holds some of those grids, so it is not committed."""
import json, random
from pathlib import Path
from joint_check import HERE, SLOTS, faults, load, looks, read_lists

S = HERE / "../../scratch/setter-joint"
rnd = random.Random(60914)
FULL = 8
gnome = sorted((p.stem, json.loads(p.read_text())) for p in (S / "gnome-grids").glob("*.json"))
gnome = [("published " + n, g["mask"], None) for n, g in gnome
         if g["size"] == 15 and set(faults(g["mask"], [], 0, [], set(), 0)) <= {"unfilled slot"}]
rnd.shuffle(gnome)


def grids(name):
    return {k: [(f"joint {name} {k[1]} no. {i + 1}", g[2], g[1]) for i, g in enumerate(gs) if g[0] == FULL]
            for k, gs in load(S / f"build/{name}.txt").items()}


fresh, theme, mid, loose = (grids(n) for n in ("fresh8", "theme8", "mid8", "loose8"))
touch = lambda g: looks(g[1])[0]
solid = lambda g: looks(g[1])[1]
used = set()


def unused(gs):
    return [g for g in gs if "/".join(g[1]) not in used]


def take(*gs):
    used.update("/".join(g[1]) for g in gs)
    return gs


pairs = []                                         # (test, grid, grid)
offered = [gs for gs in [*fresh.values(), *theme.values()] if gs]
rnd.shuffle(offered)
for i, gs in enumerate(offered[:8]):               # what the tool offers against what is printed
    g = gs[0] if i < 4 else rnd.choice(gs)
    pairs.append(("published", *take(g, gnome.pop())))


def best(test, sources, ok, n):
    """At most one pair a list, so that no list decides the answer."""
    keys = list(sources[0]); rnd.shuffle(keys); got = 0
    for k in keys:
        gs = unused([g for s in sources for g in s.get(k, [])])
        found = [(a, b) for a in gs for b in gs if ok(a, b)]
        if found and got < n:
            pairs.append((test, *take(*rnd.choice(found)))); got += 1
    assert got == n, (test, got)


# Little touching but a worse rubric score, against the reverse.
best("touching", (fresh, mid), lambda a, b: not solid(a) and not solid(b) and touch(a) <= 20 and touch(b) >= 28 and b[2] - a[2] >= 30, 6)
# With and without a solid 2x2, otherwise alike.
best("solid", (loose,), lambda a, b: not solid(a) and solid(b) and abs(touch(a) - touch(b)) <= 2 and abs(a[2] - b[2]) <= 30, 4)

flip = lambda p: (p[0], p[2], p[1])
pairs = [p if rnd.random() < .5 else flip(p) for p in pairs]
rnd.shuffle(pairs)
again = [next(p for p in pairs[:6] if p[0] == t) for t in ("published", "touching")]
pairs += [("repeat of pair %d" % (pairs.index(p) + 1), p[2], p[1]) for p in again]

lists = read_lists(S / "build/fresh8.pl")
long = [fresh[k][0] for k in fresh if fresh[k] and any(len(w) == 12 for w in lists[k])]
long = unused(long); rnd.shuffle(long)
singles = [("12-letter word", g) for g in long[:5]] + [("published", gnome.pop()) for _ in range(3)]
rnd.shuffle(singles)


def about(g):
    return dict(grid=g[0], touching=touch(g), solid=solid(g), score=g[2], mask=g[1])


key = {"pairs": [dict(test=t, A=about(a), B=about(b)) for t, a, b in pairs],
       "singles": [dict(kind=t, **about(g)) for t, g in singles]}
(HERE / "layouts-key.json").write_text(json.dumps(key, indent=1))


def svg(g):
    q = 20; n = len(g[1])
    cells = "".join(f'<rect x="{c*q+1.5}" y="{r*q+1.5}" width="{q-1}" height="{q-1}"/>'
                    for r, row in enumerate(g[1]) for c, ch in enumerate(row) if ch == ".")
    return f'<svg viewBox="0 0 {n*q+2} {n*q+2}" aria-hidden="true"><path d="M0 0h{n*q+2}v{n*q+2}H0z"/>{cells}</svg>'


def choice(name, value, text, inner=""):
    return f'<label class="{"grid" if inner else "same"}"><input type="radio" name="{name}" value="{value}">{inner}<span>{text}</span></label>'


body = "<h2>Which layout do you prefer?</h2>"
for i, (_, a, b) in enumerate(pairs, 1):
    body += (f'<fieldset><legend>{i}</legend><div class="two">{choice(i, "A", "A", svg(a))}{choice(i, "B", "B", svg(b))}</div>'
             f'{choice(i, "=", "No preference")}</fieldset>')
body += "<h2>Would you use this grid?</h2><div class='many'>"
for i, (_, g) in enumerate(singles, 1):
    n = f"U{i}"
    body += f'<fieldset><legend>{n}</legend>{svg(g)}<div class="yn">{choice(n, "yes", "Yes")}{choice(n, "no", "No")}</div></fieldset>'
body += "</div>"
names = [str(i + 1) for i in range(len(pairs))] + [f"U{i + 1}" for i in range(len(singles))]

(HERE / "layouts.html").write_text("""<!DOCTYPE html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Grid layouts, without letters</title><style>
:root{color-scheme:light}
body{font:16px/1.5 system-ui,sans-serif;max-width:820px;margin:2rem auto 9rem;padding:0 1rem;color:#1b1e24;background:#f4f4f1}
h1{font-size:1.6rem;margin-bottom:.3rem}h2{margin:3rem 0 1rem;font-size:1.25rem}
fieldset{border:0;margin:0 0 3rem;padding:0;min-width:0}legend{font-weight:700;padding:0 0 .5rem}
.two{display:grid;grid-template-columns:1fr 1fr;gap:1.5rem}.many{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:1rem 2rem}
svg{display:block;width:100%;height:auto}svg path{fill:#1b1e24}svg rect{fill:#fff}
label{cursor:pointer;display:block;border-radius:6px}.grid{padding:8px;border:3px solid transparent;text-align:center;font-weight:700}
.grid input{position:absolute;opacity:0}.grid span{display:block;margin-top:.3rem}.grid:hover{border-color:#c9c9c2}
.grid:has(:checked){border-color:#1f5fd0;background:#e3ecfc}label:focus-within{outline:3px solid #1f5fd0;outline-offset:2px}
.same{width:max-content;margin:.4rem auto 0;padding:.3rem .7rem}.yn{display:flex;gap:.5rem;justify-content:center}
footer{position:fixed;inset:auto 0 0 0;background:#fff;border-top:1px solid #c9c9c2;padding:.7rem 1rem}
footer div{max-width:820px;margin:auto;display:flex;gap:1rem;align-items:center}output{flex:1;font-size:13px;overflow-wrap:anywhere}
button{font:inherit;font-weight:600;padding:.45rem 1rem;border:0;border-radius:6px;background:#1f5fd0;color:#fff;cursor:pointer}
</style><h1>Grid layouts, without letters</h1>
<p>Click the grid you like better as a crossword layout. Go by eye. Your choices are kept if you close the page.</p>
<form>""" + body + """</form><footer><div><output id="o"></output><button id="c">Copy answers</button></div></footer><script>
const names=""" + json.dumps(names) + """,K='layouts-60914',f=document.querySelector('form'),o=document.getElementById('o'),c=document.getElementById('c');
let a={};try{a=JSON.parse(localStorage.getItem(K))||{}}catch(e){}
for(const r of f.querySelectorAll('input'))r.checked=a[r.name]===r.value;
const text=()=>names.filter(n=>a[n]).map(n=>n+a[n].replace(/^(?=[yn])/,' ')).join(', ');
const show=()=>{o.textContent=Object.keys(a).length+' of '+names.length+' answered. '+text()};
f.addEventListener('change',e=>{a[e.target.name]=e.target.value;try{localStorage.setItem(K,JSON.stringify(a))}catch(e){}show()});
c.addEventListener('click',async()=>{try{await navigator.clipboard.writeText(text());c.textContent='Copied'}catch(e){
const s=getSelection(),r=document.createRange();r.selectNodeContents(o);s.removeAllRanges();s.addRange(r);c.textContent='Press Ctrl+C'}setTimeout(()=>c.textContent='Copy answers',2000)});
show()</script></html>""")
for t in ("published", "touching", "solid"):
    print(t, [(touch(a), a[2], solid(a), touch(b), b[2], solid(b)) for x, a, b in pairs if x == t])
print([p[0] for p in pairs[-2:]], [(t, touch(g)) for t, g in singles], len(names))
