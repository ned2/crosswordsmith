#!/usr/bin/env python3
"""state-names.py - every name through which code outside Prolog could reach a
predicate, as name(Atom) facts (state-trim.pl's roots).

Usage: state-names.py SWIPL_SRC JS_FILE... > names.pl

From C: each string literal (whole, and each identifier in it) of SWI's
core and of the packages the image links, plus the atom and functor tables in
src/ATOMS. From the JS files: every identifier, comments included. Far more
than is ever called; a false hit only keeps a predicate.
"""
import pathlib
import re
import sys

src = pathlib.Path(sys.argv[1])
IDENT = re.compile(r"[$A-Za-z_][$\w]*")
LITERAL = re.compile(r'"((?:[^"\\\n]|\\.)*)"')
names = set()

files = [f for d in ("src", "packages/clib", "packages/json")
         for ext in ("*.c", "*.h", "*.ih")
         for f in (src / d).glob(ext)] + \
        [f for d in ("src/os", "src/wasm") for f in (src / d).glob("*.[ch]")] + [src / "src/ATOMS"]
if len(files) < 100:
    sys.exit(f"state-names FAILED: only {len(files)} C files under {src}")
for f in files:
    for lit in LITERAL.findall(f.read_text(errors="replace")):
        lit = re.sub(r"\\(.)", r"\1", lit)
        names.add(lit)
        names.update(IDENT.findall(lit))
for line in (src / "src/ATOMS").read_text().splitlines():
    m = re.match(r"[AF]\s+(\S+)", line)
    if m:
        names.add(m.group(1))
for f in sys.argv[2:]:
    names.update(IDENT.findall(pathlib.Path(f).read_text()))
for must in ("$undefined_procedure", "wasm_call_string", "browser_dispatch"):
    if must not in names:
        sys.exit(f"state-names FAILED: {must} not found - source layout changed?")
for n in sorted(names):
    if n.isprintable():
        print("name('" + n.replace("\\", "\\\\").replace("'", "\\'") + "').")
