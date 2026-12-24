#!/usr/bin/env python3
"""split_guards.py - the staged split .wasm passes split-wasm.py's checks on the
files, and those checks do fail on the faults they are for.

Usage: split_guards.py ENGINE_DIR CLIENT_DIR   (as split-wasm.py)
"""
import importlib.util
import pathlib
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("split_wasm", HERE.parent / "build/split-wasm.py")
sw = importlib.util.module_from_spec(spec)
sys.dont_write_bytecode = True
spec.loader.exec_module(sw)
engine, client = map(pathlib.Path, sys.argv[1:])
failed = 0


def check(name, action, expected=None):
    """action() must pass, or fail with a message containing expected."""
    global failed
    try:
        got, text = None, str(action())
    except SystemExit as stop:
        got = text = str(stop)
    ok = got is None if expected is None else got is not None and expected in got
    failed += not ok
    print(f"  {'PASS' if ok else 'FAIL'}  {name}  {text.splitlines()[0][:170]}")


whole, unnamed, defined, functions = sw.read_engine(engine)
text = sw.LIST.read_text()
upfront = sw.read_list(text, defined, functions) | unnamed


def staged(name):
    wasm = sw.Wasm((client / name).read_bytes())
    lines = (client / f"{name}.symbols").read_text().splitlines()
    wasm.names = {i: f"unnamed-function-{i}" for i in range(wasm.total)} | {int(n): s for n, s in (x.split(":", 1) for x in lines)}
    return wasm


first, second = map(staged, sw.FILES)
named = {n for n in upfront if n not in unnamed}


def symbol_maps():
    """Each function of the linked wasm is in exactly one map, but for the unnamed."""
    a, b = ({n for i, n in w.names.items() if i >= w.imported and not n.startswith(("unnamed-", "trampoline_"))} for w in (first, second))
    if a != named or a & b or a | b != set(defined):
        sys.exit("the symbol maps do not add up")
    return f"{len(a)} + {len(b)} functions"


def files(**options):
    with tempfile.TemporaryDirectory(prefix="split-guards-") as tmp:
        return sw.check_files(whole, *sw.run_split(sw.find_tools(), pathlib.Path(tmp), whole, upfront, **options), upfront)


print("split guards:")
check("staged files: interpreter loop's locals (linked, staged)",
      lambda: (whole.locals_of(sw.INTERPRETER), first.locals_of(sw.INTERPRETER))
      if 0 < first.locals_of(sw.INTERPRETER) <= whole.locals_of(sw.INTERPRETER) else sys.exit("too many locals"))
check("staged symbol maps", symbol_maps)
check("a fresh split passes", files)
check("without the locals cleanup", lambda: files(cleanup=()), "the locals cleanup no longer works")
check("with reference types on", lambda: files(features=[*sw.FEATURES, "--enable-reference-types"]), "do not share one function table")
check("a listed function the engine lacks", lambda: sw.read_list(text + "no_such_function\n", defined, functions), "(no_such_function)")
check("an engine with one more function", lambda: sw.read_list(text, defined, functions.replace(f" {len(defined)},", f" {len(defined) + 1},")), "made for another engine")
sys.exit(1 if failed else 0)
