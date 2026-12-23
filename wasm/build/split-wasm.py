#!/usr/bin/env python3
"""split-wasm.py - split the linked engine .wasm in two, so that starting the
engine downloads and compiles only the C functions it is likely to run.

  swipl-web.wasm           the up-front file: what start-up and ordinary
                           requests run (split-upfront.txt)
  swipl-web.deferred.wasm  the rest, about a third of the download. The worker
                           fetches it once the engine is idle, or at the first
                           call into it (worker.src.js, "The deferred file")

Binaryen's wasm-split does the split: in the up-front file each deferred
function is a placeholder import, named by its slot in the shared function
table; instantiating the deferred file writes the real functions there.

Usage: split-wasm.py [--update-upfront] ENGINE_DIR CLIENT_DIR

ENGINE_DIR holds the link's output: swipl-web.{js,wasm,data,js.symbols}.
CLIENT_DIR holds crosswordsmith.prc and receives both files, each with its own
symbol map (<file>.symbols: function numbers differ from the linked wasm's).
Binaryen comes from $BINARYEN_BIN, default $WASM_HOME/emsdk/upstream/bin.

split-upfront.txt lists the up-front functions by name. An ordinary build only
reads it. It fails if the engine's functions are not the ones the list was made
for (its "# functions:" line), and after a change that adds, removes or renames
C functions (pin bump, toolchain, link flags) rerun with --update-upfront. That
runs the requests in engine-requests.mjs on an instrumented engine under node
(a few minutes) and rewrites the list; review its diff.

Every build also checks: the two files share one function table (with two,
placeholders would call wrong functions); the interpreter loop has no more
locals than in the linked wasm (extra ones slow its compilation, at every
start); and the split engine answers like the linked one without calling into
the deferred file (split-profile.mjs).
"""
import hashlib
import os
import pathlib
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
LIST = HERE / "split-upfront.txt"
FILES = "swipl-web.wasm", "swipl-web.deferred.wasm"
INTERPRETER = "PL_next_solution_guarded___LD"
# Not --enable-reference-types: with it wasm-split adds a second table.
FEATURES = ("--enable-bulk-memory --enable-bulk-memory-opt --enable-nontrapping-float-to-int "
            "--enable-sign-ext --enable-mutable-globals").split()
FUNC, TABLE = 0, 1                       # import/export kinds
COVERAGE_AT = 8                          # the coverage bits' address: unused memory below the data


def fail(message):
    sys.exit(f"split-wasm FAILED: {message}")


def leb(n, signed=False):
    out = b""
    while True:
        byte = n & 127
        n >>= 7
        if (n == 0 and not (signed and byte & 64)) or (signed and n == -1 and byte & 64):
            return out + bytes([byte])
        out += bytes([byte | 128])


class Reader:
    def __init__(self, data, at=0):
        self.data, self.at = data, at

    def byte(self):
        self.at += 1
        return self.data[self.at - 1]

    def uint(self):
        result = shift = 0
        while True:
            byte = self.byte()
            result |= (byte & 127) << shift
            shift += 7
            if byte < 128:
                return result

    def bytes(self):
        n = self.uint()
        self.at += n
        return self.data[self.at - n:self.at]

    def limits(self):
        flags = self.uint()
        self.uint()
        if flags & 1:
            self.uint()


class Wasm:
    """As much of a wasm binary as the split needs."""

    def __init__(self, data):
        self.data, self.sections, self.names = data, [], {}
        r = Reader(data, 8)
        while r.at < len(data):
            self.sections.append((r.byte(), r.bytes()))
        parts = {i: body for i, body in self.sections if i}
        self.imports, self.exports = [], []
        r = Reader(parts.get(2, b"\0"))
        for _ in range(r.uint()):
            module, name, kind = r.bytes().decode(), r.bytes().decode(), r.byte()
            if kind == FUNC:
                r.uint()
            elif kind == TABLE:
                r.byte()
                r.limits()
            elif kind == 2:
                r.limits()
            else:
                r.at += 2
            self.imports.append((module, name, kind))
        self.imported = sum(kind == FUNC for *_, kind in self.imports)
        self.tables = Reader(parts.get(4, b"\0")).uint()
        r = Reader(parts[10])
        self.bodies = [r.bytes() for _ in range(r.uint())]
        for i, body in self.sections:
            r = Reader(body)
            if i or r.bytes() != b"name":
                continue
            while r.at < len(body):
                kind, sub = r.byte(), Reader(r.bytes())
                if kind == 1:
                    self.names = {sub.uint(): sub.bytes().decode() for _ in range(sub.uint())}
        self.total = self.imported + len(self.bodies)

    def rebuild(self, code=None, names=None):
        out = self.data[:8]
        for i, body in self.sections:
            if i == 10 and code:
                body = leb(len(code)) + b"".join(leb(len(c)) + c for c in code)
            elif i == 0 and Reader(body).bytes() == b"name":
                continue
            out += bytes([i]) + leb(len(body)) + body
        if names:
            table = leb(len(names)) + b"".join(leb(i) + leb(len(n)) + n.encode() for i, n in sorted(names.items()))
            body = b"\x04name\x01" + leb(len(table)) + table
            out += b"\0" + leb(len(body)) + body
        return out

    def locals_of(self, name):
        at = [i for i, n in self.names.items() if n == name and i >= self.imported]
        if len(at) != 1:
            return None
        r, count = Reader(self.bodies[at[0] - self.imported]), 0
        for _ in range(r.uint()):
            count += r.uint()
            r.byte()
        return count

    def instrumented(self):
        """Every function first sets its own bit (function number, less the imports)."""
        code = []
        for i, body in enumerate(self.bodies):
            r = Reader(body)
            for _ in range(r.uint()):
                r.uint()
                r.byte()
            at = b"\x41" + leb(COVERAGE_AT + i // 8, True)          # i32.const
            mark = at + at + b"\x2d\0\0" + b"\x41" + leb(1 << i % 8, True) + b"\x72" + b"\x3a\0\0"
            code.append(body[:r.at] + mark + body[r.at:])
        return self.rebuild(code)


def run(*command):
    done = subprocess.run([str(c) for c in command], capture_output=True, text=True,
                          env={**os.environ, "BINARYEN_CORES": "1"})
    if done.returncode:
        fail(f"{pathlib.Path(command[0]).name}: {(done.stderr + done.stdout).strip()[:2000]}")
    return done.stdout


def read_symbols(path, wasm):
    names = dict(line.split(":", 1) for line in path.read_text().splitlines())
    names = {int(i): n for i, n in names.items()}
    if max(names) >= wasm.total or len(names) < wasm.total * 0.95:
        fail(f"{path} does not belong to the wasm next to it ({len(names)} names, {wasm.total} functions)")
    if len(set(names.values())) != len(names):
        fail(f"{path} gives two functions the same name")
    # The link leaves a few functions out of the map. Those stay up front.
    unnamed = {i: f"unnamed-function-{i}" for i in range(wasm.total) if i not in names}
    return {**names, **unnamed}, set(unnamed.values())


def read_list(text, defined, functions):
    lines = text.splitlines()
    listed = [line for line in lines if line and not line.startswith("#")]
    unknown = sorted(set(listed) - set(defined))
    if functions not in lines or unknown:
        fail(f"split-upfront.txt was made for another engine: {len(unknown)} of its functions are not in this one"
             f"{' (' + ', '.join(unknown[:5]) + ')' if unknown else ''}, this one has {functions[2:]}.\n"
             "  Rerun with --update-upfront and review the diff.")
    return set(listed)


def run_split(tools, tmp, whole, upfront, features=FEATURES, cleanup=("--coalesce-locals", "--reorder-locals", "--vacuum")):
    (tmp / "named.wasm").write_bytes(whole.rebuild(names=whole.names))
    (tmp / "keep.txt").write_text("\n".join(sorted(upfront)))
    run(tools / "wasm-split", "--split", "-g", tmp / "named.wasm", f"--keep-funcs=@{tmp / 'keep.txt'}", "--placeholdermap",
        "--import-namespace=primary", "-o1", tmp / "1.wasm", "-o2", tmp / "2.wasm", *features)
    out = []
    for f in "1.wasm", "2.wasm":
        # Binaryen's reading and writing adds locals; the cleanup folds them again.
        run(tools / "wasm-opt", "-g", tmp / f, *features, *cleanup, "-o", tmp / f"clean-{f}")
        out.append(Wasm((tmp / f"clean-{f}").read_bytes()))
    return out


def check_files(whole, first, second, upfront):
    have = {first.names.get(i) for i in range(first.imported, first.total)}
    # wasm-split adds a small trampoline for each export that is deferred
    odd = upfront - have | {n for n in have - upfront if not str(n).startswith("trampoline_")}
    if odd:
        fail(f"wasm-split did not keep the listed functions: {sorted(map(str, odd))[:5]}")
    tables = [w.tables + sum(kind == TABLE for *_, kind in w.imports) for w in (first, second)]
    if tables != [1, 1] or second.tables or {m for m, *_ in second.imports} != {"primary"}:
        fail(f"the two files do not share one function table (tables {tables}, {second.tables} of the deferred file's own)")
    if whole.names[whole.imported + max(range(len(whole.bodies)), key=lambda i: len(whole.bodies[i]))] != INTERPRETER:
        fail(f"{INTERPRETER} is no longer the largest function: find the interpreter loop's new name")
    before, after = whole.locals_of(INTERPRETER), first.locals_of(INTERPRETER)
    if not before or not after or after > before:
        fail(f"{INTERPRETER} has {after} locals, {before} in the linked wasm: the locals cleanup no longer works")
    return before, after


def find_tools():
    return pathlib.Path(os.environ.get("BINARYEN_BIN")
                        or pathlib.Path(os.environ.get("WASM_HOME") or pathlib.Path.home() / "wasm") / "emsdk/upstream/bin")


def read_engine(engine):
    whole = Wasm((engine / "swipl-web.wasm").read_bytes())
    whole.names, unnamed = read_symbols(engine / "swipl-web.js.symbols", whole)
    defined = sorted(n for i, n in whole.names.items() if i >= whole.imported and n not in unnamed)
    digest = hashlib.sha256("\n".join(defined).encode()).hexdigest()
    return whole, unnamed, defined, f"# functions: {len(defined)}, sha256 {digest}"


def main():
    args = sys.argv[1:]
    update = args[:1] == ["--update-upfront"]
    args = args[update:]
    if len(args) != 2:
        sys.exit(__doc__.split("\n\n")[3])
    engine, client = map(pathlib.Path, args)
    state = client / "crosswordsmith.prc"
    tools = find_tools()
    for f in [state, tools / "wasm-split", tools / "wasm-opt"] + [
            engine / f"swipl-web.{ext}" for ext in ("js", "wasm", "data", "js.symbols")]:
        if not f.exists():
            fail(f"missing {f}")
    whole, unnamed, defined, functions = read_engine(engine)
    with tempfile.TemporaryDirectory(prefix="split-wasm-") as tmp:
        split(engine, client, state, tools, whole, unnamed, defined, functions, update, pathlib.Path(tmp))


def split(engine, client, state, tools, whole, unnamed, defined, functions, update, tmp):
    names, profile = whole.names, HERE / "split-profile.mjs"
    if update:
        size = (len(whole.bodies) + 7) // 8
        if COVERAGE_AT + size > 1024:                # Emscripten's data starts at 1024
            fail(f"{len(whole.bodies)} functions do not fit in the coverage area")
        (tmp / "instrumented.wasm").write_bytes(whole.instrumented())
        print("  profiling the up-front functions (a few minutes)...", flush=True)
        bits = bytes.fromhex(run("node", "--expose-gc", profile, "record", engine / "swipl-web.js",
                                 tmp / "instrumented.wasm", state, engine, size).strip())
        ran = {names[whole.imported + i] for i in range(len(whole.bodies)) if bits[i // 8] >> i % 8 & 1}
        header = [line for line in LIST.read_text().splitlines() if line.startswith("#") and not line.startswith("# functions:")]
        LIST.write_text("\n".join(header + [functions] + sorted(ran - unnamed)) + "\n")
        print(f"  wrote {LIST}: {len(ran - unnamed)} functions")

    upfront = read_list(LIST.read_text(), defined, functions) | unnamed
    first, second = run_split(tools, tmp, whole, upfront)
    before, after = check_files(whole, first, second, upfront)

    for wasm, name in zip((first, second), FILES):
        (tmp / name).write_bytes(wasm.rebuild())     # without the name section
        (tmp / f"{name}.symbols").write_text("".join(
            f"{i}:{n}\n" for i, n in sorted(wasm.names.items()) if n not in unnamed))
    print(run("node", profile, "check", engine / "swipl-web.js", engine / "swipl-web.wasm",
              tmp / "swipl-web.wasm", tmp / "swipl-web.deferred.wasm", state, engine, tmp / "1.wasm.placeholders").rstrip())
    for name in FILES:
        for f in (name, f"{name}.symbols"):
            (client / f).write_bytes((tmp / f).read_bytes())
    print(f"  split wasm: {len(whole.data)} bytes -> {(tmp / 'swipl-web.wasm').stat().st_size} up front ({len(upfront)} functions) + "
          f"{(tmp / 'swipl-web.deferred.wasm').stat().st_size} deferred ({len(second.bodies)}); "
          f"{INTERPRETER} locals {before} -> {after}")


if __name__ == "__main__":
    main()
