#!/usr/bin/env python3
"""trim-autoload-index.py - trim the autoload INDEX.pl files of a preload tree
to the libraries that tree actually ships.

SWI's library INDEX.pl lists every autoloadable predicate of the WHOLE
library (983 entries at the 11.1.2 pin), and the browser image reads it as
Prolog source on its first autoload, every start-up (~17 ms instrumented),
although the crosswordsmith-web profile ships about 20 of those libraries.
An entry whose target file is not in the image can never load: autoloading
it fails with a missing-file error. Dropping exactly those entries keeps
every entry the autoloader could ever act on, so autoloading resolves
exactly as before (only the error for a never-loadable predicate changes,
from a missing source file to an unknown procedure).

Usage: trim-autoload-index.py PRELOAD_DIR
Rewrites every INDEX.pl under PRELOAD_DIR in place. An entry is kept when
its File (resolved, as the autoloader does, against the INDEX.pl's own
directory) exists there as File.qlf or File.pl. Fails loudly on any line it
does not recognise, and re-checks the result: every shipped target keeps
all of its entries, and no kept entry has a missing target.
"""
import os
import re
import sys

ENTRY = re.compile(r"^index\((.*), ([a-z][A-Za-z0-9_]*), ([a-z][A-Za-z0-9_]*)\)\.$")


def target_exists(index_dir, name):
    return any(os.path.isfile(os.path.join(index_dir, name + ext)) for ext in (".qlf", ".pl"))


def trim(index_path):
    index_dir = os.path.dirname(index_path)
    with open(index_path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    kept, dropped, per_target = [], 0, {}
    in_comment = False
    for n, line in enumerate(lines, 1):
        stripped = line.strip()
        if in_comment or stripped.startswith("/*"):
            in_comment = "*/" not in stripped
            kept.append(line)
            continue
        if stripped == "":
            kept.append(line)
            continue
        m = ENTRY.match(stripped)
        if not m:
            sys.exit(f"trim-autoload-index: {index_path}:{n}: unrecognised line: {line!r}")
        target = m.group(3)
        per_target.setdefault(target, [0, 0])[0] += 1
        if target_exists(index_dir, target):
            kept.append(line)
            per_target[target][1] += 1
        else:
            dropped += 1
    # re-check: all-or-nothing per target, matching the files on disk
    for target, (total, k) in per_target.items():
        want = total if target_exists(index_dir, target) else 0
        if k != want:
            sys.exit(f"trim-autoload-index: {index_path}: {target} kept {k} of {total} entries (want {want})")
    with open(index_path, "w", encoding="utf-8") as f:
        f.write("\n".join(kept))
    shipped = sorted(t for t, (_, k) in per_target.items() if k)
    total = sum(t for t, _ in per_target.values())
    print(f"  {os.path.relpath(index_path)}: kept {total - dropped} of {total} entries "
          f"({len(shipped)} shipped targets: {' '.join(shipped)})")
    return total - dropped


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: trim-autoload-index.py PRELOAD_DIR")
    root = sys.argv[1]
    found = 0
    for d, _, files in sorted(os.walk(root)):
        if "INDEX.pl" in files:
            found += 1
            if trim(os.path.join(d, "INDEX.pl")) == 0:
                sys.exit(f"trim-autoload-index: {d}/INDEX.pl kept no entries - wrong PRELOAD_DIR?")
    if found == 0:
        sys.exit(f"trim-autoload-index: no INDEX.pl under {root}")


if __name__ == "__main__":
    main()
