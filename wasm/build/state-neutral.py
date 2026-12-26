#!/usr/bin/env python3
"""state-neutral.py - take the build machine out of a saved state: replace the
paths of the folders it was built in, and zero the file times it records.

SWI-Prolog saves the absolute path and modification time of every source file
in the state. Nothing in the browser reads them back from disk, but they
publish the builder's folder names and give the same source different bytes
(a new content-hashed name, a needless download) in every checkout.

The paths are length-prefixed, so this edits the format, not just the text
(pl-qlf.c at the pinned commit):
  integer   zigzag, 7 bits a byte, low bits first, 0x80 set on the last byte
  string    <integer length> <bytes>
  header    <magic> 0 <integer version> <integer signature> <string home>
  atom      3 <string>
  source    'F' <string path> <integer hash> <8-byte time> [suSU]
  clause's  9 [suSU] <atom path> <8-byte time>   (a lean state has none)
A path anywhere else, or one that does not parse as exactly one of these,
fails the build: after a pin bump, compare these lines with pl-qlf.c.

Usage: state-neutral.py STATE FROM=TO [FROM=TO...]     (rewrites STATE in place)
"""
import io
import re
import struct
import sys
import zipfile

ENTRY = "$prolog/state.qlf"
STATUS = b"suSU"


def fail(msg):
    sys.exit(f"state-neutral FAILED: {msg}")


def put_len(n):
    v, out = n << 1, bytearray()
    while v > 0x7F:
        out.append(v & 0x7F)
        v >>= 7
    out.append(v | 0x80)
    return bytes(out)


def int_end(b, i):
    """Index just past the integer that starts at i."""
    while not b[i] & 0x80:
        i += 1
    return i + 1


def lengths_before(b, end):
    """(start, length) of every way to read a string length that ends at `end`."""
    i = end - 1
    if i < 0 or not b[i] & 0x80:
        return
    v = b[i] & 0x7F
    while True:
        if not v & 1:                          # a length is never negative
            yield i, v >> 1
        i -= 1
        if i < 0 or end - i > 3 or b[i] & 0x80:
            return
        v = v << 7 | b[i]


def is_time(b, i):
    t = struct.unpack_from("<d", b, i)[0]
    return t == 0 or 1e8 < t < 1e11


def neutralise(b, maps):
    home_at = int_end(b, int_end(b, b.index(b"\0") + 1))
    out, pos, paths, times = bytearray(), 0, 0, 0

    def skip_time(at):
        nonlocal pos, times
        if not is_time(b, at):
            fail(f"no file time at offset {at}")
        out.extend(b[pos:at] + bytes(8))
        pos = at + 8
        times += 1

    # longest first: a folder may lie inside another one
    maps = sorted(maps, key=lambda m: -len(m[0]))
    for m in re.finditer(b"|".join(re.escape(f) for f, _ in maps), b):
        start = m.start()
        if start < pos:
            continue                           # inside the path just written
        found = []
        for at, n in lengths_before(b, start):
            tail = b[m.end():start + n]
            if (n >= len(m.group()) and start + n <= len(b)
                    and (not tail or tail[:1] == b"/")
                    and all(32 <= c < 127 for c in tail)
                    and (at == home_at or b[at - 1:at] in (b"\x03", b"F"))):
                found.append((at, n))
        if len(found) != 1:
            fail(f"{len(found)} ways to read the path at offset {start}: "
                 f"{b[max(start - 8, 0):start + 100]!r}")
        at, n = found[0]
        new = dict(maps)[m.group()] + b[m.end():start + n]
        out += b[pos:at] + put_len(len(new)) + new
        pos = start + n
        paths += 1
        if at != home_at and b[at - 1:at] == b"F":
            t = int_end(b, pos)
            skip_time(t)
            if b[t + 8] not in STATUS:
                fail(f"no file status at offset {t + 8}")
        elif b[at - 3:at - 2] == b"\x09" and b[at - 2] in STATUS and is_time(b, pos):
            skip_time(pos)
    out += b[pos:]
    if not times:
        fail("no source file record found - format changed?")
    for f, _ in maps:
        if f in out:
            fail(f"{f.decode()} is still in the state")
    return bytes(out), paths, times


def main():
    if len(sys.argv) < 3:
        sys.exit("usage: state-neutral.py STATE FROM=TO [FROM=TO...]")
    path, maps = sys.argv[1], []
    for a in sys.argv[2:]:
        old, sep, new = a.rpartition("=")
        if not (sep and old.startswith("/") and len(old) > 1 and new.startswith("/")):
            fail(f"not FROM=TO with absolute paths: {a}")
        if not (old.isascii() and old.isprintable()):
            fail(f"build in a folder with a plain ASCII path, not {old!r}")
        maps.append((old.rstrip("/").encode(), new.encode()))
    with zipfile.ZipFile(path) as z:
        infos = z.infolist()
        files = [(i, z.read(i)) for i in infos]
    if ENTRY not in [i.filename for i in infos]:
        fail(f"no {ENTRY} in {path}")
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_STORED) as z:
        for info, data in files:
            if info.filename == ENTRY:
                data, paths, times = neutralise(data, maps)
            z.writestr(info, data)
    with open(path, "wb") as f:
        f.write(archive.getvalue())
    print(f"  {paths} build paths replaced, {times} file times zeroed")


if __name__ == "__main__":
    main()
