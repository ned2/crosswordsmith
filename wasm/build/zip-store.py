#!/usr/bin/env python3
"""zip-store.py - rewrite a zip (an SWI resource archive: boot.prc, a saved
state) in place with STORED entries and a fixed 1980-01-01 timestamp.

Why: the engine archives are served compressed by the HTTP layer, and a
deflated archive defeats that compression (brotli-11 of the stored archive is
much smaller than of the deflated one) and costs a zlib inflate at every
start-up. SWI's zip layer reads stored entries. The fixed timestamp makes the
bytes independent of when the archive was built.

Usage: zip-store.py ARCHIVE [REQUIRED_ENTRY...]
Fails if a REQUIRED_ENTRY is missing or the rewritten archive does not re-read.
"""
import io
import os
import stat
import sys
import zipfile


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: zip-store.py ARCHIVE [REQUIRED_ENTRY...]")
    path, required = sys.argv[1], sys.argv[2:]
    with zipfile.ZipFile(path) as zin:
        infos = zin.infolist()
        names = {i.filename for i in infos}
        for r in required:
            if r not in names:
                sys.exit(f"zip-store FAILED: no {r} in {path}")
        out = io.BytesIO()
        with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_STORED) as zout:
            for i in infos:
                zi = zipfile.ZipInfo(i.filename, date_time=(1980, 1, 1, 0, 0, 0))
                zi.compress_type = zipfile.ZIP_STORED
                zi.external_attr = i.external_attr
                zi.create_system = i.create_system
                zout.writestr(zi, zin.read(i.filename))
    data = out.getvalue()
    with zipfile.ZipFile(io.BytesIO(data)) as check:
        if check.testzip() is not None:
            sys.exit(f"zip-store FAILED: {path} does not re-read")
    mode = os.stat(path).st_mode
    if not mode & stat.S_IWUSR:
        os.chmod(path, mode | stat.S_IWUSR)
    with open(path, "wb") as f:
        f.write(data)
    print(f"  {os.path.basename(path)} stored uncompressed: {len(data)} bytes")


if __name__ == "__main__":
    main()
