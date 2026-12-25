#!/bin/bash
# The browser-shaped build: ./build-web.sh -> out/web.mjs + out/web.wasm
cd "$(dirname "$0")" || exit 1
source ~/wasm/emsdk/emsdk_env.sh >/dev/null 2>&1
NAME=web ./build-wasm.sh m2 > build-web.log 2>&1 || { tail build-web.log; exit 1; }
# Start-up normally registers type tables for the whole library, which would link all
# of it. Only the application's modules need them here.
python3 - <<'PY'
import re
s = open('build/app-web/main_init.c').read()
app = {'main', 'base', 'pairs', 'search'}
s = re.sub(r'\{\s*extern void mercury__(\w+?)__(init|init_type_tables|init_debugger|write_out_proc_statics)\([^;]*;\s*mercury__\w+\([^;]*;\s*\}',
           lambda m: m.group(0) if m.group(1) in app else '', s)
open('build/app-web/main_init.c', 'w').write(s.replace('\nmain(int argc', '\nunused_main(int argc'))
PY
R="-D_GNU_SOURCE -DNDEBUG -w -fno-strict-aliasing -DMR_HIGHLEVEL_CODE -DMR_CONSERVATIVE_GC -DMR_BOEHM_GC -DMR_TAGBITS=2 -DMR_PREGENERATED_DIST -Iarena -Ibuild/runtime
   -I$HOME/src/mercury/mercury-srcdist-22.01.9/library -I$HOME/src/mercury/mercury-srcdist-22.01.9/library/Mercury/mihs -Ibuild/app-web"
emcc -O2 $R -c build/app-web/main_init.c -o build/app-web/main_init.o && emcc -O2 $R -c web.c -o build/app-web/web.o || exit 1
emcc ${OPT:--Os} build/app-web/*.o build/lib/*.o -o out/web.mjs --no-entry -sMODULARIZE -sEXPORT_ES6 -sALLOW_MEMORY_GROWTH \
    -sSTACK_SIZE=1MB -sENVIRONMENT=web,worker,node -sFILESYSTEM=0 -sMALLOC=emmalloc --closure 1 \
    -sEXPORTED_RUNTIME_METHODS=ccall 2>&1 | grep -v warning | head -20
for f in out/web.mjs out/web.wasm; do printf '%-14s %8d bytes  gzip %7d  brotli %7d\n' $f $(stat -c %s $f) $(gzip -9c $f | wc -c) $(node -e 'process.stdout.write(String(require("zlib").brotliCompressSync(require("fs").readFileSync(process.argv[1])).length))' $f); done
