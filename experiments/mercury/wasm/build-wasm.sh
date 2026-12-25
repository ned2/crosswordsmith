#!/bin/bash
# Mercury runtime + standard library + one version of the search -> WebAssembly.
#   ./build-wasm.sh [m2]       writes out/<NAME or version>.mjs and .wasm
# Reads the Mercury source tree; writes only under build/ and out/ here.
cd "$(dirname "$0")" || exit 1
v=${1:-m2}; name=${NAME:-$v}
SRC=${MERCURY_SRC:-$HOME/src/mercury/mercury-srcdist-22.01.9}
export PATH=$HOME/src/mercury/current/bin:$HOME/wasm/emsdk/upstream/emscripten:$PATH
source ~/wasm/emsdk/emsdk_env.sh >/dev/null 2>&1
OPT=${OPT:--O2}
mkdir -p build/lib build/app-$name out
# A copy, because quoted includes find the mercury_conf.h beside the including file.
[ -d build/runtime ] || cp -r "$SRC/runtime" build/runtime
# The native configuration, changed to 32-bit words.
sed -E 's/^#define MR_WORD_TYPE .*/#define MR_WORD_TYPE int/; s/^#define MR_BYTES_PER_WORD .*/#define MR_BYTES_PER_WORD 4/
s/^#define MR_BITS_PER_WORD .*/#define MR_BITS_PER_WORD 32/; s/^#define MR_INTEGER_LENGTH_MODIFIER .*/#define MR_INTEGER_LENGTH_MODIFIER ""/
s/^#define MR_INT_LEAST64_TYPE .*/#define MR_INT_LEAST64_TYPE long long/; s/^#define MR_INT_LEAST64_LENGTH_MODIFIER .*/#define MR_INT_LEAST64_LENGTH_MODIFIER "ll"/
s/^#define MR_LOW_TAG_BITS .*/#define MR_LOW_TAG_BITS 2/; s,^/\* #undef MR_BOXED_FLOAT \*/,#define MR_BOXED_FLOAT 1,; s,^/\* #undef MR_BOXED_INT64S \*/,#define MR_BOXED_INT64S 1,
/MR_HAVE_(SCHED|SIGCONTEXT|SIGINFO|SYS_UCONTEXT|UCONTEXT|MPROTECT|POSIX_SPAWN|SPAWN|DLOPEN|DLFCN|PC_|PTHREAD_SETAFF)/s/^#define.*//' \
    "$SRC/runtime/mercury_conf.h" | sed -E '/define +MR_(PC_ACCESS|CAN_GET_REGS|CAN_DO_PENDING_IO)/d' > build/runtime/mercury_conf.h
CF="$OPT -D_GNU_SOURCE -DNDEBUG -w -fno-strict-aliasing -DMR_HIGHLEVEL_CODE -DMR_CONSERVATIVE_GC -DMR_BOEHM_GC -DMR_TAGBITS=2 -DMR_PREGENERATED_DIST
    -Iarena -Ibuild/runtime -I$SRC/library -I$SRC/library/Mercury/mihs -I$SRC/library/Mercury/mhs -I$SRC/trace -I$SRC/robdd"
one() { o=$1; c=$2; shift 2; [ "$o" -nt "$c" ] || emcc "$@" -c "$c" -o "$o" 2> "$o.err" || { echo "FAILED $c"; head -5 "$o.err"; }; }
export -f one
for c in build/runtime/*.c "$SRC"/library/*.c arena/arena.c; do echo "build/lib/$(basename "$c" .c).o $c"; done |
    xargs -P 8 -L1 bash -c 'one "$0" "$1" '"$(echo $CF)"
# The search, compiled to C for the same portable grade.
case $v in m1*) dirs="src/m1 src/$v";; *) dirs="src/$v";; esac
for d in src/common $dirs; do cp -u ../$d/*.m build/app-$name/; done
( cd build/app-$name && rm -f *.c && mmc --make-short-interface *.m && mmc --make-interface *.m && mmc --make-optimization-interface *.m &&
  mmc --compile-to-c --grade hlc.gc --pregenerated-dist --no-reorder-conj --no-reorder-disj -O4 --intermodule-optimization $MFLAGS *.m &&
  mmc --grade hlc.gc --pregenerated-dist --output-link-command main >/dev/null; c2init --grade hlc.gc main.c $(ls *.c | grep -v main) > main_init.c ) > build/app-$name.log 2>&1 || { tail -20 build/app-$name.log; exit 1; }
for c in build/app-$name/*.c; do emcc $CF -Ibuild/app-$name -c $c -o ${c%.c}.o 2> ${c%.c}.err || { echo "FAILED $c"; head -8 ${c%.c}.err; exit 1; }; done
emcc $OPT build/app-$name/*.o build/lib/*.o -o out/$name.mjs -sMODULARIZE -sEXPORT_ES6 -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=4MB \
    ${LDEXTRA:--sNODERAWFS -sENVIRONMENT=node} && ls -l out/
