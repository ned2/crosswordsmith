#!/usr/bin/env bash
# build-wasm.sh — reproducible build of the crosswordsmith browser bundle.
#
# Turns the prose recipe in docs/plans/wasm-browser-deployment.md §2 into one
# runnable script. It (0) activates emsdk, (1) stages zlib into $WASM_HOME,
# (2) builds swipl-web from our pinned swipl-devel commit (cloning it first on
# a cold runner) with the crosswordsmith-web package profile (pins.sh
# $WASM_PACKAGE_LIST, payload plan Phase 3), (2.6) relinks the browser image
# against the minimal preload keep-list + static-extension list (Phases 2+3),
# (3) copies the .js and .data into wasm/client/, (4) qcompiles the app
# into wasm/client/crosswordsmith.qlf using the *wasm* swipl (correct pointer
# size), saves the state the worker boots from (4b), splits the .wasm into an
# up-front and a deferred file (4c), and (5) stamps build-manifest.json + content-hashed artifact names
# (provenance — see wasm/build/stamp-manifest.sh).
#
# Everything it produces under wasm/client/ is gitignored (see .gitignore) — the
# repo tracks this recipe, not the ~1.8 MB of binaries.
#
# First run took a couple of minutes for configure (hundreds of cross-compile
# probes) + ~600 compile steps. Re-runs skip already-staged deps.
#
# Usage:
#   wasm/build/build-wasm.sh            # full build (verifies the swipl-devel pin)
#   SWIPL_ALLOW_CHECKOUT=1 …            # allow the script to `git checkout` the pin
#   SWIPL_ALLOW_DIRTY=1 …               # build despite a dirty swipl-devel tree
#   WASM_HOME=… SWIPL_SRC=… …          # override locations
#   SWIPL_REPO_URL=…                    # remote for the cold-runner clone
set -euo pipefail

# --- configuration (override via env) ---------------------------------------
: "${WASM_HOME:=$HOME/wasm}"                 # staging prefix for cross-compiled deps
: "${SWIPL_SRC:=$HOME/src/swipl-devel}"      # the swipl-devel checkout to build from

# repo root = two levels up from this script (wasm/build/ -> repo root)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"

# every supply-chain pin (SWIPL_COMMIT, EMSDK/ZLIB versions + hashes) and the
# crosswordsmith-web package/static-extension profile live in pins.sh — one
# source of truth shared with stamp-manifest.sh.
# shellcheck disable=SC1091
source "$SCRIPT_DIR/pins.sh"
CLIENT_DIR="$REPO_ROOT/wasm/client"
BUILD_DIR="$SWIPL_SRC/build.wasm"

log() { printf '\n\033[1;36m== %s\033[0m\n' "$*"; }

# supply-chain guards (submodule/dirty-tree/emcc/pin asserts) live in a
# sourced helper so each is unit-testable in ~1s without the ~600-step ninja
# build. See docs/plans/wasm-supply-chain-hardening.md.
# shellcheck disable=SC1091
source "$SCRIPT_DIR/verify-pin.sh"
# stable_node: node without the builder's own environment
# shellcheck disable=SC1091
source "$SCRIPT_DIR/stable-env.sh"

# --- 0. toolchain: emsdk -----------------------------------------------------
log "0. emsdk $EMSDK_VERSION"
if [ ! -d "$WASM_HOME/emsdk" ]; then
  # --branch pins the repo tag too (emsdk tags per SDK version) — cosmetic
  # defense-in-depth; verify_emcc_version below is the load-bearing guard.
  git clone --branch "$EMSDK_VERSION" --depth 1 \
      https://github.com/emscripten-core/emsdk "$WASM_HOME/emsdk"
fi
( cd "$WASM_HOME/emsdk" && ./emsdk install "$EMSDK_VERSION" && ./emsdk activate "$EMSDK_VERSION" )
# shellcheck disable=SC1091
source "$WASM_HOME/emsdk/emsdk_env.sh"
# assert the ACTIVE compiler is the pinned one (the load-bearing emsdk guard —
# activation resolves the toolchain from the version number, not the repo HEAD).
verify_emcc_version "$EMSDK_VERSION"

# --- 1. stage wasm-side deps into $WASM_HOME --------------------------------
# zlib only: the SWI core links it (saved states / qlf are zip-packaged).
# pcre2 is gone with the pcre package (payload plan Phase 3) — nothing in the
# crosswordsmith-web package profile links it.
log "1. deps: zlib $ZLIB_VERSION -> $WASM_HOME"
if [ ! -f "$WASM_HOME/lib/libz.a" ]; then
  # fossils/ is the DURABLE path (the bare /zlib-… path serves only the current
  # release and 404s once superseded); -f fails on 4xx/5xx instead of saving an
  # HTML error body; download → sha256sum -c → extract (can't checksum a stream
  # already piped into tar); rm -rf first so we never extract over a dirty dir.
  ( cd "$WASM_HOME"
    rm -rf "zlib-$ZLIB_VERSION"
    curl -fsSL "https://zlib.net/fossils/zlib-$ZLIB_VERSION.tar.gz" \
      -o "zlib-$ZLIB_VERSION.tar.gz"
    echo "$ZLIB_SHA256  zlib-$ZLIB_VERSION.tar.gz" | sha256sum -c -
    tar xzf "zlib-$ZLIB_VERSION.tar.gz"
    rm -f "zlib-$ZLIB_VERSION.tar.gz"
    cd "zlib-$ZLIB_VERSION" && emconfigure ./configure --static --prefix="$WASM_HOME"
    EMCC_CFLAGS=-Wno-deprecated-non-prototype emmake make && emmake make install )
else
  echo "  libz.a present — skip"
fi
# --- 2. build swipl-web from OUR pinned commit ------------------------------
log "2. swipl-web from $SWIPL_SRC @ $SWIPL_COMMIT (packages: $WASM_PACKAGE_LIST)"
# Cold runner / standalone CI (Batch 2): when $SWIPL_SRC is absent, clone the
# pin + init the WASM submodules (never mutates a pre-existing tree).
bootstrap_swipl_src "$SWIPL_SRC" "$SWIPL_COMMIT"
# Supply-chain guards (all read-only unless SWIPL_ALLOW_CHECKOUT=1), each in
# verify-pin.sh so they unit-test in ~1s without the ninja build:
#  1. superproject at the pin (won't move a shared HEAD unless allowed);
#  2. clean tree FIRST, so a dirty superproject is caught before submodule checks
#     (SWIPL_ALLOW_DIRTY=1 overrides for intentional local hacking);
#  3. the WASM-compiled submodules (pins.sh $WASM_SUBMODULES) at the
#     superproject's recorded gitlinks.
verify_superproject_pin "$SWIPL_SRC" "$SWIPL_COMMIT"
verify_clean_tree "$SWIPL_SRC"
verify_submodules "$SWIPL_SRC"
mkdir -p "$BUILD_DIR" && cd "$BUILD_DIR"
# The same source must give the same files in every checkout and on every
# machine, and none may carry the builder's folder names (README, "Same files
# everywhere"). For the C side:
#  - SWI-Prolog compiles the build date and time in: take the pinned commit's.
#  - __FILE__ names the source folder: -fmacro-prefix-map gives it a fixed name.
#  - the install prefix is compiled in too, although nothing is installed.
# For SWI-Prolog's boot file and library .qlf files, made by ninja below: start
# without the ones of an earlier build. The order of some of their tables
# follows what was loaded before, so an incremental rebuild gives other bytes.
SOURCE_DATE_EPOCH="$(git -C "$SWIPL_SRC" log -1 --format=%ct "$SWIPL_COMMIT")"
export SOURCE_DATE_EPOCH TZ=UTC LANG=en_US.UTF-8
unset LC_ALL LC_CTYPE LC_TIME LC_COLLATE LC_MESSAGES LC_NUMERIC LC_MONETARY LANGUAGE
if [ -d "$BUILD_DIR/home" ]; then
  find "$BUILD_DIR/home" -name '*.qlf' -type f -delete
  rm -f "$BUILD_DIR/home/boot.prc"
fi
# Direct emcmake instead of upstream's `../scripts/configure -y wasm`: the
# flags below ARE that preset (Release, find-root, USE_GMP=OFF, no docs/src;
# emcmake supplies the Emscripten toolchain file; the wasm binary
# self-bootstraps boot.prc + library qlf under node — no native friend), plus
# -DSWIPL_PACKAGE_LIST, which the preset cannot pass. Re-verify the flag set
# against scripts/configure's wasm case on every SWIPL_COMMIT bump.
# cmake honours an explicit SWIPL_PACKAGE_LIST cache var over its package-set
# assembly (cmake/PackageSelection.cmake) and auto-adds hard package deps
# (sgml, for clib+http) — no swipl-devel source is modified.
# NB: cmake 4.2.0–4.3.3 warns "does not support emscripten shared libraries" on
# every probe — harmless, the kernel links statically.
emcmake cmake -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_FIND_ROOT_PATH="$WASM_HOME" -DUSE_GMP=OFF \
  -DINSTALL_DOCUMENTATION=OFF -DINSTALL_PROLOG_SRC=OFF \
  -DCMAKE_C_FLAGS="-fmacro-prefix-map=$SWIPL_SRC=/swipl-build/src" \
  -DCMAKE_INSTALL_PREFIX=/swipl-build/install \
  -DSWIPL_PACKAGE_LIST="$WASM_PACKAGE_LIST" -G Ninja ..
ninja swipl-web

# --- 2.6 crosswordsmith-web profile image (payload plan Phases 2+3) ----------
# SWI's wasm build packs its ENTIRE library into swipl-web.data (~1 MB raw for
# ~250 KB actually reachable from the browser qlf) and statically links every
# plugin the configured packages compile. Rather than patching the pinned
# tree, replay the swipl-web link (extracted from ninja itself — not
# hand-maintained, so it always carries exactly the flags/objects of the full
# link it shadows; the grep asserts the expected --preload-file token so a
# cmake reshape fails loudly instead of silently shipping the wrong image)
# with three substitutions:
#   a. preload: the tracked keep-list (preload-profile.txt) assembled into a
#      CLEAN sibling dir (pruning the real wasm-preload/ in place is NOT an
#      option: install_in_wasm_preload() files are ninja outputs and any later
#      ninja run restores them mid-graph)              [Phase 2, .data]
#   b. static extensions: a static_packages.h generated from pins.sh
#      $WASM_STATIC_EXTENSIONS compiles a variant pl-load.c.o listed BEFORE
#      src/libswipl.a, so the linker never pulls the archive's full-registry
#      member; every plugin archive not in the keep-list is dropped from the
#      link inputs (their only referent was that registry)  [Phase 3, .wasm]
#   c. output: -o into the profile dir, RELATIVE to $BUILD_DIR: the file
#      packager writes this path into the .js (PACKAGE_NAME)
# plus one addition:
#   d. --emit-symbol-map: the release wasm has no name section, so a profile
#      shows only wasm-function[N]. The map (swipl-web.js.symbols: N:name per
#      line) resolves those indices. It is emitted by EVERY link, never by a
#      separate one, so the map always describes the exact wasm that ships;
#      it is a sidecar for profiling and is never deployed.
# and three size trims (wasm/README.md, "Link-time stubs"):
#   f. web-stubs.c, compiled with pl-load.c's flags and listed BEFORE
#      src/libswipl.a: stubs for zip writing (zlib deflate, minizip zip.c)
#      and the bisim/tai foreign predicates, so those archive members are
#      never pulled. The bisim/tai tables keep their exact name/arity/flags
#      (they feed the ABI signature): checked below against the pinned
#      PRED_DEFs, and the link fails on any wasm-ld signature mismatch.
#   g. EXPORTED_FUNCTIONS: only SWI's exports that prolog.js, the worker or
#      the SDK name, generated from those files at every build. Each export
#      is a dead-code root, and most of the 231 are never called from JS.
#   h. -Oz for the LINK only (wasm-opt + libc_optz); the objects stay -Os,
#      so this is not the parked -Oz recompile (X11).
# and two fixes, both listed BEFORE src/libswipl.a like (b) and (f):
#   i. web-alloc.c, SWI's pl-alloc.c compiled to keep its stacks in malloc()
#      memory. Emscripten cannot free the mmap()ed ones once they have been
#      trimmed.
#   j. web-gc.c, a copy of SWI's pl-gc.c with gc-space.patch applied: a garbage
#      collection could run out of local stack and corrupt memory.
# The full-registry node swipl.js is untouched: library qlfmake and the value
# goldens still get every plugin there.
log "2.6 profile image: crosswordsmith-web (preload keep-list + static extensions: $WASM_STATIC_EXTENSIONS)"
PROFILE_FILE="$REPO_ROOT/wasm/build/preload-profile.txt"
PRELOAD_SRC="$BUILD_DIR/src/wasm-preload"
PRELOAD_CW="$BUILD_DIR/src/wasm-preload-crosswordsmith-web"
PROFILE_OUT="$BUILD_DIR/src/profile-crosswordsmith-web"
PROFILE_INC="$BUILD_DIR/src/profile-crosswordsmith-web-inc"
rm -rf "$PRELOAD_CW" "$PROFILE_OUT" "$PROFILE_INC"
mkdir -p "$PRELOAD_CW" "$PROFILE_OUT" "$PROFILE_INC"
while IFS= read -r f; do
  case "$f" in ''|\#*) continue ;; esac
  if [ ! -f "$PRELOAD_SRC/$f" ]; then
    echo "preload profile FAILED: '$f' is in preload-profile.txt but not in $PRELOAD_SRC" >&2
    echo "  (stale profile after an SWI pin bump, or the staging step did not run)" >&2
    exit 1
  fi
  mkdir -p "$PRELOAD_CW/$(dirname "$f")"
  cp "$PRELOAD_SRC/$f" "$PRELOAD_CW/$f"
done < "$PROFILE_FILE"
# a2. trim the autoload INDEX.pl files to the libraries the image ships. The
# full index (983 entries, ~47 KB) is read as Prolog source at the first
# autoload of every start-up (~17 ms instrumented); an entry whose target file
# the image does not ship can never load anyway. Keeps every other entry, and
# re-checks that (wasm/build/trim-autoload-index.py). The app side is proven
# by wasm/test/autoload_closure.pl in make test-wasm.
python3 "$REPO_ROOT/wasm/build/trim-autoload-index.py" "$PRELOAD_CW"
# a3. store boot.prc uncompressed, with fixed zip timestamps. The deflated
# boot.prc defeats the transfer compression (brotli-11 of the deflated file
# ~117 KB vs ~99 KB of the stored one) and costs a zlib inflate of ~251 KB at
# every start-up; SWI's zip layer reads stored entries. The fixed timestamp
# also removes the per-reconfigure boot.prc zip timestamp from the .data, a
# known source of rebuild nondeterminism. Only this clean staging copy is
# rewritten; the pinned tree's boot.prc is untouched.
python3 -I "$REPO_ROOT/wasm/build/zip-store.py" "$PRELOAD_CW/boot.prc" '$prolog/state.qlf'
# a4. the .data tree. The browser boots from the app's saved state (step 4b,
# make-state.sh: SWI's boot code + library(wasm) + the app + its libraries, in
# one file the worker passes as -x), so the .data keeps only what that state
# still reads from the file system: ABI and the trimmed autoload INDEX.pl files
# (lazy autoloads resolve through them, to modules already in the state).
# $PRELOAD_CW stays complete: it is the home the state is saved from.
PRELOAD_DATA="$BUILD_DIR/src/wasm-preload-crosswordsmith-web-data"
rm -rf "$PRELOAD_DATA"
mkdir -p "$PRELOAD_DATA"
data_files=0
while IFS= read -r f; do
  mkdir -p "$PRELOAD_DATA/$(dirname "$f")"
  cp "$PRELOAD_CW/$f" "$PRELOAD_DATA/$f"
  data_files=$((data_files + 1))
done < <(cd "$PRELOAD_CW" && find . -type f \( -name ABI -o -name INDEX.pl \) | sed 's#^\./##' | sort)
if [ "$data_files" -ne 4 ]; then
  echo "profile image FAILED: expected ABI + 3 INDEX.pl for the .data, found $data_files" >&2
  exit 1
fi

# b1. the trimmed static-extension registry (same shape cmake's
# write_static_extensions emits into src/static_packages.h)
{ for e in $WASM_STATIC_EXTENSIONS; do echo "extern void install_$e(void);"; done
  echo
  echo "static_extension static_extensions[] = {"
  for e in $WASM_STATIC_EXTENSIONS; do echo "  { \"$e\", install_$e },"; done
  echo "  { NULL, NULL }"
  echo "};"
} > "$PROFILE_INC/static_packages.h"

# b2. compile the variant pl-load.c.o against it: take the real compile
# command from ninja, front-run the include path, retarget the output.
CC_CMD="$(cd "$BUILD_DIR" && ninja -t commands src/CMakeFiles/swiplobjs.dir/pl-load.c.o | tail -n1)"
if [ -z "$CC_CMD" ] || [[ "$CC_CMD" != *" -I"* ]]; then
  echo "profile image FAILED: could not extract the pl-load.c.o compile command" >&2
  exit 1
fi
CC_CMD="${CC_CMD/ -I/ -I$PROFILE_INC -I}"
CC_CMD="${CC_CMD//src\/CMakeFiles\/swiplobjs.dir\/pl-load.c.o/$PROFILE_INC/pl-load.c.o}"
( cd "$BUILD_DIR" && bash -c "$CC_CMD" )
[ -f "$PROFILE_INC/pl-load.c.o" ] || { echo "profile image FAILED: no variant pl-load.c.o" >&2; exit 1; }

# f1. web-stubs.c's bisim/tai tables must list exactly the pinned PRED_DEF
# name/arity pairs, in order, each with flags 0 (the ABI signature hashes
# them). A pin bump that changes them fails here, not at boot.
for t in "bisim:$SWIPL_SRC/src/pl-bisim.c" "tai:$SWIPL_SRC/src/os/pl-tai.c"; do
  id="${t%%:*}"; src="${t#*:}"
  want="$(sed -n "/^BeginPredDefs($id)/,/^EndPredDefs/p" "$src" \
          | sed -nE 's/^ *PRED_DEF\(("[^"]*"), *([0-9]+), *[A-Za-z_0-9]+, *0\).*/\1 \2/p')"
  want_n="$(sed -n "/^BeginPredDefs($id)/,/^EndPredDefs/p" "$src" | grep -c 'PRED_DEF')"
  have="$(sed -n "/PL_predicates_from_$id\[\]/,/^};/p" "$SCRIPT_DIR/web-stubs.c" \
          | sed -nE 's/^ *STUB\(("[^"]*"), *([0-9]+)\).*/\1 \2/p')"
  if [ -z "$want" ] || [ "$(echo "$want" | wc -l)" -ne "$want_n" ] || [ "$want" != "$have" ]; then
    echo "profile image FAILED: web-stubs.c's $id table differs from $src's PRED_DEFs (or a flag is not 0)" >&2
    diff <(echo "$want") <(echo "$have") >&2 || true
    exit 1
  fi
done
# f2. compile web-stubs.c with pl-load.c's exact flags (same include paths,
# so SWI-Prolog.h and minizip/zip.h are the pinned ones)
STUB_CMD="$(cd "$BUILD_DIR" && ninja -t commands src/CMakeFiles/swiplobjs.dir/pl-load.c.o | tail -n1)"
case "$STUB_CMD" in
  *" $SWIPL_SRC/src/pl-load.c"*) ;;
  *) echo "profile image FAILED: the pl-load.c compile command does not name $SWIPL_SRC/src/pl-load.c" >&2; exit 1 ;;
esac
STUB_CMD="${STUB_CMD//src\/CMakeFiles\/swiplobjs.dir\/pl-load.c.o/$PROFILE_INC/web-stubs.c.o}"
STUB_CMD="${STUB_CMD/ $SWIPL_SRC\/src\/pl-load.c/ $SCRIPT_DIR/web-stubs.c}"
rm -f "$PROFILE_INC/web-stubs.c.o"
( cd "$BUILD_DIR" && bash -c "$STUB_CMD" )
[ -f "$PROFILE_INC/web-stubs.c.o" ] || { echo "profile image FAILED: no web-stubs.c.o" >&2; exit 1; }

# i. compile web-alloc.c (pl-alloc.c without mmap()ed stacks; the file says
# why) with pl-alloc.c's exact flags
ALLOC_CMD="$(cd "$BUILD_DIR" && ninja -t commands src/CMakeFiles/swiplobjs.dir/pl-alloc.c.o | tail -n1)"
case "$ALLOC_CMD" in
  *" -I"*" $SWIPL_SRC/src/pl-alloc.c"*) ;;
  *) echo "profile image FAILED: the pl-alloc.c compile command does not name $SWIPL_SRC/src/pl-alloc.c" >&2; exit 1 ;;
esac
ALLOC_CMD="${ALLOC_CMD/ -I/ -I$SWIPL_SRC/src -I}"
ALLOC_CMD="${ALLOC_CMD//src\/CMakeFiles\/swiplobjs.dir\/pl-alloc.c.o/$PROFILE_INC/web-alloc.c.o}"
ALLOC_CMD="${ALLOC_CMD/ $SWIPL_SRC\/src\/pl-alloc.c/ $SCRIPT_DIR/web-alloc.c}"
rm -f "$PROFILE_INC/web-alloc.c.o"
( cd "$BUILD_DIR" && bash -c "$ALLOC_CMD" )
[ -f "$PROFILE_INC/web-alloc.c.o" ] || { echo "profile image FAILED: no web-alloc.c.o" >&2; exit 1; }

# j. compile a copy of pl-gc.c with gc-space.patch applied (the file says why)
# with pl-gc.c's exact flags. No fuzz: a pin whose pl-gc.c differs here fails.
GC_COPY="$PROFILE_INC/web-gc.c"
cp "$SWIPL_SRC/src/pl-gc.c" "$GC_COPY"
chmod u+w "$GC_COPY"
patch --fuzz=0 --no-backup-if-mismatch -s "$GC_COPY" < "$SCRIPT_DIR/gc-space.patch" || {
  echo "profile image FAILED: gc-space.patch does not apply to $SWIPL_SRC/src/pl-gc.c (pin bump? it may have the fix)" >&2
  exit 1
}
GC_CMD="$(cd "$BUILD_DIR" && ninja -t commands src/CMakeFiles/swiplobjs.dir/pl-gc.c.o | tail -n1)"
case "$GC_CMD" in
  *" -I"*" $SWIPL_SRC/src/pl-gc.c"*) ;;
  *) echo "profile image FAILED: the pl-gc.c compile command does not name $SWIPL_SRC/src/pl-gc.c" >&2; exit 1 ;;
esac
GC_CMD="${GC_CMD/ -I/ -I$SWIPL_SRC/src -I}"
GC_CMD="${GC_CMD//src\/CMakeFiles\/swiplobjs.dir\/pl-gc.c.o/$PROFILE_INC/web-gc.c.o}"
GC_CMD="${GC_CMD/ $SWIPL_SRC\/src\/pl-gc.c/ $GC_COPY}"
( cd "$BUILD_DIR" && bash -c "$GC_CMD" )
[ -f "$PROFILE_INC/web-gc.c.o" ] || { echo "profile image FAILED: no web-gc.c.o" >&2; exit 1; }

# g1. the trimmed export list: the exports.json entries named (as _X, 'X' or
# X) by prolog.js, the worker or the SDK, plus PL_initialise
python3 -I - "$SWIPL_SRC/src/wasm/exports.json" "$PROFILE_INC/exports-web.json" \
  "$SWIPL_SRC/src/wasm/prolog.js" "$CLIENT_DIR/worker.src.js" "$REPO_ROOT/wasm/sdk/crosswordsmith.mjs" <<'PY'
import json, re, sys
full = json.load(open(sys.argv[1]))
text = "\n".join(open(f).read() for f in sys.argv[3:])
def named(e):
    bare = e[1:]      # an export is "_" + its C name
    return re.search(r"(?<![A-Za-z0-9_])_?" + re.escape(bare) + r"(?![A-Za-z0-9_])", text)
keep = [e for e in full if e == "_PL_initialise" or named(e)]
if len(keep) < 40 or len(keep) == len(full):
    sys.exit(f"profile image FAILED: the export trim kept {len(keep)} of {len(full)} - prolog.js shape changed?")
json.dump(keep, open(sys.argv[2], "w"), indent=1)
print(f"  exports: {len(keep)} of {len(full)} (named by prolog.js / worker / SDK)")
PY

LINK_CMD="$(cd "$BUILD_DIR" && ninja -t commands swipl-web \
            | grep -F -- "--preload-file $PRELOAD_SRC@swipl" | tail -n1)"
if [ -z "$LINK_CMD" ]; then
  echo "profile image FAILED: could not extract the swipl-web link command" >&2
  echo "  (expected a ninja command containing '--preload-file $PRELOAD_SRC@swipl')" >&2
  exit 1
fi
LINK_CMD="${LINK_CMD/--preload-file $PRELOAD_SRC@swipl/--preload-file $PRELOAD_DATA@swipl}"
# (c) + (d). The flag rides on the -o token: ninja's command ends in "&& :",
# so anything appended to the whole string would go to ":", not to emcc.
LINK_CMD="${LINK_CMD/-o src\/swipl-web.js/-o ${PROFILE_OUT#"$BUILD_DIR/"}/swipl-web.js --emit-symbol-map -Oz}"
LINK_CMD="${LINK_CMD/ src\/libswipl.a/ $PROFILE_INC/pl-load.c.o $PROFILE_INC/web-stubs.c.o $PROFILE_INC/web-alloc.c.o $PROFILE_INC/web-gc.c.o src/libswipl.a}"
# (g) the trimmed export list
EXPORTS_TOKEN="EXPORTED_FUNCTIONS=@$SWIPL_SRC/src/wasm/exports.json"
case " $LINK_CMD " in
  *" $EXPORTS_TOKEN "*) LINK_CMD="${LINK_CMD/ $EXPORTS_TOKEN / EXPORTED_FUNCTIONS=@$PROFILE_INC/exports-web.json }" ;;
  *) echo "profile image FAILED: '$EXPORTS_TOKEN' not in the link command - shape changed?" >&2; exit 1 ;;
esac
# (e) no LZ4 for the .data: Emscripten's LZ4 chunks compress badly under the
# transfer compression (brotli-11 ~172 KB with LZ4 vs ~137 KB without plus
# the stored boot.prc, at the 11.1.2 pin) and are decoded in JS on every
# read. The HTTP layer compresses the .data instead.
case " $LINK_CMD " in
  *" -s LZ4=1 "*) LINK_CMD="${LINK_CMD/ -s LZ4=1 / }" ;;
  *) echo "profile image FAILED: '-s LZ4=1' not in the link command - shape changed?" >&2; exit 1 ;;
esac

# b3. keep only the plugin archives in $WASM_STATIC_EXTENSIONS; a plugin whose
# registry entry is gone has no referent and would only bloat the wasm. Token
# filter (the ninja command has no quoted arguments), and count what we drop
# so a cmake reshape that renames archives fails loudly.
TRIMMED_CMD=""
dropped=0
for tok in $LINK_CMD; do
  case "$tok" in
    packages/*.a)
      base="$(basename "$tok" .a)"
      keep=0
      for e in $WASM_STATIC_EXTENSIONS; do [ "$base" = "$e" ] && keep=1; done
      if [ "$keep" = 1 ]; then TRIMMED_CMD+=" $tok"; else dropped=$((dropped+1)); fi
      ;;
    *) TRIMMED_CMD+=" $tok" ;;
  esac
done
LINK_CMD="${TRIMMED_CMD# }"
if [ "$dropped" -eq 0 ]; then
  echo "profile image FAILED: no plugin archive was dropped — link command shape changed?" >&2
  exit 1
fi
( cd "$BUILD_DIR" && bash -c "$LINK_CMD" ) 2>&1 | tee "$PROFILE_OUT/link.log"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "profile image FAILED: link" >&2; exit 1; }
for a in swipl-web.js swipl-web.wasm swipl-web.data swipl-web.js.symbols; do
  [ -f "$PROFILE_OUT/$a" ] || { echo "profile image FAILED: link produced no $a" >&2; exit 1; }
done
# (f) guards: a mismatched stub prototype links as a TRAPPING stub, and a
# member still linked means the stubs no longer shadow it
if grep -q "signature mismatch" "$PROFILE_OUT/link.log"; then
  echo "profile image FAILED: wasm-ld signature mismatch (web-stubs.c prototypes?)" >&2; exit 1
fi
for sym in deflate_slow _tr_flush_block zipOpen3 pl_term_minimal2_va pl_stamp_date_time3_va caltime_utc strftime; do
  if grep -q ":$sym\$" "$PROFILE_OUT/swipl-web.js.symbols"; then
    echo "profile image FAILED: $sym is still linked - web-stubs.c no longer shadows its archive member" >&2; exit 1
  fi
done
for sym in swi_tmp_free swi_stack_free __mmap __munmap; do
  if grep -q ":$sym\$" "$PROFILE_OUT/swipl-web.js.symbols"; then
    echo "profile image FAILED: $sym is linked - web-alloc.c no longer replaces every use (see that file)" >&2; exit 1
  fi
done
for sym in tmp_malloc tmp_free; do     # the names above are still SWI's
  grep -q ":$sym\$" "$PROFILE_OUT/swipl-web.js.symbols" \
    || { echo "profile image FAILED: $sym is not linked - pl-alloc.c shape changed?" >&2; exit 1; }
done
echo "  profile image: $(wc -c < "$PROFILE_OUT/swipl-web.wasm" | tr -d ' ') bytes wasm, $(wc -c < "$PROFILE_OUT/swipl-web.data" | tr -d ' ') bytes data ($dropped plugin archives dropped)"

# --- 3. copy the web artifacts into wasm/client -----------------------------
# The PROFILE image is what ships; the full-image swipl-web.{js,wasm,data}
# stay in $BUILD_DIR/src/ as the SWI-default build (diagnostics, comparison).
# The .wasm and its symbol map are not copied: step 4c writes them, split.
log "3. artifacts (crosswordsmith-web profile) -> $CLIENT_DIR"
cp "$PROFILE_OUT/swipl-web.js"   "$CLIENT_DIR/"
cp "$PROFILE_OUT/swipl-web.data" "$CLIENT_DIR/"

# --- 4. qcompile the app to crosswordsmith.qlf (WASM word size) -------------
# CRITICAL: produce the qlf with the wasm build's own swipl (run under node), not
# native swipl — a native x86-64 qlf encodes 64-bit VM variants/offsets and would
# load-and-misbehave under wasm32. include(user) folds all seven project modules
# into one self-contained file (no source tree needed at runtime). NODERAWFS lets
# node read the sources by absolute path.
# NB: qcompile writes the .qlf ALONGSIDE ITS SOURCE — i.e. $CLIENT_DIR/solve_browser.qlf
# (basename from the source, independent of CWD) — so rename it in place. (Earlier
# recipes cp'd from $BUILD_DIR/src, which never existed; caught by a clean rebuild.)
log "4. qcompile -> $CLIENT_DIR/crosswordsmith.qlf"
stable_node "$BUILD_DIR/src/swipl.js" \
  -g "qcompile('$CLIENT_DIR/solve_browser.pl', [include(user)]), halt" \
  -t 'halt(1)'
mv "$CLIENT_DIR/solve_browser.qlf" "$CLIENT_DIR/crosswordsmith.qlf"

# --- 4b. the saved state the worker boots from (crosswordsmith.prc) ---------
# boot.prc + library(wasm) + the app .qlf and its libraries, saved as one
# runtime-class state by the wasm swipl under node, from the image's preload
# tree, then smoke-tested against the .data tree (make-state.sh). The .qlf
# stays a build product (the state is made from it) but is no longer shipped.
log "4b. saved state -> $CLIENT_DIR/crosswordsmith.prc"
"$SCRIPT_DIR/make-state.sh" "$BUILD_DIR/src/swipl.js" "$PRELOAD_CW" \
  "$CLIENT_DIR/crosswordsmith.qlf" "$CLIENT_DIR/crosswordsmith.prc" "$PRELOAD_DATA" "$PROFILE_OUT"

# --- 4c. split the .wasm ------------------------------------------------------
# swipl-web.wasm keeps the C functions that start-up and ordinary requests run
# (split-upfront.txt); swipl-web.deferred.wasm gets the rest, which the worker
# loads later. After the state: the split is checked against it.
log "4c. split wasm -> $CLIENT_DIR/swipl-web{,.deferred}.wasm"
WASM_HOME="$WASM_HOME" python3 -I "$SCRIPT_DIR/split-wasm.py" "$PROFILE_OUT" "$CLIENT_DIR"

# --- 5. provenance: build-manifest.json + content-hashed names ---------------
# Ties the outputs together (buildId, per-artifact sha256, swipl commit +
# submodule SHAs, toolchain pins), emits <stem>.<sha256:12><ext> copies, and
# writes the deployable worker.js from worker.src.js with those hashed names
# stamped in — a CDN redeploy can no longer pair a new js with a long-cached
# stale wasm/qlf, and the worker needs no manifest request to find them.
log "5. provenance -> $CLIENT_DIR/build-manifest.json"
CLIENT_DIR="$CLIENT_DIR" SWIPL_SRC="$SWIPL_SRC" PRELOAD_PROFILE=crosswordsmith-web \
  "$SCRIPT_DIR/stamp-manifest.sh"

# --- 6. nothing published names this machine's folders ------------------------
log "6. no build paths in the published files"
for p in "$SWIPL_SRC" "$REPO_ROOT" "$WASM_HOME" "$(cd "$SWIPL_SRC" && pwd -P)" \
         "$(cd "$REPO_ROOT" && pwd -P)" "$(cd "$WASM_HOME" && pwd -P)" "${HOME%/}/"; do
  if [ "$p" = / ]; then continue; fi          # no home folder to look for
  if grep -alF -- "$p" "$CLIENT_DIR"/build-manifest.json "$CLIENT_DIR"/worker.js \
       "$CLIENT_DIR"/worker.[0-9a-f]*.js "$CLIENT_DIR"/swipl-web.[0-9a-f]*.{js,wasm,data} \
       "$CLIENT_DIR"/crosswordsmith.[0-9a-f]*.prc "$CLIENT_DIR"/THIRD_PARTY_NOTICES.md; then
    echo "build FAILED: the files above contain the build path $p" >&2
    exit 1
  fi
done
echo "  none"

log "done — serve wasm/client/ (see wasm/README.md) and open the page."
