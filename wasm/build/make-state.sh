#!/usr/bin/env bash
# make-state.sh - build the browser engine's saved state, crosswordsmith.prc.
#
# The worker boots SWI-Prolog from this ONE file (`-x`) instead of boot.prc +
# use_module(library(wasm)) + consulting the app .qlf (and its 21 library
# .qlf files) one by one. A runtime-class state also skips start-up work the
# default boot path does (init-file, search-path and per-file checks). It holds
# exactly what the browser loads today: SWI's boot code, library(wasm), the app
# and its use_module closure. autoload(false) on purpose: autoload(true) would
# first materialise every explicit autoload/2 declaration of the loaded
# libraries (63 files at the 11.1.2 pin, most of them never shipped); with
# false, lazy autoloads resolve on first call as before, through the image's
# trimmed INDEX.pl (kept in the .data; the modules they name are in the state).
#
# The state is saved by the wasm build's own swipl under node (word-size
# specific, like the app .qlf), with --home pointed at the image's preload tree
# so it carries the same boot code and the same library .qlf files the image
# was built from. qsave itself (+ library(zip)) comes from the full build
# library and is saved along (~30 KB raw; qsave cannot leave itself out).
# goal(true)/toplevel(halt) are explicit: otherwise the state records the
# saving process's -g goal and re-runs it at every start. The archive is then
# stored uncompressed with a fixed timestamp (zip-store.py: the HTTP layer
# compresses it).
#
# Then it smoke-tests the state the way the browser runs it: --home pointed at
# DATA_HOME, a tree holding only what the .data ships, and browser_selftest.
#
# Usage: make-state.sh SWIPL_JS PRELOAD_HOME APP_QLF OUT DATA_HOME
set -euo pipefail
if [ $# -ne 5 ]; then
  echo "usage: make-state.sh SWIPL_JS PRELOAD_HOME APP_QLF OUT DATA_HOME" >&2
  exit 2
fi
SWIPL_JS="$1" PRELOAD_HOME="$2" APP_QLF="$3" OUT="$4" DATA_HOME="$5"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FULL_LIB="$(cd "$(dirname "$SWIPL_JS")/.." && pwd)/home/library"
for f in "$SWIPL_JS" "$PRELOAD_HOME/boot.prc" "$APP_QLF" "$FULL_LIB/qsave.pl"; do
  [ -e "$f" ] || { echo "make-state FAILED: missing $f" >&2; exit 1; }
done
[ -d "$DATA_HOME" ] || { echo "make-state FAILED: no data home $DATA_HOME" >&2; exit 1; }

TMP_STATE="$OUT.tmp"
rm -f "$TMP_STATE"
# qsave and zip resolve from the full library only AFTER the app is loaded
# (assertz: appended, so nothing the app loads can come from there).
node "$SWIPL_JS" --home="$PRELOAD_HOME" -q -f none -F none --no-packs \
  -g "use_module(library(wasm)),
      load_files('$APP_QLF', [silent(true)]),
      assertz(user:file_search_path(library, '$FULL_LIB')),
      use_module(library(qsave)),
      qsave_program('$TMP_STATE',
                    [ class(runtime), autoload(false), stand_alone(false),
                      foreign(no_save), init_file(none),
                      goal(true), toplevel(halt) ]),
      halt" \
  -t 'halt(1)' 2> >(grep -v 'library(shlib)\|qsave.pl:47' >&2)
[ -f "$TMP_STATE" ] || { echo "make-state FAILED: qsave produced no state" >&2; exit 1; }
python3 -I "$SCRIPT_DIR/zip-store.py" "$TMP_STATE" '$prolog/state.qlf' '$prolog/options.txt' >/dev/null
mv "$TMP_STATE" "$OUT"

# smoke test against the .data's own tree
out="$(node "$SWIPL_JS" --home="$DATA_HOME" -q -x "$OUT" \
        -g "use_module(library(wasm)), browser_selftest, halt" -t 'halt(1)' 2>&1)" || {
  echo "make-state FAILED: the state does not run against $DATA_HOME:" >&2
  echo "$out" >&2
  exit 1
}
case "$out" in
  *"dispatch OK"*) ;;
  *) echo "make-state FAILED: unexpected self-test output: $out" >&2; exit 1 ;;
esac
echo "  state $(basename "$OUT"): $(wc -c < "$OUT" | tr -d ' ') bytes (stored); self-test against the .data tree: OK"
