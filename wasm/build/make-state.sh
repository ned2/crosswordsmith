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
# was built from. goal(true)/toplevel(halt) are explicit: otherwise the state
# records the saving process's -g goal and re-runs it at every start. The
# archive is then stored uncompressed with a fixed timestamp (zip-store.py:
# the HTTP layer compresses it).
#
# A LEAN state: qsave is the pinned library/qsave.pl with qsave-lean.patch
# applied (patch --fuzz=0: a pin bump that moves its context fails here), and
# saves with obfuscate(true) (clauses without source positions; the patch's
# no-op identifier hook means nothing is renamed). Left out, about 21% of the
# raw state at the 11.1.2 pin:
#   - clause line/file info (only clause_property/2 and debugger listings
#     used it; error envelopes are built from error(Formal, Context));
#   - redundant per-predicate directives: nodebug where the qlf predicate
#     header or the C core already sets it, '$predefine_foreign' for C
#     builtins;
#   - qsave itself and library(zip), except the two restore hooks the state's
#     directives call, and multifile stub modules nothing uses (sandbox,
#     prolog_colour, prolog_clause, prolog_debug_tools, predicate_options).
# Checked after saving: those modules are absent, the restore hooks present,
# and app clauses carry no source position.
#
# A TRIMMED state: the SWI library predicates in state-drop.txt, which nothing
# can call, are left out too. state-trim.pl proves every entry again at each
# save and fails the build on one that is reachable or that the pinned
# SWI-Prolog does not have. After an intended change (pin bump, or app code
# that starts using such a predicate) rerun with --update-drop, which rewrites
# the list, and review its diff.
#
# A NEUTRAL state: state-neutral.py then replaces the paths of the folders it
# was built in with fixed ones and zeroes the file times, so the same source
# gives the same bytes in every checkout. The image tree must not be called
# /swipl, the browser's home: that changes which code start-up runs. Only the
# trimmed state is rewritten, so the replay below also proves that the
# rewrite changes no answer.
#
# Then it smoke-tests the state the way the browser runs it: --home pointed at
# DATA_HOME, a tree holding only what the .data ships, and browser_selftest;
# and state-replay.mjs boots it through ENGINE_DIR's swipl-web.{js,wasm} (the
# linked browser engine, not yet split) and compares its answers with an
# untrimmed state's.
#
# Usage: make-state.sh [--update-drop] SWIPL_JS PRELOAD_HOME APP_QLF OUT DATA_HOME ENGINE_DIR
set -euo pipefail
TRIM_MODE=check
if [ "${1:-}" = --update-drop ]; then TRIM_MODE=update; shift; fi
if [ $# -ne 6 ]; then
  echo "usage: make-state.sh [--update-drop] SWIPL_JS PRELOAD_HOME APP_QLF OUT DATA_HOME ENGINE_DIR" >&2
  exit 2
fi
# Real paths, with symbolic links resolved: SWI-Prolog saves those.
real() { python3 -I -c 'import os, sys; print(os.path.realpath(sys.argv[1]))' "$1"; }
SWIPL_JS="$(real "$1")" PRELOAD_HOME="$(real "$2")" APP_QLF="$(real "$3")"
OUT="$(real "$4")" DATA_HOME="$(real "$5")" ENGINE_DIR="$(real "$6")"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd -P)"
SWIPL_SRC="$(cd "$(dirname "$SWIPL_JS")/../.." && pwd -P)"
SWIPL_HOME="$(cd "$(dirname "$SWIPL_JS")/.." && pwd -P)/home"
FULL_LIB="$SWIPL_HOME/library"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/stable-env.sh"
for f in "$SWIPL_JS" "$PRELOAD_HOME/boot.prc" "$APP_QLF" "$FULL_LIB/qsave.pl" \
         "$ENGINE_DIR/swipl-web.js" "$ENGINE_DIR/swipl-web.wasm"; do
  [ -e "$f" ] || { echo "make-state FAILED: missing $f" >&2; exit 1; }
done
[ -d "$DATA_HOME" ] || { echo "make-state FAILED: no data home $DATA_HOME" >&2; exit 1; }

TMP_STATE="$OUT.tmp" FULL_STATE="$OUT.untrimmed"
rm -f "$TMP_STATE" "$FULL_STATE"
# The patched qsave.pl lives at a FIXED path next to the output, not a mktemp
# directory: the state records the path of every loaded source file, qsave's
# included, and state-neutral.py has to know it.
QSAVE_DIR="$OUT.qsave-lean"
rm -rf "$QSAVE_DIR"
mkdir "$QSAVE_DIR"
trap 'rm -rf "$QSAVE_DIR" "$TMP_STATE" "$FULL_STATE"' EXIT
cp "$FULL_LIB/qsave.pl" "$QSAVE_DIR/qsave.pl"
chmod u+w "$QSAVE_DIR/qsave.pl"
patch --fuzz=0 --no-backup-if-mismatch -s -d "$QSAVE_DIR" -p1 \
  < "$SCRIPT_DIR/qsave-lean.patch" || {
  echo "make-state FAILED: qsave-lean.patch does not apply to $FULL_LIB/qsave.pl (pin bump?)" >&2
  exit 1
}
cat "$SCRIPT_DIR/state-trim.pl" >> "$QSAVE_DIR/qsave.pl"
python3 -I "$SCRIPT_DIR/state-names.py" "$SWIPL_SRC" "$SWIPL_SRC/src/wasm/prolog.js" "$ENGINE_DIR/swipl-web.js" \
  "$REPO_ROOT/wasm/client/worker.src.js" "$REPO_ROOT/wasm/sdk/crosswordsmith.mjs" \
  > "$QSAVE_DIR/names.pl"
# save_state STATE TRIM_GOAL
# qsave's own imports (zip, ...) resolve from the full library only AFTER the
# app is loaded (assertz: appended, so nothing the app loads comes from there).
save_state() {
  stable_node "$SWIPL_JS" --home="$PRELOAD_HOME" -q -f none -F none --no-packs \
    -g "use_module(library(wasm)),
        load_files('$APP_QLF', [silent(true)]),
        assertz(user:file_search_path(library, '$FULL_LIB')),
        load_files('$QSAVE_DIR/qsave.pl', [silent(true)]),
        $2,
        qsave_program('$1',
                      [ class(runtime), autoload(false), stand_alone(false),
                        foreign(no_save), init_file(none), obfuscate(true),
                        goal(true), toplevel(halt) ]),
        halt" \
    -t 'halt(1)' 2> >(grep -v 'library(shlib)\|qsave.pl:47' >&2)
  [ -f "$1" ] || { echo "make-state FAILED: qsave produced no state" >&2; exit 1; }
  python3 -I "$SCRIPT_DIR/zip-store.py" "$1" '$prolog/state.qlf' '$prolog/options.txt' >/dev/null
}
save_state "$FULL_STATE" true
save_state "$TMP_STATE" "qsave:trim_load('$QSAVE_DIR/names.pl', '$SCRIPT_DIR/state-drop.txt', $TRIM_MODE)"
python3 -I "$SCRIPT_DIR/state-neutral.py" "$TMP_STATE" \
  "$PRELOAD_HOME=/swipl-build/image" "$SWIPL_HOME=/swipl-build/full" \
  "$QSAVE_DIR=/swipl-build/qsave" "$SWIPL_SRC=/swipl-build/src" "$REPO_ROOT=/crosswordsmith"

# smoke test against the .data's own tree, plus the lean checks (the patch
# took effect: a silently unpatched qsave would still produce a working state)
# (timeout: a state missing something halt/0 needs can loop instead of exiting)
out="$(timeout 60 node "$SWIPL_JS" --home="$DATA_HOME" -q -x "$TMP_STATE" \
        -g "use_module(library(wasm)),
            ( \\+ current_module(zip),
              \\+ current_module(sandbox),
              \\+ current_predicate(qsave:qsave_program/2),
              current_predicate(qsave:restore_import/3),
              current_predicate(qsave:restore_prolog_flag/3),
              nth_clause(crosswordsmith_browser:browser_dispatch(_,_,_), 1, Ref),
              \\+ clause_property(Ref, line_count(_)),
              \\+ clause_property(Ref, file(_))
            -> writeln('lean OK') ; writeln('lean FAILED') ),
            browser_selftest, halt" -t 'halt(1)' 2>&1)" || {
  echo "make-state FAILED: the state does not run against $DATA_HOME:" >&2
  echo "$out" >&2
  exit 1
}
case "$out" in
  *"lean FAILED"*) echo "make-state FAILED: the state is not lean (qsave-lean.patch not in effect?): $out" >&2; exit 1 ;;
  "lean OK"$'\n'"dispatch OK: status success"*) ;;
  *) echo "make-state FAILED: unexpected self-test output: $out" >&2; exit 1 ;;
esac
if [ "$(wc -l <<<"$out")" -ne 2 ]; then      # e.g. an error printed while halting
  echo "make-state FAILED: the self-test printed more than its two lines: $out" >&2
  exit 1
fi
node "$SCRIPT_DIR/state-replay.mjs" "$ENGINE_DIR" "$FULL_STATE" "$TMP_STATE" "$SCRIPT_DIR/state-drop.txt" || {
  echo "make-state FAILED: the trimmed state does not answer like the untrimmed one" >&2
  exit 1
}
mv "$TMP_STATE" "$OUT"
echo "  state $(basename "$OUT"): $(wc -c < "$OUT" | tr -d ' ') bytes (stored, lean, trimmed); self-test against the .data tree: OK"
