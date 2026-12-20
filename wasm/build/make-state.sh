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
# The patched qsave.pl lives at a FIXED path next to the output, not a mktemp
# directory: the state records the path of every loaded source file, qsave's
# included, so a random directory name gave every rebuild different bytes and
# a new content-hashed .prc name (a needless cache miss on every redeploy).
# It records each file's modification time too, so the patched copy takes the
# pinned original's (touch -r below).
QSAVE_DIR="$OUT.qsave-lean"
rm -rf "$QSAVE_DIR"
mkdir "$QSAVE_DIR"
trap 'rm -rf "$QSAVE_DIR"' EXIT
cp "$FULL_LIB/qsave.pl" "$QSAVE_DIR/qsave.pl"
chmod u+w "$QSAVE_DIR/qsave.pl"
patch --fuzz=0 --no-backup-if-mismatch -s -d "$QSAVE_DIR" -p1 \
  < "$SCRIPT_DIR/qsave-lean.patch" || {
  echo "make-state FAILED: qsave-lean.patch does not apply to $FULL_LIB/qsave.pl (pin bump?)" >&2
  exit 1
}
touch -r "$FULL_LIB/qsave.pl" "$QSAVE_DIR/qsave.pl"
# qsave's own imports (zip, ...) resolve from the full library only AFTER the
# app is loaded (assertz: appended, so nothing the app loads comes from there).
node "$SWIPL_JS" --home="$PRELOAD_HOME" -q -f none -F none --no-packs \
  -g "use_module(library(wasm)),
      load_files('$APP_QLF', [silent(true)]),
      assertz(user:file_search_path(library, '$FULL_LIB')),
      load_files('$QSAVE_DIR/qsave.pl', [silent(true)]),
      qsave_program('$TMP_STATE',
                    [ class(runtime), autoload(false), stand_alone(false),
                      foreign(no_save), init_file(none), obfuscate(true),
                      goal(true), toplevel(halt) ]),
      halt" \
  -t 'halt(1)' 2> >(grep -v 'library(shlib)\|qsave.pl:47' >&2)
[ -f "$TMP_STATE" ] || { echo "make-state FAILED: qsave produced no state" >&2; exit 1; }
python3 -I "$SCRIPT_DIR/zip-store.py" "$TMP_STATE" '$prolog/state.qlf' '$prolog/options.txt' >/dev/null
mv "$TMP_STATE" "$OUT"

# smoke test against the .data's own tree, plus the lean checks (the patch
# took effect: a silently unpatched qsave would still produce a working state)
out="$(node "$SWIPL_JS" --home="$DATA_HOME" -q -x "$OUT" \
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
  *"lean OK"*"dispatch OK"*) ;;
  *) echo "make-state FAILED: unexpected self-test output: $out" >&2; exit 1 ;;
esac
echo "  state $(basename "$OUT"): $(wc -c < "$OUT" | tr -d ' ') bytes (stored, lean); self-test against the .data tree: OK"
