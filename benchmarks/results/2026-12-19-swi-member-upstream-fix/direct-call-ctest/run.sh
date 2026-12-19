#!/bin/bash
# Isolated upstream test run for the member_/3 direct-call change.
# Exports 2ecdb58d4 (+ all gitlinks) with git archive; ~/src/swipl-devel is only read.
set -uo pipefail
R=~/src/swipl-devel
D=${DIRECT_CALL_DIR:?set DIRECT_CALL_DIR to a scratch dir}
SRC=$D/src; B=$D/build
log() { echo "$(date +%T) $*"; }

export_tree() {  # repo rev dst
  local repo=$1 rev=$2 dst=$3 mode kind hash path
  mkdir -p "$dst"
  git -C "$repo" archive "$rev" | tar -x -C "$dst"
  while read -r mode kind hash path; do
    if [[ $mode == 160000 ]]; then export_tree "$repo/$path" "$hash" "$dst/$path" || return 1; fi
  done < <(git -C "$repo" ls-tree -r "$rev")
  return 0
}

log "export"; rm -rf "$SRC" "$B"; export_tree "$R" 2ecdb58d4 "$SRC" || { log "export FAILED"; exit 1; }
log "configure"; cmake -S "$SRC" -B "$B" -G Ninja > $D/configure.log 2>&1 || { log "configure FAILED"; exit 1; }
grep -E "^(CMAKE_BUILD_TYPE|BUILD_TESTING|VMI_FUNCTIONS|INSTALL_TESTS):" "$B/CMakeCache.txt"
log "build baseline"; ninja -C "$B" > $D/build-baseline.log 2>&1 || { log "build FAILED"; tail -5 $D/build-baseline.log; exit 1; }
log "ctest baseline"; ( cd "$B" && ctest -j8 --timeout 600 --output-on-failure ) > $D/ctest-baseline.log 2>&1
log "ctest baseline rc=$?: $(grep -E 'tests passed|tests failed' $D/ctest-baseline.log)"

log "patch"
python3 - "$SRC/library/lists.pl" <<'EOF'
import sys
p = sys.argv[1]; s = open(p).read()
old = """member_(T, El, _) :-
    T = [_|_],
    member(El, T).
"""
new = """member_(T, El, _) :-
    T = [_|_],
    '$member'(El, T, H, T2),
    member_(T2, El, H).
"""
assert s.count(old) == 1, "clause not found"
open(p, 'w').write(s.replace(old, new))
EOF
diff <(git -C "$R" show 2ecdb58d4:library/lists.pl) "$SRC/library/lists.pl" > $D/change.diff; cat $D/change.diff

log "build patched"; ninja -C "$B" > $D/build-patched.log 2>&1 || { log "rebuild FAILED"; tail -5 $D/build-patched.log; exit 1; }
"$B/src/swipl" -q -g "clause(lists:member_(_,_,_), B), writeln(B), fail ; halt" -t halt
log "ctest patched"; ( cd "$B" && ctest -j8 --timeout 600 --output-on-failure ) > $D/ctest-patched.log 2>&1
log "ctest patched rc=$?: $(grep -E 'tests passed|tests failed' $D/ctest-patched.log)"
log "ALL DONE"
