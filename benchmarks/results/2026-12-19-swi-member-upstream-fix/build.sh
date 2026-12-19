#!/bin/bash
set -uo pipefail
# Builds 2ecdb58d4 + upstream 2ecdb58d4...8f44045e0 in an isolated tree; ~/src/swipl-devel is only read.
# Fetch the diff first:  gh api -H "Accept: application/vnd.github.diff" \
#   repos/SWI-Prolog/swipl-devel/compare/2ecdb58d4...8f44045e0 > "$MEMBER_FIX_DIR/compare.diff"
R=~/src/swipl-devel
D=${MEMBER_FIX_DIR:?set MEMBER_FIX_DIR to a scratch dir holding compare.diff (see header)}
SRC=$D/src; B=$D/build
log() { echo "$(date +%T) $*"; }
export_tree() {
  local repo=$1 rev=$2 dst=$3 mode kind hash path
  mkdir -p "$dst"
  git -C "$repo" archive "$rev" | tar -x -C "$dst"
  while read -r mode kind hash path; do
    if [[ $mode == 160000 ]]; then export_tree "$repo/$path" "$hash" "$dst/$path" || return 1; fi
  done < <(git -C "$repo" ls-tree -r "$rev")
  return 0
}
log export; rm -rf "$SRC" "$B"; export_tree "$R" 2ecdb58d4 "$SRC" || { log "export FAILED"; exit 1; }
log apply; ( cd "$SRC" && git apply --check "$D/compare.diff" && git apply "$D/compare.diff" ) || { log "apply FAILED"; exit 1; }
grep -c "B_MEMBER" "$SRC/src/pl-vmi.c"
log configure; cmake -S "$SRC" -B "$B" -G Ninja > $D/configure.log 2>&1 || { log "configure FAILED"; exit 1; }
log build; ninja -C "$B" > $D/build.log 2>&1 || { log "build FAILED"; tail -20 $D/build.log; exit 1; }
"$B/src/swipl" -q -g "listing(lists:member/2), listing(lists:member_/3), halt" -t halt
log ctest; ( cd "$B" && ctest -j8 --timeout 600 --output-on-failure ) > $D/ctest.log 2>&1
log "ctest rc=$?: $(grep -E 'tests passed|tests failed' $D/ctest.log)"
log "ALL DONE"
