#!/bin/bash
# Record the oracle: tasks/check.txt -> oracle/check.expected. Tasks over 20 s
# (see check_limited/1 in p0.pl) are removed from check.txt.
#   SWIFLAGS=-O OUT=file tasks/oracle.sh   # e.g. compare another configuration
cd "$(dirname "$0")/.." || exit 1
out=${OUT:-oracle/check.expected}; t=$(mktemp -d); trap 'rm -r "$t"' EXIT
split -d -a 3 -l 20 tasks/check.txt "$t/part."
ls "$t"/part.??? | xargs -P "${JOBS:-6}" -I{} sh -c "swipl $SWIFLAGS prolog/p0.pl check {} > {}.out 2> {}.err"
cat "$t"/part.???.out > "$out"
grep -h . "$t"/part.???.err | tee "$t/err"
grep DROPPED "$t/err" | cut -d' ' -f2 > "$t/drop"
[ -s "$t/drop" ] && { awk 'NR==FNR{d[$1];next} !($2 in d)' "$t/drop" tasks/check.txt > "$t/keep"; cp "$t/keep" tasks/check.txt; }
exit 0
