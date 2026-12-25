#!/bin/bash
# Compare versions with the oracle: ./check.sh m1p m1t ...
cd "$(dirname "$0")" || exit 1
rc=0
for v in "$@"; do
    out=build/check/$v.out; s=$(date +%s.%N)
    timeout 900 bin/check/"$v" check tasks/check.txt > "$out" 2> "$out.err" || { echo "$v: exit code $?"; tail -3 "$out.err"; }
    if cmp -s "$out" oracle/check.expected; then echo "$v: identical ($(echo "$(date +%s.%N) - $s" | bc | cut -c1-5) s)"
    else echo "$v: DIFFERS"; diff "$out" oracle/check.expected | head -6 | cut -c1-200; rc=1; fi
done
exit $rc
