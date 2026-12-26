#!/usr/bin/env bash
# solve.sh FIXTURE SIZE SECONDS [pairs.py options]
# Solve one list, then have the engine check and score the layout. FIXTURE is a name in fixtures/
# without .pl, or `ned` for ned.sh's six words. Writes to $OUT (default: a folder in /var/tmp).
# Stops the solve if free swap drops below 1 GB.
set -u
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
OUT=${OUT:-/var/tmp/crosswordsmith-optimality}; PY=${PY:-$OUT/venv/bin/python}
f=$1 n=$2 t=$3; shift 3; mkdir -p "$OUT"
swipl "$here/engine.pl" words "$repo" "$f" "$n" > "$OUT/in_$f.json" || exit 1
rm -f "$OUT/best_$f.json"
"$PY" "$here/pairs.py" "$OUT/in_$f.json" --time "$t" --out "$OUT/best_$f.json" "$@" & p=$!
while kill -0 $p 2>/dev/null; do
  sleep 1
  if [ "$(awk '/SwapTotal/{t=$2} /SwapFree/{f=$2} END{print (t>0 && f<1000000)}' /proc/meminfo)" = 1 ]; then
    echo "stopped: low swap"; kill $p; fi
done
[ -s "$OUT/best_$f.json" ] && echo "engine says: $(swipl "$here/engine.pl" check "$repo" < "$OUT/best_$f.json")"
