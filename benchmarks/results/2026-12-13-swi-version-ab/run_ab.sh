#!/usr/bin/env bash
# A/B/C/D wall-time comparison of SWI-Prolog builds on the crosswordsmith benches.
# Arms are dirs under $AB_ARMS holding a `swipl` symlink (v10110, v1110, v1111,
# v1110on); each run prepends the arm dir to PATH so both the bench driver and
# the `crosswordsmith` child use that swipl. Arms rotate per round
# (Latin-square order) so drift does not favour any arm. See ../2026-12-13-swi-version-ab.md.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
AB=${AB_ARMS:?set AB_ARMS to the directory holding the per-arm swipl symlink dirs}
REPO=$(cd "$HERE/../../.." && pwd)
OUT=${AB_OUT:-$HERE/out}; mkdir -p "$OUT"
ARMS=(v10110 v1110 v1111 v1110on)
ROUNDS=${ROUNDS:-2}
cd "$REPO"

startup() {  # $1 arm, $2 round
  PATH=$AB/$1:$PATH python3 -I - "$OUT/startup-$1-$2.csv" <<'EOF'
import subprocess, sys, time, statistics as st
cases = {
  'bare':    ['swipl', '-q', '-g', 'halt'],
  'help':    ['./crosswordsmith', '--help'],
  'arr9x9':  ['./crosswordsmith', 'arrange', '--input', 'fixtures/ladder_09x09_08w.pl', '--size', '9', '--out', '/dev/null'],
}
with open(sys.argv[1], 'w') as f:
    f.write('case,n,min_ms,med_ms\n')
    for name, cmd in cases.items():
        for _ in range(3): subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        ts = []
        for _ in range(40):
            t = time.perf_counter(); subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True); ts.append((time.perf_counter() - t) * 1000)
        f.write(f'{name},{len(ts)},{min(ts):.2f},{st.median(ts):.2f}\n')
EOF
}

bench() {  # $1 arm, $2 round, $3 label, rest: command
  local arm=$1 r=$2 label=$3; shift 3
  local t0=$(date +%s)
  PATH=$AB/$arm:$PATH "$@" > "$OUT/$label-$arm-$r.csv" 2> "$OUT/$label-$arm-$r.err"
  echo "$(date +%T) round $r $arm $label exit=$? $(( $(date +%s) - t0 ))s"
}

for r in $(seq 1 "$ROUNDS"); do
  n=${#ARMS[@]}; order=()
  for i in $(seq 0 $((n-1))); do order+=("${ARMS[$(( (i + r - 1) % n ))]}"); done
  (( r % 2 == 0 )) && order=($(printf '%s\n' "${order[@]}" | tac))
  echo "$(date +%T) round $r order: ${order[*]}"
  for arm in "${order[@]}"; do
    startup "$arm" "$r"; echo "$(date +%T) round $r $arm startup done"
    bench "$arm" "$r" arr    swipl -q benchmarks/run_arrange.pl -- --format csv --heavy --fixture ladder
    bench "$arm" "$r" arrreal swipl -q benchmarks/run_arrange.pl -- --format csv --fixture real
    bench "$arm" "$r" probe  swipl -q benchmarks/run_arrange.pl -- --format csv --heavy --fixture benchmark_16
    bench "$arm" "$r" greedy swipl -q benchmarks/run_arrange_greedy.pl -- --format csv
    bench "$arm" "$r" fill   swipl -q benchmarks/run_fill.pl -- --format csv --heavy
  done
done
echo "$(date +%T) ALL DONE"
