#!/usr/bin/env bash
# enum_member/2 prototype A/B. Native: {base, enum} code x {11.1.1, 11.1.0} swipl,
# arrange ladder (heavy) + real + greedy, Latin-square rotated rounds.
# WASM: {base, enum} code under the 11.1.1 node swipl.js, interleaved rounds.
set -u
D=${ENUM_AB_DIR:?set ENUM_AB_DIR to a dir holding code-base/, code-enum/ (git archive exports) and wasm_wall.pl}
AB=${AB_ARMS:?set AB_ARMS to the dir holding per-arm swipl symlink dirs (v1111, v1110on)}
WASM=~/src/swipl-devel/build.wasm/src/swipl.js
OUT=${AB_OUT:-$D/out}; mkdir -p "$OUT"
ARMS=(base:v1111 enum:v1111 base:v1110on enum:v1110on)
ROUNDS=${ROUNDS:-4}

bench() {  # code swipl round label cmd...
  local code=$1 sw=$2 r=$3 label=$4; shift 4; local t0=$(date +%s)
  ( cd "$D/code-$code" && PATH=$AB/$sw:$PATH "$@" ) > "$OUT/$label-$code-$sw-$r.csv" 2> "$OUT/$label-$code-$sw-$r.err"
  echo "$(date +%T) r$r $code/$sw $label exit=$? $(( $(date +%s) - t0 ))s"
}

for r in $(seq 1 "$ROUNDS"); do
  n=${#ARMS[@]}; order=()
  for i in $(seq 0 $((n-1))); do order+=("${ARMS[$(( (i + r - 1) % n ))]}"); done
  (( r % 2 == 0 )) && order=($(printf '%s\n' "${order[@]}" | tac))
  echo "$(date +%T) native round $r order: ${order[*]}"
  for a in "${order[@]}"; do
    code=${a%%:*}; sw=${a##*:}
    bench $code $sw $r arr     swipl -q benchmarks/run_arrange.pl -- --format csv --heavy --fixture ladder
    bench $code $sw $r arrreal swipl -q benchmarks/run_arrange.pl -- --format csv --fixture real
    bench $code $sw $r greedy  swipl -q benchmarks/run_arrange_greedy.pl -- --format csv
  done
done

for r in $(seq 1 "$ROUNDS"); do
  if (( r % 2 )); then order=(base enum); else order=(enum base); fi
  for code in "${order[@]}"; do
    t0=$(date +%s)
    node "$WASM" -q "$D/wasm_wall.pl" -- "$D/code-$code" 3 > "$OUT/wasm-$code-$r.csv" 2> "$OUT/wasm-$code-$r.err"
    echo "$(date +%T) wasm r$r $code exit=$? $(( $(date +%s) - t0 ))s"
  done
done
echo "$(date +%T) ALL DONE"
