#!/usr/bin/env bash
# Three-way member/2 A/B on SWI 11.1.2: code variants base (library member/2),
# jan (member(X, L), X = Template at the compound-template sites), enum
# (enum_member/2). Native: {base,jan,enum} on 11.1.2 + base on 11.1.0 as the
# reference; arrange ladder (heavy) + real + greedy. WASM: the three variants
# under the 11.1.2 node swipl.js. Latin-square rotated rounds.
set -u
D=${M3_DIR:?set M3_DIR to a dir holding code-base/, code-jan/, code-enum/ and wasm_wall.pl (see the .md)}
AB=${AB_ARMS:-$D/arms}
WASM=${WASM_SWIPL:-$HOME/src/swipl-devel/build.wasm/src/swipl.js}
OUT=${AB_OUT:-$D/out}; mkdir -p "$OUT"
ARMS=(base:v1112 jan:v1112 enum:v1112 base:v1110on)
CODES=(base jan enum)
ROUNDS=${ROUNDS:-4}

bench() {  # code swipl round label cmd...
  local code=$1 sw=$2 r=$3 label=$4; shift 4; local t0=$(date +%s)
  ( cd "$D/code-$code" && PATH=$AB/$sw:$PATH "$@" ) > "$OUT/$label-$code-$sw-$r.csv" 2> "$OUT/$label-$code-$sw-$r.err"
  echo "$(date +%T) r$r $code/$sw $label exit=$? $(( $(date +%s) - t0 ))s"
}
rot() {  # round, array... -> rotated (reversed on even rounds)
  local r=$1; shift; local a=("$@") n=$# o=()
  for i in $(seq 0 $((n-1))); do o+=("${a[$(( (i + r - 1) % n ))]}"); done
  (( r % 2 == 0 )) && o=($(printf '%s\n' "${o[@]}" | tac)); echo "${o[@]}"
}
for r in $(seq 1 "$ROUNDS"); do
  order=($(rot $r "${ARMS[@]}")); echo "$(date +%T) native round $r order: ${order[*]}"
  for a in "${order[@]}"; do
    code=${a%%:*}; sw=${a##*:}
    bench $code $sw $r arr     swipl -q benchmarks/run_arrange.pl -- --format csv --heavy --fixture ladder
    bench $code $sw $r arrreal swipl -q benchmarks/run_arrange.pl -- --format csv --fixture real
    bench $code $sw $r greedy  swipl -q benchmarks/run_arrange_greedy.pl -- --format csv
  done
done
for r in $(seq 1 "$ROUNDS"); do
  order=($(rot $r "${CODES[@]}")); echo "$(date +%T) wasm round $r order: ${order[*]}"
  for code in "${order[@]}"; do
    t0=$(date +%s)
    node "$WASM" -q "$D/wasm_wall.pl" -- "$D/code-$code" 3 > "$OUT/wasm-$code-$r.csv" 2> "$OUT/wasm-$code-$r.err"
    echo "$(date +%T) wasm r$r $code exit=$? $(( $(date +%s) - t0 ))s"
  done
done
echo "$(date +%T) ALL DONE"
