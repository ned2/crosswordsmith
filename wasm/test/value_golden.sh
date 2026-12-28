#!/usr/bin/env bash
# value_golden.sh - the wasm value-correctness golden + same-instance
# determinism, under the REAL wasm VM (node build.wasm/src/swipl.js). Native
# only otherwise: no browser, no server. Supersedes the spike's
# golden_parity.sh (byte-parity died with the envelope — DEC-8: `result` is a
# live dict, compared by value after parsing).
#
# For each case the SAME clue fixture feeds two paths:
#   reference : the real `crosswordsmith` CLI (its load_clues + flag resolvers)
#   browser   : a v1 request envelope through browser_dispatch/3 under wasm
# and the envelope's `result` must deep-equal the CLI's JSON. Cases cover
# seedless, seed:42, the max crop, strict, best-effort, and in-memory fill. All
# requests run through ONE wasm Prolog instance, interleaved, so the
# per-request state reset is proven where it matters (a reused Worker
# instance) — the same-instance determinism debt from the deployment plan §10.4.
#
# SEEDED requests are cross-VM-equal BECAUSE the engine owns its PRNG
# (portable splitmix64 in core.pl): SWI's set_random(seed(N)) drives GMP's RNG
# natively but SWI's builtin RNG under the USE_GMP=OFF wasm build, so a
# VM-RNG-seeded search could never agree CLI vs browser (finding 2026-07-06,
# strategy §10 — the original motivation for owning the algorithm). Alongside
# the wasm==CLI deep-equal we keep the finer diagnostics: (a) NATIVE dispatch
# of the seeded request == the CLI (isolates a seam bug from a portability
# bug); under wasm: (b) seed:42 twice is identical, (c) the seed genuinely
# perturbs the layout (≠ seedless — an ignored seed can't fake this),
# (d) provenance in diagnostics.
#
# Prereq: the swipl-devel wasm build tree (wasm/README.md). Override via
#   WASM_SWIPL=/path/to/build.wasm/src/swipl.js
# Run: wasm/test/value_golden.sh   (exit 0 = all checks pass)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT"

WASM_SWIPL="${WASM_SWIPL:-$HOME/src/swipl-devel/build.wasm/src/swipl.js}"
if [ ! -f "$WASM_SWIPL" ]; then
  echo "value-golden FAILED: wasm swipl not found at $WASM_SWIPL" >&2
  echo "  build it per wasm/README.md, or set WASM_SWIPL" >&2
  exit 1
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

printf '{"clues":[{"answer":"CAT"},{"answer":"CAR"},{"answer":"ARC"},{"answer":"RAT"},{"answer":"TAR"}]}\n' \
  > "$TMP/toy_clues.json"
# Only the proof search places these, with sets of positions held in integers of
# several hundred bits. Complementing one (\X) would be right natively and wrong
# without GMP, where this list would become "infeasible" (layout_proof.pl).
printf '{"clues":[{"answer":"ADOWN"},{"answer":"VESICAL"},{"answer":"SOLENOID"},{"answer":"SHOOKS"},{"answer":"CALLABLE"},{"answer":"RESULTS"}]}\n' \
  > "$TMP/crowded_clues.json"

emit() { swipl -q wasm/test/value_golden.pl -- emit-request "$@"; }

echo "== building requests (native) =="
emit "$TMP/req_b17.json"        fixtures/bundled_17_clues.pl '{"size":17}'
emit "$TMP/req_b17_seed.json"   fixtures/bundled_17_clues.pl '{"size":17,"seed":42}'
emit "$TMP/req_toc_max.json"    fixtures/toc_demo.pl         '{"size":25,"mode":"max"}'
emit "$TMP/req_toy_strict.json" "$TMP/toy_clues.json"        '{"size":5}'
emit "$TMP/req_toy_be.json"     "$TMP/toy_clues.json"        '{"size":5,"bestEffort":true}'
emit "$TMP/req_crowded.json"    "$TMP/crowded_clues.json"    '{"size":8}'

# lint/export requests take a LAYOUT, not clues: embed the committed arrange
# golden — the same input `make regen-goldens` feeds the CLI.
python3 - "$TMP" <<'PY'
import json, sys
tmp = sys.argv[1]
layout = json.load(open("tests/golden/arrange_bundled_17_fixed.json"))
def req(name, verb, params):
    json.dump({"v": 1, "id": "vg", "verb": verb, "params": params},
              open(f"{tmp}/req_{name}.json", "w"))
req("lint_toc", "lint",   {"layout": layout, "profile": "toc"})
req("exp_ipuz", "export", {"layout": layout, "to": "ipuz"})
req("exp_exolve", "export", {"layout": layout, "to": "exolve"})
grid = json.load(open("fixtures/fill_grid_3.json"))
dictionary = open("fixtures/wordlist_sample.txt").read()
req("fill_3", "fill", {"grid": grid, "dictionary": dictionary})
PY

echo "== building CLI references (native) =="
./crosswordsmith arrange --input fixtures/bundled_17_clues.pl --size 17            > "$TMP/ref_b17.json"      2>/dev/null
./crosswordsmith arrange --input fixtures/bundled_17_clues.pl --size 17 --seed 42  > "$TMP/ref_b17_seed.json" 2>/dev/null
./crosswordsmith arrange --input fixtures/toc_demo.pl --max-size 25                > "$TMP/ref_toc_max.json"  2>/dev/null
./crosswordsmith arrange --input "$TMP/toy_clues.json" --size 5                    > "$TMP/ref_toy_strict.json" 2>/dev/null
./crosswordsmith arrange --input "$TMP/toy_clues.json" --size 5 --best-effort      > "$TMP/ref_toy_be.json"   2>/dev/null
./crosswordsmith arrange --input "$TMP/crowded_clues.json" --size 8                > "$TMP/ref_crowded.json"  2>/dev/null

echo "== dispatching the seeded request natively (seed seam parity vs CLI) =="
swipl -q wasm/test/value_golden.pl -- dispatch "$TMP/req_b17_seed.json" \
  > "$TMP/native_seed.jsonl" 2>/dev/null

echo "== dispatching through ONE wasm instance =="
# Order is load-bearing: seedless / seeded / seedless-again / seeded-again on
# one instance is the determinism lock (a leaked seed would flip line 3 or 4).
node "$WASM_SWIPL" -q wasm/test/value_golden.pl -- dispatch \
  "$TMP/req_b17.json" "$TMP/req_b17_seed.json" \
  "$TMP/req_b17.json" "$TMP/req_b17_seed.json" \
  "$TMP/req_toy_strict.json" "$TMP/req_toy_be.json" "$TMP/req_toc_max.json" \
  "$TMP/req_lint_toc.json" "$TMP/req_exp_ipuz.json" "$TMP/req_exp_exolve.json" \
  "$TMP/req_fill_3.json" "$TMP/req_crowded.json" \
  > "$TMP/envelopes.jsonl" 2>"$TMP/wasm.err" || {
    echo "value-golden FAILED: wasm dispatch errored" >&2
    cat "$TMP/wasm.err" >&2
    exit 1
  }

# The browser boots from a saved state (crosswordsmith.prc), not from source:
# when run_all.sh hands one over, replay the SAME requests through ONE instance
# booted from it, against the tree its .data ships, and require envelopes
# identical to the source run's (same requests, same instance order).
if [ -n "${VALUE_GOLDEN_STATE:-}" ]; then
  echo "== dispatching through ONE wasm instance booted from the saved state =="
  node "$WASM_SWIPL" --home="$VALUE_GOLDEN_STATE_HOME" -q -x "$VALUE_GOLDEN_STATE" \
    -g "load_files('wasm/test/value_golden.pl', [silent(true)])" -t 'halt(1)' -- dispatch \
    "$TMP/req_b17.json" "$TMP/req_b17_seed.json" \
    "$TMP/req_b17.json" "$TMP/req_b17_seed.json" \
    "$TMP/req_toy_strict.json" "$TMP/req_toy_be.json" "$TMP/req_toc_max.json" \
    "$TMP/req_lint_toc.json" "$TMP/req_exp_ipuz.json" "$TMP/req_exp_exolve.json" \
    "$TMP/req_fill_3.json" "$TMP/req_crowded.json" \
    > "$TMP/envelopes_state.jsonl" 2>"$TMP/wasm_state.err" || {
      echo "value-golden FAILED: dispatch under the saved state errored" >&2
      cat "$TMP/wasm_state.err" >&2
      exit 1
    }
fi

echo "== comparing (deep value-equality after parse) =="
if python3 - "$TMP" <<'PY'
import json, sys
tmp = sys.argv[1]

envs = [json.loads(l) for l in open(f"{tmp}/envelopes.jsonl") if l.strip()]
assert len(envs) == 12, f"expected 12 envelopes, got {len(envs)}"

def ref(name):
    return json.load(open(f"{tmp}/ref_{name}.json"))

fails = []
def check(cond, name):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}")
    if not cond: fails.append(name)

for e in envs:
    check(e.get("status") == "success" and e.get("v") == 1,
          f"envelope well-formed ({e.get('verb')}: {e.get('status')})")

(b17, b17_seed, b17_again, b17_seed_again,
 toy_strict, toy_be, toc_max, lint_toc, exp_ipuz, exp_exolve, fill_3, crowded) = envs

check(b17["result"] == ref("b17"),               "wasm result == CLI (bundled-17, seedless)")
check(toc_max["result"] == ref("toc_max"),       "wasm result == CLI (toc-demo, max crop)")
check(toy_strict["result"] == ref("toy_strict"), "wasm result == CLI (toy, strict)")
check(toy_be["result"] == ref("toy_be"),         "wasm result == CLI (toy, best-effort)")
check(crowded.get("result") == ref("crowded"),       "wasm result == CLI (crowded): large integers in the proof search")

# Seeded: cross-VM equal because the engine owns its PRNG (see header); the
# native-dispatch check stays to bisect seam bugs from portability bugs.
check(b17_seed["result"] == ref("b17_seed"),
      "wasm result == CLI (bundled-17, seed 42): portable PRNG")
native_seed = json.loads(open(f"{tmp}/native_seed.jsonl").read())
check(native_seed["result"] == ref("b17_seed"),
      "NATIVE dispatch == CLI (bundled-17, seed 42): seed seam parity")
check(b17_seed["result"] != b17["result"],
      "wasm: seed 42 perturbs the layout (seed not silently ignored)")
check(b17_again["result"] == b17["result"],
      "same-instance determinism: seedless after seeded == seedless")
check(b17_seed_again["result"] == b17_seed["result"],
      "same-instance determinism: seed 42 twice identical")
check(b17_seed["result"]["diagnostics"]["arrange"].get("seed") == 42,
      "seed provenance in diagnostics")
check("seed" not in b17["result"]["diagnostics"]["arrange"],
      "no seed provenance on the seedless result")

# lint + export (strategy §6 phases 2-3): pure transforms, so wasm results
# must deep-equal the COMMITTED goldens directly.
check(lint_toc["result"] == json.load(open("tests/golden/lint_bundled_17_toc.json")),
      "wasm lint result == committed CLI golden (toc)")
check(exp_ipuz["result"] == json.load(open("tests/golden/export_bundled_17.ipuz")),
      "wasm export result == committed ipuz golden")
check(exp_exolve["result"]["format"] == "text"
      and exp_exolve["result"]["body"] == open("tests/golden/export_bundled_17.exolve").read(),
      "wasm export body == committed exolve golden (byte-equal text)")
check(fill_3["result"] == json.load(open("tests/golden/fill_3.json")),
      "wasm fill result == committed CLI golden (in-memory 3x3)")

import os
if os.path.exists(f"{tmp}/envelopes_state.jsonl"):
    envs_state = [json.loads(l) for l in open(f"{tmp}/envelopes_state.jsonl") if l.strip()]
    check(len(envs_state) == len(envs) and envs_state == envs,
          f"saved state: all {len(envs)} envelopes identical to the source run")

sys.exit(1 if fails else 0)
PY
then
  echo "value-golden OK"
else
  echo "value-golden FAILED"
  exit 1
fi
