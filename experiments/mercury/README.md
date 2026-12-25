# Mercury spike

Plan: [`docs/plans/mercury-spike.md`](../../docs/plans/mercury-spike.md).
Findings: [`docs/research/mercury-spike-2026.md`](../../docs/research/mercury-spike-2026.md).

Needs Mercury 22.01.9 in `~/src/mercury/current` (WebAssembly also needs its source tree and
emsdk; see `wasm/build-wasm.sh`).

```sh
./build.sh                             # every arrange version, into bin/ and bin/check/
./check.sh m1t@hlc.gc.tr m2@hlc.gc     # results and path digests against the oracle
./bench.py out.csv 5 P0,P0-O,C1-O,m2@hlc.gc > out.txt     # interleaved timing
./startup.py                           # process start-up time and memory

./build-fill.sh                        # the fill search
./bench-fill.sh out.txt                # timing, and a check that all answers agree

wasm/build-wasm.sh m2                  # WebAssembly, whole task runner under Node
wasm/build-web.sh                      # the small browser build
node wasm/browser.mjs PATH-TO-A-BUILT/wasm     # against the shipped bundle, in Chrome

tasks/oracle.sh                        # re-record oracle/check.expected from the shipped engine
```

| Name | Version | Source |
|---|---|---|
| `P0`, `P0-O` | shipped Prolog, without and with `swipl -O` | `prolog/p0.pl` |
| `C1`, `C1-O` | shipped Prolog with inner loops in C | `src/c1` |
| `m1p`, `m1c`, `m1t` | Mercury with backtracking: persistent, copied, trailed grid | `src/m1`, `src/m1{p,c,t}` |
| `m2` | Mercury, in place with explicit undo | `src/m2` |
| `c2` | the same algorithm in C | `src/c2` |
| `fill_m`, `fill_c` | the fill search, masks in Mercury or in C | `src/fill`, `src/fill_{m,c}` |

`name@grade` picks the Mercury grade. Build `check` versions write path digests; timing
versions contain no digest code.

`tasks/gen_tasks.py` rebuilds the task files from `swipl prolog/p0.pl -- dump FIXTURE.pl...`
on stdin. It writes two tasks that `tasks/oracle.sh` then removes, because they get stuck in
the order check described in the findings.
