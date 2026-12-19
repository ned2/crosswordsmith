# SWI-Prolog version A/B: 10.1.10 vs 11.1.0 vs 11.1.1 (2026-12-13)

Question: after the 11.1.1 migration, the recorded arrange wall times were 8–18%
higher than the 11.1.0 records and CLI startup looked ~100 ms slower, but the
OS (kernel 7.3.4 → 7.3.8, toolchain) had been upgraded between the two records.
Is the slowdown SWI's, the machine's, or noise?

Answer: **11.1.1's own, and modest.** The OS upgrade changed nothing measurable.
11.1.1 is ~10% slower than 11.1.0 on arrange search because it executes ~10%
more inferences for the same work; per-inference speed is unchanged. 11.x is
still well ahead of 10.1.10 on the same toolchain.

## Arms

All built on this machine (GCC 15.3.0, cmake 4.3.4, Ninja, `RelWithDebInfo`
`-O3`, tcmalloc, GMP), same code (`swi-11.1.1` branch at `56086a0`).

| arm | SWI | build | `VMI_FUNCTIONS` |
|---|---|---|---|
| `v10110` | `aa6289399` (V10.1.10-17) | scratch rebuild | OFF |
| `v1110` | `6429d4aca` (V11.1.0-31) | scratch rebuild — the reference | OFF |
| `v1111` | `2ecdb58d4` (V11.1.1-133) | the installed `/home/ned/opt/swipl-devel` | OFF (stale cache) |
| `v1110on` | `6429d4aca` | scratch rebuild | ON |

Scratch sources were exported with `git archive` from the `~/src/swipl-devel`
object store (main repo plus every gitlink, including the nested
`packages/libedit/libedit`), so the shared tree was never checked out or
dirtied. Scratch builds omit the GUI/Java/Python/ODBC/BDB/TIPC packages, docs
and tests:

```sh
cmake -S <src> -B <build> -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_C_COMPILER=/usr/bin/cc -DCMAKE_INSTALL_PREFIX=<inst> -DVMI_FUNCTIONS=OFF \
  -DSWIPL_PACKAGES_{GUI,JAVA,PYTHON,ODBC,BDB,TIPC}=OFF \
  -DINSTALL_DOCUMENTATION=OFF -DBUILD_TESTING=OFF
```

`VMI_FUNCTIONS`: upstream made ON the GCC default when `musttail` works
(`fe54ef75b`, 2026-10-16). The persistent `~/src/swipl-devel/build` predates
that and keeps a cached OFF, so every recorded native baseline (10.1.10,
11.1.0, 11.1.1) ran OFF. The OFF arms match that; `v1110on` measures the flag.

**Fidelity caveat:** the scratch 11.1.0 counts 58–214 inferences *below* the
recorded 11.1.0 baseline on the arrange rungs (≤0.13%; e.g. `ladder_09x09_08w`
20,259 vs 20,317), the same magnitude as the WASM parity offsets. Probably the
trimmed package set; not chased. Wall comparisons are unaffected.

## Method

[`2026-12-13-swi-version-ab/run_ab.sh`](2026-12-13-swi-version-ab/run_ab.sh):
two rounds, arm order rotated and reversed per round; machine otherwise idle (no
builds). Per arm per round: a startup loop (40 timed runs after 3 warmups, via
`time.perf_counter`, of bare `swipl -q -g halt`, `crosswordsmith --help`, and a
9x9 arrange), then `run_arrange.pl --heavy --fixture ladder`,
`--fixture real`, the `benchmark_16_dense` 500M-inference latency probe,
`run_arrange_greedy.pl` (core), and `run_fill.pl --heavy`. Each arm's `swipl`
was put first on `PATH`, so the bench driver and the `crosswordsmith` child
both ran it. Tables: medians over the two rounds, from
[`analyze.py`](2026-12-13-swi-version-ab/analyze.py); raw CSVs in
[`out/`](2026-12-13-swi-version-ab/out/). Bench `cmd_wall` comes from
`/usr/bin/time` (10 ms resolution).

## Results (% vs `v1110`)

| measure | 10.1.10 | 11.1.1 | 11.1.0 VMI ON |
|---|---|---|---|
| probe: 500M inferences, search wall (11.1.0 = 28.7 s) | +25.4% | +0.4% | +4.3% |
| arrange search wall, 14 rungs | +27% … +45% | +5% … +18% | −4% … +6% |
| arrange search inferences | +8% … +12% | +8% … +11% | 0 |
| arrange CLI command wall (min) | 0 … +36% | +5% … +17% | −2% … +6% |
| greedy CLI command wall (med) | +6% … +15% | +9% … +13% (≈ +10 ms) | 0 … +4% |
| startup, bare `swipl` (11.1.0 = 14.0 ms) | −15% | +24% (+3.4 ms) | −1% |
| startup, `crosswordsmith --help` (75.6 ms) | +10% | +7.5% (+5.7 ms) | +1% |
| peak RSS, arrange/greedy commands | −4% … +19% | +3% … +7% (~+1 MB) | ±1% |
| fill command wall, 9 of 11 rungs | −22% … +14% | −11% … +6% (only `g17_50k` slower) | −4% … +5% |
| fill `g09_full` / `g13_full` wall | −2% / +36% | **+26% / +25%** | +1% / +1% |
| fill `g09_full` / `g13_full` peak RSS | 0% / +15% | **+150% / +189% (→ 1.85 GB)** | 0% |
| fill search inferences | +0.1% … +13% | +0.2% … +1.0% | 0 |

## Conclusions

1. **The OS upgrade is not the cause.** The rebuilt 11.1.0 runs the probe in
   28.7 s; its 2026-11-28 record (pre-upgrade) was 28.66 s.
2. **11.1.1 costs the same per inference but does ~10% more inferences on
   arrange.** At fixed inferences (the probe) it is +0.4%; on real arrange
   rungs search wall tracks the +8–11% count rise. The 11.1.1 changelog has
   many VM changes (frameless deterministic builtins, first-call instruction
   fusion, meta-argument compilation, head selection on arithmetic guards);
   which one moves the count was not isolated.
3. **Startup is ~+6 ms, not ~100 ms.** The earlier figure compared the CLI
   against bare `swipl`, i.e. it counted the app's own load time.
4. **Fill is mostly faster on 11.1.1** (−3% to −11%; `g17_50k` +6%), but `g09_full` and `g13_full` take a
   reproducible memory high-water step (0.64–0.74 → 1.85 GB) costing ~1.3 s,
   with search counts essentially unchanged. A GC/stack-growth threshold
   effect, not more work. Unexplained; the one follow-up worth doing.
5. **11.x beats 10.1.10 on the same toolchain:** 10.1.10 is +25% on the probe
   and +27–45% on arrange search.
6. **`VMI_FUNCTIONS=ON` buys nothing here** (±5%, probe +4%). Follow-up
   (same day): the installed native build was moved to upstream defaults
   anyway (`cmake -U VMI_FUNCTIONS build`; a fresh default configure of the
   same source differs from the old cache in nothing else). Tests, identity
   manifests and exact inference gates all pass unchanged, so the baselines
   still hold; the wall-time arms above remain the OFF measurements.
7. **Older records are not comparable:** the 10.1.10 rebuild takes 36.0 s on
   the probe against 25.0 s in the July 2026 record. Something in the July
   environment or build differed; not investigated.
