# SWI-Prolog's member/2 fix (8f44045e0) measured on crosswordsmith (2026-12-19)

## Question

Upstream answered [#1660](https://github.com/SWI-Prolog/swipl-devel/issues/1660) with
`8f44045e0` ("member/2 and memberchk/2 using the VM instruction B_MEMBER", 2026-12-13,
included in V11.1.2). Does it recover crosswordsmith's 11.1.1 slowdown? And is our
local workaround, `enum_member/2` (`c73a757`, see
[`2026-12-13-enum-member.md`](2026-12-13-enum-member.md)), still worth keeping on top
of it? Background and decisions: [`../../docs/research/swi-member-1660.md`](../../docs/research/swi-member-1660.md).

## Builds

All three are built from `git archive` exports with upstream default configuration
(`Release`, because an export has no git metadata, and `VMI_FUNCTIONS=ON`).
`~/src/swipl-devel` was only read.

| arm | SWI-Prolog | how |
|---|---|---|
| `v1110on` | 11.1.0, `6429d4aca` | the 2026-12-13 A/B build (packages trimmed) |
| `v1111` | 11.1.1, `2ecdb58d4` (our pin) | isolated export |
| `vbm` | `2ecdb58d4` + upstream `2ecdb58d4...8f44045e0` | [`build.sh`](2026-12-19-swi-member-upstream-fix/build.sh). The other 3 commits in that range are 2 documentation commits and a portability fix (`my_strndup`); no submodule changes. |

On `vbm`, upstream's ctest gives 244/244 passed.

The crosswordsmith code arms are git-archive exports: `base` is `19e9049` (before the
workaround) and `enum` is `c73a757` (with `enum_member/2`).

## Correctness on the fix (`vbm`)

[`checks/summary.txt`](2026-12-19-swi-member-upstream-fix/checks/summary.txt):

- With the current code, `make test` and all four identity checks (arrange, greedy,
  fill CLI, fill artifact) pass, so output is byte-identical.
- With the pre-workaround code, the arrange and greedy identity checks also pass.
- The fix's new behaviour, `type_error(list, Tail)` when backtracking into an improper
  tail after a match, never triggers in crosswordsmith.
- `bench-fill-exact` reports 22 differences, all decreases: fill `search_inf` falls
  0.6–4.7% (`g21_full` −4.7%, `g17_50k` −3.4%) and `load_inf` falls 0.07–0.23%. Fill output
  is identical. Expect a fill baseline change on any upgrade that includes the fix.

## Issue reproduction

[`repro/member_repro.pl`](2026-12-19-swi-member-upstream-fix/repro/member_repro.pl), the
script posted in #1660. Each run pairs the old definition with the built-in in one
process. Runs were pinned with `taskset -c 3`, with one discarded warm-up run, and
the figure is the median of 5. Background load was 1.5–4 at the time (a package
install), but the old-definition timings agree across the two 11.1.1 builds within
1%. The ratio is new over old on the same binary.

| goal | 11.1.1 | 8f44045e0 | inferences per 1000 solutions (11.1.0 / 11.1.1 / 8f44045e0) |
|---|---:|---:|---|
| `member(p(_,_), L)`, 8 elements | 2.70x | **1.40x** | — |
| `member(p(_,_), L)`, 1000 | 3.00x | **1.41x** | 1002 / 3001 / 2001 |
| `member(p(_,k), L)`, 1000 | 3.03x | **1.38x** | 1002 / 3001 / 2001 |
| `member(p(_,q(_)), L)`, 1000 | 2.81x | **1.99x** | 1002 / 3001 / 2001 |
| `member(p(3,_), L)`, 8 (sparse) | 0.85x | **0.55x** | — |
| `member(X, L)`, 8 (unbound) | 1.10x | **1.18x** | — |

Upstream's commit message claims ~1.3x for the dense case; we measure ~1.4x.

- **Nested templates** (`p(_,q(_))`) are still ~2x: `member_unifies()` refuses
  compound argument pairs, so they keep the trial unification.
- **Unbound templates** are slightly slower than on 11.1.1, because the dedicated
  `member_var/2` loop was removed.
- **Inferences:** a solution now costs 2 inferences, against 1 before `815d55342`
  and 3 on 11.1.1.

## crosswordsmith search inferences

From `wasm/test/inference_parity.pl --heavy` on `vbm`:
[`checks/counts-base.csv`](2026-12-19-swi-member-upstream-fix/checks/counts-base.csv)
and [`counts-enum.csv`](2026-12-19-swi-member-upstream-fix/checks/counts-enum.csv). The
11.1.0 figures are from its recorded baseline.

| | vs 11.1.0, 14 rungs |
|---|---|
| 11.1.1, base | +8.4% to +10.7% |
| 11.1.1, enum (current baselines) | 0.0% to +2.9% |
| 8f44045e0, base | **+2.9% to +4.7%** |
| 8f44045e0, enum | **−0.8% to +0.9%** |

## Search wall time (native)

Six arms: {base, enum} x {`v1110on`, `v1111`, `vbm`}, four rounds, with arm order
rotated and reversed on alternate rounds
([`run_ab.sh`](2026-12-19-swi-member-upstream-fix/run_ab.sh),
[`analyze.py`](2026-12-19-swi-member-upstream-fix/analyze.py), raw CSVs in
[`out/`](2026-12-19-swi-member-upstream-fix/out/), full tables in
[`results.txt`](2026-12-19-swi-member-upstream-fix/results.txt)). Load average was
about 1.2–1.5. Figures are totals of the per-rung medians of each run's minimum,
compared with base code on 11.1.0.

| | 11.1.1 | 11.1.1 + enum | 8f44045e0 | 8f44045e0 + enum | 11.1.0 + enum |
|---|---:|---:|---:|---:|---:|
| Ladder, 12 rungs | +7.5% | −2.8% | **+1.3%** | **−2.3%** | −0.1% |
| Real-word fixtures | +2.8% | −9.7% | **−3.8%** | **−8.0%** | −1.2% |

Individual rungs swing ±3–6% between arms that should be equal (e.g. `enum` on 11.1.0,
`ladder_21x21_82w` +6.6%), so read the totals.

Command wall (10 ms resolution) is not comparable across these builds. The 11.1.1 and
`vbm` builds are full default package sets, while the 11.1.0 build has packages trimmed,
so startup differs by ~10–20 ms whatever the code. Their light commands and greedy
commands are dominated by that difference.

## Conclusions

1. The fix is correct for crosswordsmith: identical output, upstream suite green.
2. It recovers almost all of the arrange regression by itself: ladder search goes
   from +7.5% to +1.3% vs 11.1.0, and inferences from +8–11% to +3–5%.
3. `enum_member/2` is still worth ~3.5% (ladder) to ~4% (real-word) of search wall on
   top of the fix, matching the 3–5% fewer inferences. On 11.1.0 it remains neutral.
4. The fix also lowers fill search inference counts 0.6–4.7%. Re-record all three baselines
   when upgrading.
5. Not measured: V11.1.2 itself (63 commits past `8f44045e0`) and WASM with the fix.
   The pin upgrade has to repeat this comparison (see `docs/STATUS.md`).

## Earlier evidence kept here

- [`repro/pairs_repro.pl`](2026-12-19-swi-member-upstream-fix/repro/pairs_repro.pl):
  `member(_-_, Pairs)` old vs new on 11.1.1 (2.7x at 8 pairs, 3.0x at 1000), measured
  2026-12-13 for an unposted follow-up comment.
- [`direct-call-ctest/`](2026-12-19-swi-member-upstream-fix/direct-call-ctest/): the
  one-clause direct-call change suggested in #1660
  ([`change.diff`](2026-12-19-swi-member-upstream-fix/direct-call-ctest/change.diff)),
  run through upstream ctest at `2ecdb58d4` on 2026-12-13: 244/244 passed both
  without and with the change ([`run.sh`](2026-12-19-swi-member-upstream-fix/direct-call-ctest/run.sh)
  and summary lines only).
