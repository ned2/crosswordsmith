# enum_member/2: recovering the SWI-Prolog 11.1.1 member/2 slowdown (2026-12-13)

## Question

SWI-Prolog 11.1.1 raised arrange search inferences 8–11% and search wall 5–18% over
11.1.0 ([`2026-12-13-swi-version-ab.md`](2026-12-13-swi-version-ab.md)). A profile
diff put all of the extra inferences in member/2. Upstream `815d55342` rebuilt
member/2 on a foreign `'$member'/4` trial unification. When most elements unify with
the template, each solution then costs 3 inferences instead of 1 and about 3x the
time; unbound templates take `member_var/2`, about 8% slower. Reported upstream as
[SWI-Prolog/swipl-devel#1660](https://github.com/SWI-Prolog/swipl-devel/issues/1660).

Does enumerating the arrange hot-path lists with a local copy of the old definition
recover the loss, natively and in the browser build, without changing output?

## Change

`enum_member/2` in `prolog/crosswordsmith/core.pl`: the pre-11.1.1 three-clause
member/2. It replaces member/2 at the eight call sites a profile of
`ladder_15x15_12w` attributed the calls to: `find_intersecting_word/6` and
`intersecting_source/7` (placed words, then `x(PPos, Pos)` crossings),
`shares_letter/2`, `no_word_merge_bg/2`, and both `select_direct/10` clauses. On
that rung, calls into `lists:member/2` fell from 2,882 to 259. The rest are cold
sites, mainly `dir_cells/3` in `metrics.pl`.

## Correctness

- `make test` passes. Goldens and all four identity manifests (arrange, greedy, fill
  CLI, fill artifact) pass unchanged, so output is byte-identical.
- Fill inference counts are identical (`make bench-fill-exact` passes), so the fill
  path is untouched.

## Inference counts (search, warm; 11.1.0 from its recorded baseline)

| rung | 11.1.0 | 11.1.1 | 11.1.1 + enum_member | 11.1.1 vs 11.1.0 | + enum_member vs 11.1.0 |
|---|---:|---:|---:|---:|---:|
| ladder_09x09_08w | 20,317 | 22,018 | 20,860 | +8.4% | +2.7% |
| ladder_15x15_12w | 66,417 | 72,368 | 67,654 | +9.0% | +1.9% |
| ladder_21x21_25w | 195,232 | 213,692 | 200,425 | +9.5% | +2.7% |
| ladder_15x15_28w | 217,839 | 237,310 | 224,164 | +8.9% | +2.9% |
| ladder_15x15_32w | 572,556 | 624,710 | 581,107 | +9.1% | +1.5% |
| real_13x13_12w | 1,930,179 | 2,123,692 | 1,932,003 | +10.0% | +0.1% |
| real_15x15_18w | 159,539 | 174,250 | 163,127 | +9.2% | +2.2% |
| ladder_09x09_16w | 389,627 | 428,077 | 391,776 | +9.9% | +0.6% |
| ladder_21x21_80w | 2,833,466 | 3,082,367 | 2,885,112 | +8.8% | +1.8% |
| ladder_15x15_34w | 7,203,690 | 7,923,962 | 7,213,271 | +10.0% | +0.1% |
| ladder_15x15_36w | 12,646,539 | 14,001,950 | 12,657,556 | +10.7% | +0.1% |
| ladder_09x09_17w | 17,929,820 | 19,674,444 | 17,932,347 | +9.7% | +0.0% |
| ladder_15x15_40w | 4,078,191 | 4,481,481 | 4,091,455 | +9.9% | +0.3% |
| ladder_21x21_82w | 3,427,123 | 3,755,240 | 3,480,926 | +9.6% | +1.6% |

Greedy construction and sweep counts fell 3–6%; postprocess counts are unchanged.

## Method

- **Native.** Four arms: {code without, code with `enum_member/2`} x {11.1.1
  `2ecdb58d4`, 11.1.0 `6429d4aca`}, both swipl builds with `VMI_FUNCTIONS=ON`. Each
  code version is a `git archive` export. Benches: `run_arrange.pl --heavy --fixture
  ladder`, `--fixture real`, and `run_arrange_greedy.pl`. Four rounds, with the arm
  order rotated and reversed on alternate rounds. The figure per rung is the median
  over rounds of each run's minimum search wall. The reference is unchanged code on
  11.1.0. Load average was about 1.1–1.3.
- **WASM.** The 11.1.1 node `swipl.js` from `build.wasm` (same pin as the browser
  build) runs [`wasm_wall.pl`](2026-12-13-enum-member/wasm_wall.pl). That is the
  search goal of `wasm/test/inference_parity.pl`, timed with `call_time/2`: one
  discarded warm-up, then 3 reps per rung, in 4 interleaved rounds, giving 12
  samples per rung and code version. There is no 11.1.0 WASM build to compare with.
- Recipe: [`run_ab.sh`](2026-12-13-enum-member/run_ab.sh) and
  [`analyze.py`](2026-12-13-enum-member/analyze.py). Raw CSVs are in
  [`out/`](2026-12-13-enum-member/out/).

## Results

Native search wall, % vs unchanged code on 11.1.0:

| | 11.1.1 | 11.1.1 + enum_member | 11.1.0 + enum_member |
|---|---:|---:|---:|
| Ladder, 12 rungs, total | +9.3% | **−1.9%** | +1.5% |
| Real-word fixtures, total | +4.3% | **−4.4%** | −0.4% |
| ladder_15x15_34w | +9.8% | −2.2% | −1.0% |
| ladder_15x15_36w | +10.6% | −0.5% | +1.8% |
| ladder_09x09_17w | +10.7% | −1.8% | +3.3% |

Command wall (10 ms resolution): heavy ladder rungs go from +4–8% to −4.5–+1.9%. The
light rungs and every greedy command stay about +10 ms, because those commands are
dominated by 11.1.1's extra startup time, which this change doesn't touch.

WASM search wall (11.1.1 node build, median of 12):

| rung | without | with enum_member | change |
|---|---:|---:|---:|
| ladder_21x21_25w | 35.0 ms | 33.5 ms | −4.3% |
| ladder_15x15_28w | 44.5 ms | 43.0 ms | −3.4% |
| ladder_09x09_16w | 71.5 ms | 65.5 ms | −8.4% |
| ladder_15x15_32w | 104.0 ms | 100.0 ms | −3.8% |
| ladder_21x21_80w | 330.0 ms | 326.5 ms | −1.1% |
| ladder_15x15_34w | 806.5 ms | 737.0 ms | −8.6% |
| total | 1,391.5 ms | 1,305.5 ms | **−6.2%** |

## Conclusions

1. On 11.1.1, `enum_member/2` recovers all of the arrange search slowdown natively,
   and slightly more: −1.9% vs 11.1.0 on the ladder, −4.4% on real-word fixtures.
2. On 11.1.0 it is neutral (+1.5% / −0.4%), as expected: it is the same definition
   11.1.0's library used.
3. In the browser engine, search is 6.2% faster overall. The gain is smaller than
   natively on light rungs, and there is no 11.1.0 WASM reference, so it is not
   known whether WASM is fully back to 11.1.0's search speed.
4. 11.1.1's per-process startup cost (~6 ms native) and its WASM startup and
   first-arrange rise are not addressed by this change.
5. Remove `enum_member/2` if upstream restores member/2's old cost for these shapes
   (#1660). Re-run this A/B and the exact gates when doing so.
