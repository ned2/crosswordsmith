# SWI-Prolog member/2 regression (#1660): investigation, workaround and upstream fix

This record runs from 2026-12-13 to 2026-12-19. It covers how crosswordsmith found a
member/2 slowdown in SWI-Prolog 11.1.1, what was reported upstream, the fixes that were
considered, the local workaround, the maintainer's fix, and how the workaround was
retired on V11.1.2. Measurements live in four results records:

- [`2026-12-13-swi-version-ab.md`](../../benchmarks/results/2026-12-13-swi-version-ab.md):
  10.1.10 / 11.1.0 / 11.1.1 on the same machine.
- [`2026-12-13-enum-member.md`](../../benchmarks/results/2026-12-13-enum-member.md): the
  local workaround, native and WASM.
- [`2026-12-19-swi-member-upstream-fix.md`](../../benchmarks/results/2026-12-19-swi-member-upstream-fix.md):
  upstream's fix, with the issue reproduction and the direct-call test-suite run.
- [`2026-12-19-swi-11.1.2-member-ab.md`](../../benchmarks/results/2026-12-19-swi-11.1.2-member-ab.md):
  library member/2, the `member(X, L)` idiom and `enum_member/2` on V11.1.2, native and
  WASM.

## 1. Discovery

After moving the runtime to 11.1.1 (`2ecdb58d4`), arrange search inferences rose 8–11%
and search wall 5–18% compared with 11.1.0. A same-machine A/B ruled out the OS upgrade,
toolchain and `VMI_FUNCTIONS`, since cost per inference was unchanged. A port-count
profile diff of `ladder_15x15_12w` showed identical call counts for every crosswordsmith
predicate across 10.1.10, 11.1.0 and 11.1.1. All the extra inferences were in
library(lists):

- `'$memberchk'/3` was replaced by `'$member'/4`;
- `member_var/2` and `member_var_/3` were new;
- member/2 itself had more calls.

**Cause.** Upstream `815d55342` (2026-12-01, "faster member/2 and memberchk/2") rebuilt
member/2 for a bound element on a deterministic foreign `'$member'/4`. That predicate
does a trial `do_unify` plus undo in C and skips cells with `member_skip()`, while the
final unification is still done in Prolog. When most elements unify with the template,
as in `member(x(PPos, Pos), Crossings)` over integer pairs, each solution costs 3
inferences instead of 1, a foreign call, and a duplicated unification: ~3x the time.
Templates that reject most elements got faster, as the commit intended. An unbound
element took a new `member_var/2` loop, ~8% slower.

**Regression, or our own overfitting?** It was a genuine regression, for these reasons:

- **No crosswordsmith code relied on the old implementation.** No predicate's call
  count changed, and the one tuning decision that depended on library internals
  (memberchk, `docs/experiments.md` around line 901) was re-checked and still holds.
- **The pattern is ordinary Prolog.** A syntactic count of member/2 call sites in
  SWI's own `library/`, `boot/` and `packages/` at `2ecdb58d4` found 75% with a
  variable element, 11% destructuring pairs (`member(K-V, L)`, measured at 2.7–3.0x
  slower) and 9% with all-variable compound patterns.
- **Upstream's own timings missed this case.** The commit's measurements covered
  memberchk/2, bound atoms, compound elements and unbound enumeration, but not
  enumeration where most elements match a compound template.

No existing report was found on GitHub issues or PRs, on Discourse (the 11.1.1
announcement thread, t/9975) or in later upstream commits.

## 2. The report

SWI-Prolog has no written AI-contribution policy. Upstream carries 600+ commits with a
`Co-Authored-By: Claude` trailer, `815d55342` among them, and the maintainer's Discourse
post t/9701 says most recent contributions are implemented with Claude Code.

[#1660](https://github.com/SWI-Prolog/swipl-devel/issues/1660) was posted on 2026-12-13.
It contained:

- a standalone reproduction comparing the old and new definitions on the same binary,
  so the comparison isn't confounded across versions
  ([`member_repro.pl`](../../benchmarks/results/2026-12-19-swi-member-upstream-fix/repro/member_repro.pl));
- a results table (2.7–3.0x on dense cases; sparse cases faster);
- an 11.1.0 control;
- the cause;
- the application impact, without naming crosswordsmith;
- tentative fix directions;
- a footer disclosing AI assistance.

A follow-up comment with `member(_-_, Pairs)` timings and the call-site count was
drafted, then deferred and never posted; the fix made it moot.

## 3. Fix directions considered before reporting

All were prototyped against `2ecdb58d4` in isolated builds. Two independent review
passes checked them: semantics, adversarial cases and benchmark reruns under quiet load.

| direction | result | outcome |
|---|---|---|
| **Guarded direct call:** member_/3's second clause calls `'$member'/4` instead of re-entering member/2 | ~15–18% faster on dense lists. Matched the built-in on a 60-case semantic set (improper, partial and cyclic lists, non-linear and nested templates, freeze/dif wakeups, occurs_check, `ill_typed`). Upstream ctest 244/244 with and without it. The `T = [_\|_]` guard is required: without it the last solution leaves a choicepoint, and an improper tail raises on redo. | Lead suggestion in the issue |
| **C shortcut:** `'$member_fast'/4` proves a match on redo without a trial unification (same functor, arity ≤ 4, distinct plain variables opposite atomic values), else falls back to the seek from the same cell | 28–43% faster than the built-in on dense `p/2`, never slower than it. Up to 10% slower than the direct call when the proof fails. No gain for 8-argument records or list-shaped elements, which stay ~2.6–2.9x the old cost. 22/22 meaningful adversarial cases agree. | Offered in the issue but not proposed; parked as [`docs/experiments/member-certain-shortcut.patch`](../experiments/member-certain-shortcut.patch) |
| **Light-call variant** of the proof (`'$member_certain'/2`, `PL_FA_LIGHT`) | Faster on dense lists, but +3–6% on selective lookups | Not proposed |
| **Dispatch on template shape** (plain loop when every argument is unbound) | No help for `p(_,k)`; 1.6–4.8x slower on heterogeneous lists; loses cyclic-list detection | Rejected |
| **Nondeterministic `'$member'`** | Would need a GC-safe list cursor, which no existing nondeterministic built-in keeps (they hold an index or heap state; raw stack pointers go stale, cf. `a1d4da798`), and each redo would still enter C | Not pursued |

Common conclusion: without a VM change, every matching solution still pays for a
foreign call plus a trial unification. So the issue pointed at the per-solution cost on
the Prolog path and the recent VM work (head selection, light calls, cheaper clause
retry) as the better lever.

## 4. Local workaround: `enum_member/2` (`c73a757`, `ef2f6dc`)

`prolog/crosswordsmith/core.pl` gained `enum_member/2`, the pre-`815d55342` three-clause
definition, used at the eight arrange hot-path sites that profiling identified
(`find_intersecting_word/6`, `intersecting_source/7`, `shares_letter/2`,
`no_word_merge_bg/2`, `select_direct/10`). Results on 11.1.1:

- **Output and fill:** output byte-identical; fill untouched.
- **Inference counts:** arrange −5–10%, to within 0–3% of 11.1.0; greedy −3–6%.
- **Native search wall:** +9.3% → −1.9% vs 11.1.0.
- **WASM search wall:** −6.2%.
- **Startup:** unaffected.

Arrange and greedy baselines were re-recorded. Picking this up on the live site (a
vendored WASM bundle on the `2ecdb58d4` engine) needs only a new app `.qlf`; the engine
files are unchanged.

## 5. Upstream's fix: `8f44045e0` (2026-12-13, in V11.1.2)

The maintainer fixed it the same day, closing #1660 as "good enough, even in the worst
case": callers do real work with each member, which should outweigh enumeration. For
anything still hot, they suggested `member(X, L)` followed by a separate unification.
The design:

- **A VM instruction, not a foreign call.**
  `'$member'(Var, Var, FirstVar, FirstVar)` compiles to a new instruction, `B_MEMBER`.
  It scans the list inside the VM and binds Head and Tail directly to the matching cell.
  The GC learns about its uninitialised first-var slots (`pl-gc.c`).
- **No trial unification for common shapes.** `member_unifies()` accepts a cell
  without trying the unification when each argument pair is identical, equal atomics,
  or has a variable on one side, with up to 8 distinct variables. It is sufficient-only:
  Prolog still performs the real unification, so a false "may unify" costs only time.
  This is the C-shortcut idea from §3, generalised to any arity and moved into the VM,
  which also removes the foreign call per solution.
- **Rare cases stay in C.** Partial lists, non-list tails, cycles, stack overflow,
  signals and `vmi_builtin=false` fall back to `'$member'/4`. The scan loop,
  `member_scan()`, is shared by both.
- **One definition.** member/2 is a single definition for bound and unbound
  elements: `member_/3` is `( T == [] -> El = H ; ( El = H ; '$member'(...), member_(...) ) )`.
  `member_var` is gone.
- **Behaviour changes.** The last solution is now deterministic for bound elements
  too (`member(b, [a,b])`). `member(a, [a|c])` raises `type_error(list, c)` on
  backtracking, as documented, where it previously failed silently.

## 6. Evaluation of the fix (2026-12-19)

Measured as `2ecdb58d4` plus the upstream diff to `8f44045e0`, not V11.1.2 itself. Full
detail is in the 2026-12-19 results record.

- **Correct for us.** Upstream ctest 244/244. crosswordsmith output is byte-identical
  with and without `enum_member/2`, and the new improper-tail error never fires.
- **Reproduction.** Dense templates went from 2.7–3.0x to ~1.4x the old cost (the
  commit claims ~1.3x). Nested templates (`p(_,q(_))`) stay ~2x. Unbound enumeration
  is 1.18x, slightly worse than 11.1.1's 1.10x. A solution costs 2 inferences.
- **crosswordsmith, no workaround.** Ladder search +1.3% vs 11.1.0 (was +7.5%);
  real-word fixtures −3.8%. Inferences +3–5% (was +8–11%).
- **With `enum_member/2` on top.** A further ~3.5% (ladder) to ~4% (real-word) of
  search wall, and 3–5% fewer inferences.
- **Fill.** Search inferences fall 0.6–4.7%, with identical output.

## 7. Decision and reassessment

**Keep `enum_member/2` for now** (decided 2026-12-19 before the pin moved; superseded by
the outcome below). The deployed engine (`2ecdb58d4`) lacks the fix, and
on the fixed `member/2` it is still a small, risk-free win: same solutions, order and
determinism over proper lists.

**When the pin moves to V11.1.2 or later**, which is an open item in `docs/STATUS.md`:

1. Rebuild the native runtime and the WASM pin, then re-record all three baselines
   (fill counts move under the fix).
2. Re-run the base vs `enum_member/2` A/B on the new pin, natively and in WASM, with
   the scripts in the 2026-12-13 and 2026-12-19 results folders.
3. If the gain is still clearly above the A/B noise (per-rung swings are ±3–6%, so look
   at the totals), keep it and reword the `core.pl` comment from "works around a
   regression" to a measured micro-optimisation. If it is within noise, remove
   `enum_member/2`, return to library member/2 and re-record the baselines.

### Outcome on V11.1.2 (2026-12-19): `enum_member/2` replaced by the `member(X, L)` idiom

The pin moved to V11.1.2 (`abff34da4`). The A/B was re-run with the maintainer's
suggestion as a third arm: library member/2 at all eight sites, but the two crossing
sites written `member(Crossing, Crossings), Crossing = x(PPos, Pos)`. All three
variants produce byte-identical output.

- **Library member/2 alone recovers the regression natively.** Ladder search −0.4% vs
  11.1.0; real-word fixtures −4.5%.
- **The idiom and `enum_member/2` gain the same ~2–3% on top natively** (ladder −2.3%
  each vs library member/2; real-word −2.6% and −3.4%). The per-rung noise is ±3%, so
  the gain is real but small.
- **WASM cannot separate them** below ~2.5%: small-rung timings follow V8's tiering
  history in the process, not the code (see the results record). On the two stable
  heavy rungs all three are within ±2.6% and the idiom is never slower than library
  member/2.
- **Inferences.** The idiom counts exactly as library member/2 (+3–5% vs 11.1.0),
  because `B_MEMBER` and the inline unification are uncounted. `enum_member/2` stays
  within ±1% of 11.1.0. Counts are a cost proxy, not the cost, so this does not
  change the verdict.

**Decision:** keep the idiom, drop `enum_member/2`, and use library member/2 at the
other six sites. It matches the workaround's measured gain without a local copy of a
library predicate, and it is the form upstream recommends, so later library changes
are less likely to undo it. A `core.pl` comment at `find_intersecting_word/6` explains
why the crossing template is unified separately. Baselines were re-recorded with it.
The two C-level ideas (§3, `docs/experiments/member-certain-shortcut.patch`) stay
parked: upstream's `member_unifies()` covers the same ground.
