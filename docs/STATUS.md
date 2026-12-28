# crosswordsmith — Build status

Progress tracker for the work specified in [`design-spec.md`](./design-spec.md). This is the **system of record** for what is done / in progress / blocked. The spec says *what* and the [`arrange` plan](./arrange-implementation-plan.md) says *how*; this file says *where we are*.

**Update discipline:** move a row's status in the **same commit/PR** as the work. A component is `done` only when its referenced `AC-*` criteria pass (see the spec). Don't add rows for unspecified scope — spec it first (spec §-change discipline).

**Status legend:**

| Mark | Meaning |
|---|---|
| `not started` | Specified, nothing built yet |
| `in progress` | Actively being built |
| `done` | Built; its ACs pass |
| `blocked` ⊘ | Waiting on an open decision (see Open decisions) |
| `deferred` | Spec'd as DEFERRED — not buildable until its decisions resolve |

---

## Flavour A — `arrange` (spec §7 · plan phases)

**Architecture reframed by the design-exploration pass + confirmed by the Phase-1.5 gate (2026-06-30):** "deterministic MRV-first layout engine," not "branch-and-bound." The gate measured `best==first` on 4/5 fixtures, `prunes=0` on all 5, and the cap inert (0–1 of 8–26 words bind) — so the **B&B search superstructure, the admissible bound, the incremental delta, and the LNS pass are all dropped.** The engine = **construct + rescore (`layout_reward/4`) + emit**; best-effort + candidates ride the **greedy constructor**. See the plan's "Phase 1.5 — RESULT."

| Phase | Deliverable | Status | ACs |
|---|---|---|---|
| 1 | Scoring infra (`arrange.pl`): per-word `checked` + capped integer reward over a complete placement (the oracle) | **done** (oracle built + sanity-checked; `layout_reward/4`) | AC-ARR-9 |
| **1.5** | **Search-value gate**: measured whether search beats the first MRV incumbent | **done (2026-06-30): DESCOPE** — `best==first` 4/5, `prunes=0` 5/5, cap inert | — (decision gate) |
| 2 | Strict layout (fixed N): **construct + improve + emit** — greedy layouts improved step by step (`layout_improve.pl`), with an exhaustive search deciding whether there is a layout at all (`layout_proof.pl`; both 2026-12-28, A-F4), under one shared operation budget. Seeded requests start from a layout that the position-free MRV search finds from a random first word (`layout_search.pl`, 2026-12-25) and improve it in random order (2026-12-29, A-F5); place-all-or-fail; budget-aware 3-outcome semantics (`placed`/`infeasible`-names-words/`not_proven`) | **done** (`arrange_strict_solve/3`; validated, deterministic) | AC-ARR-1, AC-ARR-3, AC-ARR-4, AC-ARR-9, AC-ARR-10 |
| 3 | Sizing + emit framing: `--size N`; `fixed` (exact N×N) vs `max` (tight square crop, side max(H,W)), default `max` | **done** (`emit_arrange/4`; both framings validated) | AC-ARR-5 |
| 4 | Best-effort (drop): served by the **greedy constructor path** (drops naturally), not a drop-branch on the strict DFS; lexicographic most-placed → reward across seeds; report dropped | **done** (`arrange_best_effort/6`; +3 plunit tests) | AC-ARR-2 |
| 5 | Fragment seeding: parse emit-schema fragment (canonical + thin `[{answer,row,col,dir}]` forms, desugared at the parse boundary), reconcile by answer, pre-place + validate, search remainder (words-only) | **done** (`seed_from_fragment/6` + `arrange_fragment_strict/6` / `arrange_fragment_best_effort/7` + `load_fragment/4`; +17 plunit, 2 golden checks over 1 golden file; thin seeds reach `fill --seeds` too — see the fill row) | AC-FRAG-1, AC-FRAG-2, AC-FRAG-3, AC-FRAG-4, AC-EMIT-2 |
| 6 | Candidates: distinctness from **constructor breadth + greedy diversity**, τ-filtered (not top-K B&B leaves) | **done** (`arrange_candidates/6`; greedy pool: one layout per seed word plus transposes, translation-invariant placement distance, τ=0.30; +7 plunit, +1 golden) | AC-ARR-7 |
| 7 | CLI + migration: subcommand dispatch; `--enumerate`; README/`run_tests.sh`/golden updates | **done** (`crosswordsmith` script; `crossword.pl` library-ized then removed with the old-style migration hint once no pre-migration consumers remained; goldens run through the CLI; README rewritten; +1 plunit) | AC-CLI-1, AC-CLI-2, AC-CLI-3, AC-ARR-6, AC-ARR-8 |
| — | ~~LNS polish pass~~ — **dropped** by the Phase-1.5 gate (no reward headroom; bound never pruned) | dropped | — |

Reachability calibration (`--check-target`, ε, τ) is a **required pre-weighting step** against `toc_demo` (cap inert) + `quality_22` (cap active), not an afterthought (OD-9).

---

## Shared substrate (spec §6) & CLI (spec §5)

| Component | Status | Notes / ACs |
|---|---|---|
| Input & `meta` passthrough (§6.1) | **done** | `load_clues/2` + `doc_to_words/2` in `core.pl`; duplicate answers reject before search and arbitrary `meta` rejoins at emit. AC-IN-1/2 are regression-tested in `tests/core.plt`. |
| Square grid model (§6.2) | **done** | `init_grid/2` and the free-canvas legality primitives in `core.pl` serve production `arrange`; geometry, boundary, and crossing invariants are regression-tested. |
| Clue numbering & enumeration (§6.3) | **done** | `assign_clue_numbers/2` in `core.pl` and `answer_enumeration/2` in `export.pl`; AC-NUM-1 and AC-ENUM-1 are regression-tested. |
| Metric predicates (§6.4) | **done** | Shared metrics live in `metrics.pl`, consumed by `arrange` and `lint`; the former `quality.pl` split/rename is complete per [`source-structure-migration-plan.md`](./source-structure-migration-plan.md). |
| Emit / canonical JSON (§6.5) | **done** | Canonical sorted-key layout emit is shared by `arrange` and `fill`; determinism and emit→fragment round-trip cover AC-EMIT-1/2. |
| Fragment-grid primitive (§6.6) | **done** (words-only; canonical + thin forms) | Realized in arrange Phase 5 (`arrange.pl`): emit-schema parse + reconcile + pin-via-legality-core + remainder search. AC-FRAG-1/2/3/4 + AC-EMIT-2 pass. The thin `[{answer,row,col,dir}]` form desugars at the parse boundary (`load_fragment/4`) for both consumers — `arrange --fragment` (framed by `--size`/`--max-size`, default 15) and `fill --seeds` (framed by the fill grid's own side). Letter-level pins (ninas) remain future scope. |
| CLI contract + migration (§5) | **done** (all five verbs) | `crosswordsmith` dispatches `arrange` / `lint` / `export` / `grids` / `fill`, with common help, output-on-success, failure, quiet/verbose, and option-rejection contracts covered end to end. The root `crossword.pl` migration shim and old-style hint are retired. AC-CLI-1/2/3 and the verb-specific CLI ACs pass. |

---

## Flavour B (spec §8)

| Component | Spec | Status | Notes / ACs |
|---|---|---|---|
| `lint` (validator/profiles) | §8.1 | **done** (toc / blocked-uk / american / barred-ximenean) | `lint.pl` + `crosswordsmith lint` verb: per-word/per-rule PASS/WARN/FAIL report + verdict over the canonical layout JSON; reuses the shared metric predicates. AC-LINT-1/2/3/4. 18 plunit + 1 golden. **barred-ximenean built (OD-7 resolved, DP-3)**: primary-sourced Ximenean per-length unch band; symmetry relaxed to advisory. |
| `export` (ipuz v2 / Exolve) | §8.2 | **done** | `export.pl` + `crosswordsmith export --to ipuz\|exolve`: transformations of the canonical JSON. ipuz v2 (puzzle/solution/clues); Exolve plain text. Optional top-level `title`/`author` (json-output-spec §6.5) pass through when present — ipuz `title`/`author`, Exolve `exolve-title`/`exolve-setter`; nothing invented **except** Exolve's `exolve-title: Untitled` when a title is absent (Exet Save defence). The constant `exolve-id` is retired (Exolve auto-derives it) and the invented ipuz `"Untitled"` is dropped (P1 native-schema uplift, 2026-07-07). **Cell-styling subset rides through (P3 uplift, 2026-08-22)**: optional per-cell `circle`/`color` (json-output-spec §6.6) → ipuz object-form puzzle cells with StyleSpec / Exolve `@` decorators + grouped `exolve-colour` directives; unstyled layouts byte-unchanged. **Enumeration separators widened (P4 uplift, 2026-08-22)**: space/hyphen/**apostrophe/period** all derive enumerations (`DON'T`→`(3'1)`, `DR.NO`→`(2.2)`) and are stripped at every placement site (core.pl/metrics.pl), so punctuation answers can never place literal separator cells. AC-EXP-1/3 (structure + enumeration/clue preservation); AC-EXP-2 structure. Real kotwords/Exet ingestion is a manual step. |
| Stock-grid library / profiles | §8.3 | **done** | `stockgrid.pl` + `grids/` (mask schema OD-5, grid set OD-6). Ships 4 lint-validated 180°-symmetric grids (`blocked_13a`/`13b`/`15a`, plus `amer11` — the American-style 11×11 promoted from the fill-quality benchmark as the DP-9 demo pairing); legality is a CI regression (plunit). LOCKED. |
| `grids` (scored grid generator) | §8.3a | **done** | `gridgen.pl` + `crosswordsmith grids`, with three rubrics in `rubrics/` (DP-12, 2026-12-28). AC-GRID-1…8 pass. No generated set is bundled until an app needs one, and there is no browser operation yet. American grids are slow (25 s at 15×15, minutes at 21×21). |
| `fill` engine (grid-first, open-dict) | §8.4 | **done** | `fill.pl` + `crosswordsmith fill`: scored dictionary ingestion and pruning (§8.4a), budget/seed/shuffle controls (§8.4b), and MAC propagation + dom/wdeg + deterministic diversified restarts (§8.4c). Canonical/thin seeds are hard pins; capacity failures are cleanly reported. The tiny sample remains the default, `dicts/cwl50.dict` is the bundled opt-in scored lexicon, and UK-style grids still want a user-supplied UK list. AC-FILL-1…15 pass. |
| Backlog features | §8.5 | — | Unspecified; each needs its own decision pass before it gets a row here. **CWL bundling: resolved + built (DP-9, 2026-07-16)** — `dicts/cwl50.dict` (MIT Collaborative Word List clean-floor derivative, pinned snapshot, 252,200 entries) + `scripts/fetch-cwl.sh`; `--dict` default unchanged; grounding + two newly-measured engine stack envelopes in [`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md). **Capacity robustness: resolved + built the same day (DP-10)** — both overflow modes now fail as a clean one-line §5.1 report with remedies (AC-FILL-15, [`plans/fill-capacity-cleanfail.md`](./plans/fill-capacity-cleanfail.md)). **Fill memory: built (DP-11, 2026-12-25)** — index built one word length at a time, and only the grid's slot lengths loaded (AC-FILL-17). **Seeded load walk: resolved + built (A2-KS, same day)** — exact-sequence Fenwick replay cut the `cwl50` reproducer 171.14s → 9.57s with all seed/output contracts unchanged. The rest of the backlog table remains open. |

---

## Open decisions (spec §10) — these gate `blocked`/`deferred` rows above

| # | Gates | Status |
|---|---|---|
| OD-1 | `fill`: blocked-only v1 vs barred-compatible from start | **resolved (DP-1): blocked-only** |
| OD-2 | `fill`: dictionary integration + default lexicon | **resolved (DP-2/DP-9): in-memory pattern index; tiny sample default; opt-in bundled CWL; arbitrary text dictionaries via `--dict`** |
| OD-3 | `fill`: seed/fragment semantics into open-dict fill | **resolved (DP-1): pin-and-fill (fragment primitive)** |
| OD-4 | `fill`: v1 profiles + no-fill failure contract | **resolved (DP-2): stock-grids-as-profiles; report unfillable slots + fail** |
| OD-5 | Stock-grid: template schema | **resolved (DP-1): black-square mask (slots derived)** |
| OD-6 | Stock-grid: which grids seed the library | **resolved: ships blocked_13a/13b/15a + amer11 (lint-validated)** |
| OD-7 | `lint`: barred-Ximenean unch table + barred symmetry codes | **resolved (DP-3): Ximenean band primary-sourced + built; symmetry relaxed** |
| OD-8 | Backlog: per-feature decision pass | open |
| OD-9 | `arrange` impl detail: ε/target/τ calibration, thin-form syntax, dup-answer disambiguation | **resolved (DP-1 + follow-through): 5:1 / ceil(L/2) / τ=0.30; canonical + thin fragments landed for arrange/fill; input answers must be unique** |

---

## At a glance

- **All specified engine surfaces are built:** shared substrate + canonical JSON, `arrange`, `lint`, `export`, stock grids, the scored `grids` generator, and the scored MAC/dom-wdeg `fill` engine. The CLI exposes all five verbs.
- **The WASM SDK exposes four of the five verbs, all but `grids`** (2026-08-22):
  browser `fill` takes an in-memory stock-grid object + dictionary text +
  optional canonical/thin seeds, and is CLI-golden-locked under the real WASM
  VM and composed through lint/export in headless Chrome.
- **No engine implementation is in progress, blocked, or deferred.** OD-8 is the only open decision: each §8.5 backlog feature needs a decision pass + spec + plan before implementation.
- **Current native verification (2026-08-22, browser fill):** `make test` passes 562 plunit assertions, 21 golden comparisons, 9 exit-code checks, 2 clean-failure checks, and 10 stdout/stderr contract checks.
- **Manual release check:** real kotwords/Exet ingestion remains human-in-the-loop; use [`exet-verification.md`](./exet-verification.md).
- **Dropped (by the gate):** `arrange` B&B search loop, admissible bound, incremental delta, LNS polish.
- **Audited + remediated (2026-06-30): done.** A full multi-agent code review found 16 findings; **all 16 are resolved** and all four coverage gaps are closed. See *Audit & remediation* below and [`revamp-audit-findings.md`](./revamp-audit-findings.md).

### Research-derived backlog priorities (2026-07-15 baseline)

A 2026 competitive re-scan ([`research/setter-tool-landscape-2026.md`](./research/setter-tool-landscape-2026.md), three verification passes) re-baselined crosswordsmith against the current field and identified three high-leverage backlog items across the engine and its `xword` companion. **Items 1 (scored fill) and 2 (`xword` analysis verbs) are built; item 3 (clue stockpile) remains an engine OD-8 item needing a decision pass + spec + plan.** Tracked in their home specs:

| # | Item | Home | Why now | Status |
|---|---|---|---|---|
| 1 | **Scored fill** (`fill --min-score` + fill-quality report) | design-spec **§8.4a–c** | The original top competitive gap; its measurement also led to the search-lever and MAC/dom-wdeg follow-through. | **built (2026-07-15/16)** — scored ingestion/reporting, budget/variety controls, the upgraded search core, CWL pairing, and permanent quality/performance gates all landed. See [`plans/scored-fill-implementation.md`](./plans/scored-fill-implementation.md), [`plans/fill-search-levers-implementation.md`](./plans/fill-search-levers-implementation.md), and [`plans/fill-mac-dwd-implementation.md`](./plans/fill-mac-dwd-implementation.md). |
| 2 | **`stats` + `diff` verbs** on `xword` | [`xword-status.md`](./xword-status.md) ★ · [`plans/xword-analysis-verbs.md`](./plans/xword-analysis-verbs.md) | The differentiated "breadth" first cut (read-only, deterministic, hub-amplifying) — research says compete on render + hub, not convert coverage. | **built (D10-D12, 2026-07-19)** — descriptive human/JSON stats + normalised structural diff with result exits 0/1/2; 155 xword tests pass |
| 3 | **Clue stockpile keyed by answer** (`meta`) | design-spec §8.5 ★ | Unserved across the entire surveyed field (both passes) — a genuine differentiator, low-effort, pure `meta` plumbing. | needs decision pass + spec + plan |

These do not change any `done` engine row above. Only item 3 sits under the still-open engine **OD-8**; `xword` has its own spec/status tracker. The full ranked, surface-split roadmap is in the research doc §F.

### Engine and browser backlog (2026-12-26)

Left over from the browser performance and memory work. None is urgent or started.

| # | Item | What is known | Next step |
|---|---|---|---|
| 1 | **Same fill, different result.** Near the 256 MB stack limit, one request can succeed and the next identical one return `resource_exhausted`. | The case seen: the 172,823-word `enable1` list on a grid with slots of 12 different lengths (2 to 15), in Chrome. It worked once, then failed three times in a row. The outcome depends on when Prolog collects garbage ([`../wasm/README.md`](../wasm/README.md), "Large word lists"). | Make a borderline request end the same way every time, either by collecting garbage at fixed points during the load or by using less memory. Test: repeat that fill in one worker. The grid is 15x15 with every second row all black, and the other rows split into across slots of 3+11, 4+10, 6+8, 7+7, 13, 12+2, 14 and 15. |
| 2 | **Big fills on a real phone.** | A fill with `enable1` peaks at about 500 MB of WASM memory. Measured on one laptop only; a phone browser may end the tab before the engine reports an error. | Open a test page on a phone, fill with `enable_50k` and then `enable1`, and record the result and any crash. Then document a safe list size for phones. Needs a person with the phone. |
| 3 | **A build on another computer.** | Two builds on one machine, with different folders, file systems, toolchain copies, `HOME`, language and time zone, gave byte-identical files. A different computer is untested. | Run `wasm/build/build-wasm.sh` on a second machine or in CI and compare the `buildId` in `build-manifest.json`. |
| 4 | **Trim three more library predicates.** | The build reports "3 more library ones could be: --update-drop". The saving is tiny. | At the next engine change, run `make-state.sh --update-drop` and review the diff of `state-drop.txt` ([`../wasm/README.md`](../wasm/README.md)). Not worth a release alone: a new engine file costs each returning visitor a download. |

### Audit & remediation (2026-06-30) — done

A full 7-lane multi-agent code review (spec-conformance AC-by-AC, per-module correctness for `arrange`/`fill`/`lint`/`stockgrid`/`export`, CLI + cross-cutting invariants, tests + docs integrity) with adversarial per-finding verification produced **16 findings** (2 high, 2 med, 11 low, 1 nit); **all 16 are fixed**. Highlights:

- **The two high defects were real correctness bugs, now fixed + regression-tested:** hyphenated answers placed a literal `-` grid cell (R1); a `fill` seed absent from the dictionary rejected a grid that has a legal fill (R2).
- **`--check-target` (§7.2 MUST) was implemented** during remediation (R8), resolving a LOCKED spec self-contradiction.
- **Doc/spec drift swept:** stale test counts, `AGENTS.md`, §6.5 word-object fields, the stock-grid `symmetry` annotation, and the mislabelled UKACD18 license.

The audit's **four coverage gaps are all closed:**

- **INV-4 license/provenance** — audited every bundled/vendored asset; **no AC-X-4 violation**. Corrected UKACD18's license (redistributable freeware, ship its notice verbatim — **not** BSD-3) and flagged the vendored SWI manual as CC BY-SA 3.0.
- **§7.3 worst-case latency** — strict search ran two non-transpose corner representatives under one shared operation-wide inference budget (replaced 2026-12-25, `docs/experiments.md` A-F1; R7 introduced sharing before E-H1 removed transpose twins; `toc_demo`@15 ≈100 s → ≈28 s at the R7 step).
- **INV-2 determinism** — `tests/determinism_fuzz.sh` (`make fuzz`): a 54-case verb × flag × degenerate-input fuzz, each run as 3 processes for byte-identity; **INV-2 holds (0 nondeterministic cases, 0 hangs)**.
- **AC-EXP-2 Exet round-trip** — un-automatable in-repo; a step-by-step manual checklist + audit log ships at [`exet-verification.md`](./exet-verification.md) (the one remaining human-in-the-loop step).

Full per-finding record + remediation log: [`revamp-audit-findings.md`](./revamp-audit-findings.md). Post-remediation suite: **168 plunit + 8 goldens + 3 CLI exit-code checks** (`make test`), plus the on-demand `make fuzz`.

### SWI-Prolog idiom audit (2026-07-01) — remediation done

A 5-lane parallel review swept the *whole* current core (`crossword.pl`, `arrange.pl`, `fill.pl`, `lint.pl`, `quality.pl`, `export.pl`, `stockgrid.pl` + harness) specifically for **predicate-use correctness, stdlib reuse, and idiom**, grounding every claim in the version-matched SWI manual under [`reference/swi-manual/`](./reference/swi-manual/). Verdict: high-quality, idiomatic Prolog — **no deprecated predicates, no `format/2` mismatches, no state leaks**. Produced **17 findings (0 high · 4 med · 7 low · 5 nit)**; **all 17 are now fixed** under the adopted SWI 10.1.10 runtime:

- **P1 (med, the only behaviour-risk item): fixed** — a one-cell `is_end_cell(down,…)` off-by-one (`crossword.pl`, `>=` → `>`) let a down word merge collinearly at cell `(L-1)*L`; fixed + 4 regression plunit, all goldens byte-identical.
- **P2 (med): fixed** — dropped the broad `catch/3` in both engines (`call_with_inference_limit/3` handles the budget itself, so it only ever swallowed real errors); a genuine error now surfaces via `main/0` instead of as "infeasible". +2 plunit.
- **P3/P4 (med): fixed** — two hot-path efficiency wins, benchmarked in INFERENCES: `fill` MRV counting no longer materializes candidate lists (**−56%** on the counting map), and the checked-bitmap metric is hoisted into `quality.pl` with `dir_cells` computed once per lint run (**−31%** `lint_run(toc)`).
- **P8 (low·B): fixed after SWI 10.1.10 adoption** — the existing `entry_letters/2` now replaces the three duplicated inline letter-normalization blocks. This cleanup was originally rejected on SWI 10.0.2 because the `assign_words_inc/9` production search loop triggered a GC-related stack overflow; SWI 10.1.10 no longer reproduces the failure, and the full suite passes after regenerating JSON goldens for 10.1.10 pretty-printer whitespace. **P17** was resolved as **doc** (invariant comments, not throws).

Post-remediation suite: **179 plunit + 8 goldens + 3 CLI exit-code checks** (`make test`), plus `make fuzz` (54 cases). Per-finding record + remediation log (checklist + per-commit hashes): [`prolog-idiom-audit-findings.md`](./prolog-idiom-audit-findings.md). **Status: done as of 2026-07-02.**

### SWI-Prolog purity & cut audit (2026-07-06) — remediation done

A whole-core cut/impurity census plus six controlled, benchmark-gated experiments (the first audit in the series to *measure* its recommendations), grounded in the version-matched SWI 10.1.10 manual. Verdict: **zero high-severity findings** — the cleanest surface in the series. Applied 18 measured cut/purity steps (14 cuts + 9 `once/1` deleted; −6% RSS on 21×21 heavy rungs, −17…−18% greedy wall, −0.78…−2.9% fill `search_inf` where counted work shrank), with a published negative control proving where cuts must stay. Backlog: **63 findings** (C1–C47 sweep + C48–C63 browser.pl addendum), now **63/63 dispositioned** (fixed, with C42/C46 wont-fix and C44(c) reverted on measurement). The one export cleanup initially deferred has since landed; see the de-accretion roadmap. Full per-finding record + remediation log: [`prolog-purity-audit-findings.md`](./prolog-purity-audit-findings.md). **Status: done as of 2026-07-06.**

### SWI-Prolog 11.x migration (2026-11-28/29) — done except one external-data gate

Runtime moved from `10.1.10-17-gaa6289399` to `11.1.0-31-g6429d4aca`, natively and in the browser build. Branch `swi-11-goldens`.

- **Native goldens:** six regenerated. The diff is whitespace only, because 11.x `json_write_dict` indents nested arrays differently. 10.1.x now fails them (README Requirements).
- **WASM:** `SWIPL_COMMIT` pinned to `6429d4aca`. Rebuilt from an empty `build.wasm` (a stale tree fails; see [`../wasm/README.md`](../wasm/README.md)). Payload re-recorded: `swipl-web.wasm` 1.40 → 1.63 MB raw, 445 → 508 KB brotli. Third-party notices re-verified. The inference parity gate is now near, not exact: WASM counts 58–566 below native per rung (≤0.3%), because upstream inlines `is/2` differently (`lists:sum_list/3`). Layouts are identical.
- **Benchmarks:** arrange, greedy and fill baselines plus the identity manifests re-recorded together. Strict and greedy counts fell 8–10%; most fill rungs moved <1% (`g17_50k` −11%). Layout identity is proven unchanged, not just inferred. Converting 11.x output back to 10.1.10 whitespace reproduces the pre-migration arrange rows and greedy digest (`ffc32b71…`) exactly. The rule: every line that is a tab, optional spaces, then `[` or `{` had one more space after the tab; this held for 562/562 such lines across the goldens. Fill identity matched unchanged. `make fuzz` (66 cases) and `make bench-fill-exact` pass.
- **Docs:** the local SWI manual is regenerated for 11.1.0. Source comments that cited 10.1.10 behaviour were re-probed: three still hold. `abolish_module_tables/1` is no longer constant-cost, but it stays inside the C1 history-independence tolerance (see `reset_search_memos/0` in `core.pl`).
- **xword:** `make test-xword` passes (311). `make xword-parity` gives the same result as before: exolve byte-identical, ipuz formatting-only diff (best-effort, §14).
- **11.1.1 update (2026-12-13, branch `swi-11.1.1`):** native runtime and WASM pin both moved to `11.1.1-133-g2ecdb58d4`.
  - WASM: rebuilt from an empty `build.wasm`; `make test-wasm` passes. Parity offsets vs native are identical to the 11.1.0 pin (−58 to −566 per rung, same layouts). Upstream's `-Os` build shrank `swipl-web.wasm` 1.63 → 1.39 MB raw (508 → 476 KB brotli); shipped set 753 → 724 KB brotli. Startup and first-arrange timings rose (minimums +6–19%); informational only. The native A/B below rules out the OS upgrade, so this is likely upstream (11.1.1's VM changes plus `-Os`), but it was not measured separately in WASM. Notices re-verified: no quoted text changed.
  - Goldens and all four identity manifests (arrange, greedy, fill CLI, fill artifact) pass unchanged, so output is byte-identical.
  - Baselines re-recorded. Strict arrange counts rose 8–11% and greedy 4–10%, back to within ~1% of 10.1.10. Fill search counts rose under 0.1%.
  - Wall times, attributed by a same-machine A/B (2026-12-13): 10.1.10, 11.1.0 and 11.1.1 built from the `~/src/swipl-devel` objects with today's GCC 15.3, same flags, `VMI_FUNCTIONS=OFF`; two interleaved rounds of every bench. The OS upgrade is not the cause: the rebuilt 11.1.0 runs the 500M-inference latency probe in 28.7 s, matching its 2026-11-28 record. The slowdown is 11.1.1's own:
    - Arrange search wall is +5–18% vs 11.1.0, tracking the +8–11% inference rise (the probe, fixed at 500M inferences, is +0.4%: same cost per inference, more inferences per unit of work). CLI command +5–13%. Greedy commands about +10 ms.
    - CLI startup is about +6 ms (`crosswordsmith --help` 75.6 → 81.3 ms minimum), not ~100 ms; the earlier figure compared CLI against bare `swipl`. Peak RSS is about +1 MB (+5–6%).
    - Fill wall is load-dominated and mostly 3–11% *faster* on 11.1.1 (`g17_50k` +6%), except `g09_full` and `g13_full`: +25% wall, with peak RSS 0.64–0.74 → 1.85 GB, reproducible every round (search counts +0.3%). A memory high-water step, not more work.
    - 11.x stays well ahead of 10.1.10 on the same toolchain: 10.1.10 is +25% on the probe and +27–45% on arrange search vs 11.1.0.
    - `VMI_FUNCTIONS=ON` (upstream's GCC default since `fe54ef75b`, 2026-10-16; the persistent `build/` had kept a stale cached OFF) gains nothing: 11.1.0 ON vs OFF is within ±5% everywhere, the probe +4%. The installed native build was nevertheless moved to upstream defaults the same day (`cmake -U VMI_FUNCTIONS build`; a fresh default configure differs in nothing else). `make test`, all four identity checks and all three exact inference gates pass unchanged: the flag moves neither output nor counts.
    - Full tables, recipe and raw CSVs: [`../benchmarks/results/2026-12-13-swi-version-ab.md`](../benchmarks/results/2026-12-13-swi-version-ab.md).
    - The scratch rebuilds (packages trimmed, no git describe) count 58–214 inferences below the recorded 11.1.0 baseline (≤0.13%), the same size as the WASM parity offsets. Wall comparisons are unaffected.
  - **member/2 slowdown worked around (2026-12-13).** The +8–11% inference rise traced to upstream `815d55342` (member/2 rebuilt on a foreign `'$member'/4` trial unification; ~3x per solution when most elements unify with the template). Reported as [SWI-Prolog/swipl-devel#1660](https://github.com/SWI-Prolog/swipl-devel/issues/1660). `core.pl` now enumerates the eight arrange hot-path lists with `enum_member/2`, the old three-clause definition. Output is byte-identical (goldens and all four identity manifests unchanged; fill counts identical). Arrange and greedy baselines re-recorded: arrange counts −5–10%, now within 0.0–0.3% of 11.1.0 on heavy rungs and 0.1–2.9% on light ones; greedy −3–6%. Ladder search wall on 11.1.1 went from +9.3% vs 11.1.0 to −1.9%, real-word fixtures +4.3% → −4.4%; WASM search wall −6.2% (−8.6% on `ladder_15x15_34w`). 11.1.1's ~6 ms startup cost is unaffected. Details: [`../benchmarks/results/2026-12-13-enum-member.md`](../benchmarks/results/2026-12-13-enum-member.md).
  - **Upstream fix measured (2026-12-19).** Upstream fixed #1660 the same day in `8f44045e0` (member/2 on a new `B_MEMBER` VM instruction; included in V11.1.2). Built as `2ecdb58d4` + that diff: upstream ctest 244/244; crosswordsmith output byte-identical with and without `enum_member/2`. Without the workaround, ladder search is +1.3% vs 11.1.0 (was +7.5%) and inferences +3–5% (was +8–11%). `enum_member/2` still saves ~3.5–4% search wall and 3–5% inferences on top, so it stays until the pin upgrade re-measures it. The fix also lowers fill search counts 0.6–4.7% (identical output). Story and decisions: [`research/swi-member-1660.md`](./research/swi-member-1660.md); data: [`../benchmarks/results/2026-12-19-swi-member-upstream-fix.md`](../benchmarks/results/2026-12-19-swi-member-upstream-fix.md).
  - Source-comment claims re-probed with identical numbers.
  - The manual is regenerated. `build-swi-manual.sh` now wraps `<pre>` bodies in `<code>`, because pandoc 3.11 otherwise drops every code block.
- **11.1.2 update (2026-12-19, branch `swi-11.1.2`):** native runtime and WASM pin both moved to the V11.1.2 release tag (`abff34da4`), which includes upstream's member/2 fix. All 41 submodules were verified at their gitlinks before building, and the native install was checked against the package sources.
  - WASM: rebuilt from an empty `build.wasm`; `make test-wasm` passes. Parity offsets vs native are unchanged (−58 to −566 per rung, same layouts). Notices re-verified: no licence or vendored path changed between the pins.
  - **Browser startup regression found and fixed.** 11.1.2's `library(aggregate)` now loads `library(apply_macros)` (which loads `yall`), and neither was in the preload keep-list. Every worker logged a `source_sink` error at startup and spent ~110 ms reporting it: readiness rose from ~198 to ~313 ms (SDK) and ~169 to ~277 ms (raw worker); per-phase timing put all of it in the app `.qlf` consult (45 → 156 ms), with engine boot unchanged. The battery passed anyway, because `headless.mjs` only printed page logs. Fixed by adding `apply_macros.qlf` and `yall.qlf` to `wasm/build/preload-profile.txt` (26 files), and `headless.mjs` now fails on any Prolog `ERROR:`/`Warning:` or `source_sink` page-log line (verified red on the broken image). After the fix, readiness is within ~3 ms of the 11.1.1 bundle on the same Chrome (SDK median 202 vs 198 ms). Payload: `swipl-web.wasm` 1.39 MB raw (476 → 477 KB brotli), `swipl-web.data` 207 → 216 KB raw; shipped set 724 → 732 KB brotli.
  - Goldens and all four identity manifests pass unchanged, so output is byte-identical. `make test` passes.
  - **`enum_member/2` replaced by the `member(X, L)` idiom.** A three-way A/B (library member/2, the maintainer's `member(Crossing, Crossings), Crossing = x(PPos, Pos)` at the two crossing sites, and `enum_member/2`) found that library member/2 alone is level with 11.1.0 (ladder search −0.4%) and that the idiom and `enum_member/2` gain the same ~2–3% natively; WASM cannot separate them. The idiom won as the simpler, upstream-recommended form; the other six sites use library member/2. Data: [`../benchmarks/results/2026-12-19-swi-11.1.2-member-ab.md`](../benchmarks/results/2026-12-19-swi-11.1.2-member-ab.md); decision: [`research/swi-member-1660.md`](./research/swi-member-1660.md) §7.
  - Baselines re-recorded with the idiom. Strict arrange search counts are +0.0–4.6% vs the 11.1.1 baseline (3–5% above 11.1.0, because `B_MEMBER` work is uncounted while the old `enum_member/2` calls were counted); greedy −1.2 to +3.5%. Fill search counts fell 0.3–4.5% (grid counts <1%) from upstream's fix alone.
  - Source-comment claims re-probed with identical numbers; the local manual is regenerated for 11.1.2.
- **Open:** the AC-FILL-12 fill-quality gate (`make bench-fill-quality-check STW=…`) has not been run under 11.x. It needs the external STW snapshot, which isn't on this machine; see [`../benchmarks/fill_quality/README.md`](../benchmarks/fill_quality/README.md) for the snapshot's provenance gap.

### De-accretion / retirement roadmap

The new `arrange` engine grew on top of the old machinery's primitives and orphaned its drivers. Tracking the cleanup so it doesn't just accrete:

- **Done (2026-07-03):** source-structure + module migration, per
  [`source-structure-migration-plan.md`](./source-structure-migration-plan.md)
  (all phases complete; per-phase record + deviations in the plan's
  checklists). End state: implementation under `prolog/crosswordsmith/`, one
  module per file (`crosswordsmith_{core,metrics,arrange,lint,export,
  stockgrid,fill}`) with explicit export lists; root `load.pl` (alias + the
  seven `use_module`s) is the single loader for driver/tests/benchmarks;
  the old root `crossword.pl` migration shim has been retired; `quality.pl`
  retired by rename to `metrics.pl`, the greedy constructor now lives in
  `arrange.pl`, and lint's metrics-only dependency boundary is enforced by
  imports. White-box tests reach internals as `Module:Pred(...)`; exports
  carry only the real inter-module/CLI/benchmark API. Notable deviations
  from the plan's verified map, found at module-ization: four extra exports
  with real consumers (`add_word_cells/3`, `emit_arrange/4`, `valid_loc/1`,
  `strategies/1` — closure references and latent paths that call-site greps
  missed; `list_undefined` is the gate that catches them).
- **Done:** removed the dead Phase-1.5 `gate_*` measurement harness + the orphaned `arrange_*_run` convenience runners (the `crosswordsmith` CLI is the entry point); `arrange.pl` 903 → 729 lines. The CLI fragment path now checks input uniqueness like the other modes.
- **Done (lint phase, opening move):** **deleted the dead `--quality` engine** from `quality.pl` (`quality_solve`/`quality_layout`/`grid_candidates`/`layout_score`/`quality_weights`/the floor subsystem) + its 9 tests; `quality.pl` 318 → 213 lines, re-framed as "shared metrics + the greedy density constructor." The lint-rule metrics (`word_meets_half`/`word_max_unch_run`/`checked_cells`/`dir_cells`/`word_checked_count`) now live in a file with no dead weight, ready for `lint` to consume.
- **Superseded (2026-07-02):** the deferred "relocate the shared metric predicates from `quality.pl` into `crossword.pl`" tidy-up is dropped — spec §4 now keeps metrics as a separate module (`prolog/crosswordsmith/metrics.pl`), preserving lint's metrics-only dependency boundary. Instead, `quality.pl` is renamed to `metrics.pl` and sheds the greedy constructor to `arrange.pl`: [`source-structure-migration-plan.md`](./source-structure-migration-plan.md) Phases 2–3.
- **Done (2026-07-07 — dissolution executed):** the legacy `crossword/3,4` top-level and the alternate strategies `baseline`/`mrv`/`mrv_capped` stay (the recorded keep decision stands — they are the evidence base for choosing `mrv_inc`, the only production strategy), now **relabelled and test-migrated off the production path**: `crossword/3,4` carries a RESEARCH/BENCHMARK-ONLY banner in `core.pl` (internal, routes through `find_crossword/6`'s C1/C48 seam); `strategies/1`'s PlDoc names all three live research-strategy consumers (`bench-matrix`, `start_sensitivity.pl`, and the `baseline` enumeration oracle guarding the **production** `all_crossword/5` / `arrange --enumerate` seam — do not "clean up" `all_crossword/5`, it is production); `tests/crossword.plt` renamed to `tests/core.plt` (suite-per-module naming) with its 8 production-machinery emit/CLI tests re-pointed at the exported seams (`solve_emit_json` helper = `crossword/4`'s exact composition) and 2 re-purposed tests kept under a research-surface banner (driver glue: default-strategy resolution + uniqueness-check-before-search ordering). Test-count delta: 0. The `legacy_main` migration shim was verified already absent from code (2026-07-07; only doc mentions remain). Ref: [`plans/legacy-surface-dissolution.md`](./plans/legacy-surface-dissolution.md).
- **Done (2026-07-06 — trigger fired):** export `crosswordsmith_arrange:arrange_best_layout/6`. The thin-form work (AC-FRAG-4) changed `arrange.pl`'s export surface, which was the recorded trigger. `/6` is now on the export list with a PlDoc contract (`is det`, probe-verified); the benchmark search sampler (`benchmarks/subjects.pl`) plain-imports it and the sanctioned white-box annotation (C25, commit `085a44c`) is retired. The access point itself is unchanged — every recorded `search_inf` baseline is defined against `/6` and the ratchet verified every gated count unmoved (+0.00%, core + `--heavy`). Ref: [`prolog-purity-audit-findings.md`](./prolog-purity-audit-findings.md) C25.
- **Done (2026-07-06):** export the five `crosswordsmith_fill` benchmark seams — `load_dict/3`, `fill_grid/4`, `fill_attempt/8`, `apply_seeds/4`, `seeded_slot/2`. Fresh observation during the C25 closure (no pre-existing deferred row): `benchmarks/fill_subjects.pl` reached these as un-annotated `crosswordsmith_fill:Pred(...)` white-box — the exact pattern C25 retired for arrange. Now on `fill.pl`'s export list with PlDoc contracts (det tags probe-verified on the benchmark call shapes, incl. both `fill_attempt/8` outcome paths); `fill_subjects.pl` plain-imports them. `fill_attempt/7` stays internal (default-budget delegate, mirroring `arrange_best_layout/5`). The seams themselves are unchanged — every `fill_baseline.json` / `fill_identity.sha256` count is defined against these predicates and the fill ratchet verified every gated count unmoved (+0.00%, core + `--heavy`; identity digests all match). The retired point-in-time campaign probes are recoverable from the commits and patch recipes in [`benchmark-probe-historical-reconstruction.md`](./research/benchmark-probe-historical-reconstruction.md); permanent callers use the exported seams directly.
- **Done (2026-07-07 — invented-metadata retirement, P1 native-schema uplift):** `export.pl` stops fabricating data it never had. The ipuz transform no longer injects a `"title": "Untitled"` (both title/author are optional in ipuz, so kotwords is unaffected), and the Exolve transform drops the constant `exolve-id: crosswordsmith-export` (Exolve documents id as optional and auto-derives it from a content signature — a constant carried no information and did not preserve solving state across edits, per xword-spec ~:242). The one invented value that STAYS is Exolve's `exolve-title: Untitled` when the layout is title-less — a format-ecosystem requirement, not parity-chasing (Exet's Save crashes on a null title, [`exet-verification.md`](./exet-verification.md)), now emitted only when no title is present. In its place the engine passes through the optional top-level `title`/`author` when a layout carries them (json-output-spec §6.5; `arrange` still emits neither). Two goldens shifted intentionally (`export_bundled_17.ipuz` loses the title line; `.exolve` loses the id line); one new titled+authored fixture (`fixtures/titled_layout.json`) byte-pins pass-through. Export outside the gated paths — arrange + fill `search_inf` ratchets +0.00%. Ref: [`plans/native-schema-uplift-plan.md`](./plans/native-schema-uplift-plan.md) P1.
