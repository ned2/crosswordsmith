# crosswordsmith — Design Specification

**Status: normative.** This is the single source of truth for *what* crosswordsmith is, what it is not, and how you know a piece is done. It exists to stop the program growing by accretion: nothing gets built that is not specified here, and this document only grows by a **deliberate decision pass**, never organically during implementation.

## How to read this document

- Every component is tagged **LOCKED**, **PARTIAL**, or **DEFERRED**:
  - **LOCKED** — decided; has acceptance criteria; ready to implement against.
  - **PARTIAL** — direction decided, some sub-decisions still open (flagged inline + in the register).
  - **DEFERRED** — design *intent* recorded and bounded, but **not buildable** until a future decision pass resolves its open decisions (see §10). Writing code for a DEFERRED component is itself scope creep.
- Acceptance criteria are written as observable, testable statements with stable IDs (`AC-<area>-<n>`). They are the test contract: a component is "done" when its ACs pass.
- Keywords **MUST / SHOULD / MAY** carry their usual normative force.

### Relationship to the other docs

| Doc | Role | Layer |
|---|---|---|
| [`cryptic-setter-research.md`](./cryptic-setter-research.md) | **Why** — discovery, evidence, rationale (exploratory) | Cited *from* here |
| **`design-spec.md`** (this) | **What** + acceptance criteria (normative) | Source of truth |
| [`arrange-implementation-plan.md`](./arrange-implementation-plan.md) | **How / phasing** for the `arrange` engine (derived) | Implements §7 |

When this spec and the research doc disagree, **this spec wins** (the research doc is a snapshot of exploration; decisions made since supersede it). Implementation plans derive from this spec, never the reverse.

### Change discipline

1. A change to a **LOCKED** contract or acceptance criterion requires editing this doc *first*, in its own commit, with the rationale.
2. New scope (a new verb, flag, feature, or output key) MUST appear here before it is implemented. "We can just add a flag" is the exact failure mode this doc exists to prevent.
3. Promoting a **DEFERRED** component to **LOCKED** requires a recorded decision pass resolving every open decision in §10 for that component.
4. Removing scope is also a change: move it to §3 (Non-goals) with a one-line reason rather than deleting silently.

---

## 1. Vision & scope

crosswordsmith is a **free, cross-platform, scriptable, open-format, CLI-first crossword layout-and-fill engine** that emits deterministic, diffable output. It feeds clue-writing tools; it is not one. (Research doc, Executive Summary §8; Design principle #1.)

It is delivered as **one CLI with two product surfaces** ("flavours"), sharing a common substrate but **not** a common placement engine:

- **Flavour A — `arrange`.** "Arrange *these specific* words into a nice crossword-shaped layout." Closed word set; aesthetic interlock; does **not** aspire to authentic cryptic legality (no symmetry guarantee, no ≥50%-checking guarantee). This is the program's genuine niche — no Exet/Crossword-Compiler equivalent exists.
- **Flavour B — cryptic setting workflow tools.** Validation (`lint`), standard-format interchange (`export`), stock-grid libraries/profiles, a grid generator (`grids`), and — the one heavy piece — a grid-first, open-dictionary auto-`fill` engine. Flavour B is *grid-first* (legality is designed into the black-square pattern up front), the opposite inversion from Flavour A's closed set.

**Why two engines and not one with flags:** the legality cores are structurally incompatible. Flavour A is closed-set-emergent (the grid emerges from how the supplied words interlock); Flavour B `fill` is grid-first-open-dictionary (a pre-validated grid, words drawn from a ~270k lexicon). Forcing one engine to serve both is the trap. (See research doc, "The closed-set vs. authentic-layout tension".) **Share the substrate, not the solver.**

---

## 2. Build sequence & status at a glance

Sequence: **A → B-`lint`/`export` (cheap shared wins) → B-`fill` (blocked) → B-`fill` (barred, furthest out, may never ship).** This table is a reading aid; the per-component tags in §§5–8 are authoritative.

| Component | Section | Tag | State |
|---|---|---|---|
| CLI contract | §5 | LOCKED | spec'd; built at the Phase-7 cutover |
| Shared substrate | §6 | LOCKED | mostly exists in `crossword.pl` |
| `arrange` (Flavour A) | §7 | LOCKED | + build plan ([`arrange-implementation-plan.md`](./arrange-implementation-plan.md)) |
| `lint` | §8.1 | LOCKED | toc/blocked-uk/american + barred-ximenean (OD-7 resolved: Ximenean band) |
| `export` (ipuz/Exolve) | §8.2 | LOCKED | transformations of canonical JSON |
| Stock-grid library / profiles | §8.3 | LOCKED | mask schema (OD-5) + grid set (OD-6) resolved; ships 3 lint-validated grids |
| `grids` (grid generator) | §8.3a | LOCKED | DP-12; scored by a user-supplied rubric |
| `fill` (Flavour B engine) | §8.4 | LOCKED | OD-1…4 resolved (DP-1/DP-2); blocked-only, in-memory index, stock-grid profiles |
| Backlog features | §8.5 | unspec'd | each needs its own decision pass |

---

## 3. Non-goals / out of scope

These are **deliberately excluded**. Adding any of them requires a §10 decision pass and a scope change here, not a quiet PR.

| Excluded | Reason |
|---|---|
| **Auto clue-writing / surface-reading judgement** | Even Exet and Wordplay Wizard stop at presenting candidates. Be an assistant, not a generator. (Principle #3.) |
| **Hand-rolled binary `.puz` writer** (CRC-16 in Prolog) | Brittle, and `.puz` cannot represent bars. Reach `.puz`/`.jpz`/PDF via `kotwords` from the native `.ipuz` emitter. |
| **Solver-facing consumption** — HTML5 applet, hosting, embedding, solve analytics/heatmaps, blogs | All require a hosted backend; orthogonal to a CLI. |
| **Bundling paywalled dictionaries** (Chambers/Collins/Oxford) | License. Ship only freely-redistributable data — MIT/CC0/CC-BY word lists, or UKACD18 (J Ross Beresford's *redistributable freeware* lexicon; **not** BSD-3 — if bundled, ship its copyright notice + license text verbatim). (Principle #9.) |
| **Rectangular / non-square grids** (8×10 New Yorker, etc.) | Cut from the engine; square-only `--size N`. Revisit only if a Flavour-B engine ever needs it. |
| **`free`/auto-size mode** for `arrange` | Replaced by `--max-size N` (ceiling + crop). No size-search outer loop. |
| **Priority / per-word importance scores** in `arrange` | De-scoped; anchoring is handled by the fragment grid instead. |
| **Barred-grid *generation*** | Different cell/edge model entirely — a separate engine, deferred indefinitely. The barred checking-math *lint* is a cheap exception (§8.3). |
| **Real-time co-editing / community voting platform** | Large product surfaces orthogonal to a CLI. Git-diffable source is the collaboration story instead. |
| **Selection-from-an-open-pool in `arrange`** | Flavour A is closed-set by definition; open-dictionary fill is exclusively Flavour B `fill`. |

---

## 4. Architecture — shared substrate vs. divergent tops

The discipline: **one substrate, two solver tops.**

| Layer | Shared | Flavour A (`arrange`) | Flavour B |
|---|---|---|---|
| Input parsing / `meta` passthrough | ✅ | | |
| Blocked-grid cell/coordinate model | ✅ | | |
| Clue numbering + enumeration | ✅ | | |
| Metric predicates (`word_meets_half/2`, `max_unch_run`, `checked_cells`, connectivity) | ✅ | used as **optimizer signals** | used as **validators** |
| Emit layer (JSON canonical; later ipuz/Exolve) | ✅ | | |
| Fragment-grid seeding primitive | ✅ (one primitive) | anchors | ninas / seed-then-fill |
| **Placement engine** | ✗ | unified B&B optimizer (new) | grid-first + dictionary fill (new, separate) |
| Legality core (`adj_is_free`, `no_word_merge`, `check_prev/next_cell`) | ✗ | free-canvas (blocked) | template-slot / barred |

**Module layout (target):** an SWI-Prolog library layout under `prolog/crosswordsmith/`, one module per file (flat-namespace module names prefixed `crosswordsmith_*`), with explicit export lists. Migration is staged in [`source-structure-migration-plan.md`](source-structure-migration-plan.md).

- `prolog/crosswordsmith/core.pl` (`crosswordsmith_core`) — shared substrate: input, grid model, legality core for the free-canvas case, clue numbering, emit.
- `prolog/crosswordsmith/{layout_improve,layout_proof,layout_search}.pl` — the three parts of the strict engine that `arrange.pl` drives (§7.3): improve a layout, decide whether there is one, and the search from a first word.
- `prolog/crosswordsmith/metrics.pl` (`crosswordsmith_metrics`) — the shared metric predicates (`crossing_count`/`placed_bbox`/`word_meets_half`, checked-cell/unch-run helpers); today's `quality.pl` renamed, minus the greedy constructor. Metrics remain a **separate module** — they are *not* lifted into core (supersedes earlier language here): `lint` depends only on the JSON contract plus metrics, never on the solver substrate, and that boundary is deliberate and preserved.
- `prolog/crosswordsmith/arrange.pl` (`crosswordsmith_arrange`) — Flavour-A engine, **including the greedy constructor** (moved from `quality.pl`): its only consumer is arrange, and its project dependencies are core's search primitives, not the metrics.
- Flavour-B modules — `prolog/crosswordsmith/{lint,export,stockgrid,fill}.pl` (`crosswordsmith_lint`/`_export`/`_stockgrid`/`_fill`), plus `gridgen.pl` (`crosswordsmith_gridgen`) for the §8.3a generator.
- Root `load.pl` — search-path alias + single owner of load order; the CLI driver, tests, and benchmarks load the project through it.
- `quality.pl` — retired by the rename to `metrics.pl` (the stale `--quality`-era name goes away; the metric layer itself stays).

**Cross-cutting invariants (apply to all components):**
- **INV-1 — Metadata-agnostic engine.** Clue text, annotations, cluing scores, review flags ride in an opaque `meta` object joined to the answer at emit time. They MUST NOT be threaded through placement or clue-numbering. The JSON contract changes only by *additive* keys. (Principle #2.)
- **INV-2 — Deterministic by default, diffable output.** Output is stable sorted-key JSON; under the default flags, identical input ⇒ byte-identical output. The *only* source of randomization is the opt-in `--seed N` / `--shuffle` perturbation of the strict `arrange` search (§7.6): it never touches the default flow, and a fixed `--seed N` is itself reproducible (identical input + `--seed N` ⇒ byte-identical). `--shuffle` deliberately draws a fresh seed each run and reports it under `--verbose` so a liked layout can be reproduced with `--seed`. (Principle #8.)
- **INV-3 — Report, never silently degrade.** Dropped words, layout compromises, lint failures, and infeasible seeds are always reported, never swallowed. (Principle #5.) Reporting channel: per-layout quality caveats ride the emitted payload's `diagnostics` property (json-output-spec §6.4); failures and request-level shortfalls report on stderr (§5.1).
- **INV-4 — License-clean by default.** Only permissively-licensed bundled data. (Principle #9.)

---

## 5. CLI contract — explicit verbs, no catch-all default  **[LOCKED]**

Every capability is a **verb**. A bare invocation prints usage and exits non-zero — it never performs an action.

```
crosswordsmith arrange [--strict | --best-effort] [--size N | --max-size N]
                       [--fragment grid.json] [--candidates N] [--enumerate]
                       [--check-target N] [--seed N | --shuffle]
                       [--verbose] --input words.json [--out file.json]
crosswordsmith lint    --profile <name> [--allow-asymmetry] layout.json     # Flavour B
crosswordsmith export  --to ipuz|exolve  layout.json [--out file]           # Flavour B / shared
crosswordsmith grids   --rubric rubric.json [--count K] [--pool M]          # Flavour B
                       [--budget N] [--seed N | --shuffle]       # §8.3a (DP-12)
                       [--verbose] [--out file.json]
crosswordsmith fill    --grid template.json [--seeds seeds.json]            # Flavour B
                       [--dict words | --index idx | --save-index idx]
                       [--min-score N] [--report-json file]      # §8.4a
                       [--budget N] [--seed N | --shuffle]       # §8.4b (DP-6)
                       [--verbose] [--out file.json]
crosswordsmith                                                              # → usage, exit ≠ 0
```

### 5.1 Conventions
- `--input <file>` is the word/clue source (JSON or `.pl` fixture), required by `arrange`.
- `--out <file>` writes to a file instead of stdout; composes with any verb. Absent ⇒ stdout.
- `--flag=value` and `--flag value` are both accepted.
- Unknown flags/verbs are an error with a usage hint, not silently ignored.
- **Quiet on clean success; `--verbose` opts into summaries.** A successful run
  writes nothing to stderr by default; `--verbose` (on `arrange`/`fill`) turns
  on the routine success summary (grid, placed, reward / filled slots) so the
  engine composes silently in pipes. **Quality caveats ride the payload, not
  stderr**: arrange output is best-effort by nature (most real clue sets fall
  short of perfect health), so per-layout compromises — dropped words
  (AC-ARR-2), cap-inert degeneration (§7.2) — are reported in the emitted
  payload's `diagnostics` property ([`json-output-spec.md`](./json-output-spec.md) §6.4) where consumers
  can act on them, satisfying INV-3 without polluting the terminal (`--verbose`
  echoes them on stderr for interactive runs). Request-level shortfalls with no
  payload home (fewer-than-K candidates, AC-ARR-7) and every failure report
  remain **unconditional** on stderr per INV-3. Stdout data is identical either
  way.

### 5.2 Exit codes (LOCKED)
| Code | Meaning |
|---|---|
| `0` | Success: a layout/report was produced (for `lint`, PASS or WARN only), or an explicit `--help`/`-h`/`help` request (usage to stdout — GNU/POSIX convention). |
| non-zero | Failure: unplaceable input under `--strict`, unsatisfiable fragment, lint FAIL, malformed input, or a bare/unknown-verb invocation (usage to stderr). |

A non-zero exit with `--out` MUST NOT write a partial output file.

### 5.3 Migration from the pre-subcommand CLI (LOCKED, one deliberate pass)
The old interface — `./crossword.pl --input F [--strategy S] [--shuffle] [--all] [--quality ...] [--out O] <grid_length> [<start_loc>]` — was replaced by subcommands. This was a **breaking change**, done as one pass:
- old `solve` (fixed-grid, place-all) ≡ `arrange --strict --size N` (exact N×N is the default framing)
- old `--quality` (engine-size, drop) ≡ `arrange --best-effort --max-size N`
- old `--all` (enumerate) ≡ `arrange --enumerate`
- The required `GridLen` positional becomes `--size N` (resolving the current wart where `GridLen` is required but silently ignored under `--quality`).
- old `--shuffle` / `solve_shuffled` (a whole randomized *strategy*) is **removed**; a later, narrower `--seed N` / `--shuffle` opt-in perturbs only the strict search's branch order, leaving the deterministic default flow untouched (INV-2, §7.6).
- Old-style invocations are not specially handled: they fall through to the standard unknown-verb usage error (the dedicated "did you mean `arrange`?" migration hint has been retired now that there are no pre-migration consumers).
- README, `run_tests.sh`, and golden fixtures are updated in the same pass.

**AC-CLI-1** Bare `crosswordsmith` prints usage and exits non-zero.
**AC-CLI-2** Each documented verb/flag combination behaves as specified or errors with a usage hint; no undocumented flag exists.
**AC-CLI-3** No old-style invocation silently succeeds: a numeric-first or flags-first invocation errors with the standard usage hint and a non-zero exit; no silent behavioural change. (The §5.3 table documents the one-time mapping to `arrange` equivalents.)

---

## 6. Shared substrate  **[LOCKED]**

### 6.1 Input & metadata passthrough
- Accepts a word/clue set as JSON or `.pl` fixture; each entry is `{answer, meta?}` where `meta` is opaque (clue text, url, scores, flags).
- Answers MUST be unique within a set, comparing only what goes in the grid: spaces, hyphens and apostrophes are ignored, so `RE-COVER` and `RECOVER` are duplicates (`check_unique_answers/1`). Duplicates are an error.
- `meta` is joined to the answer **at emit time only**; it never influences placement (INV-1).

**AC-IN-1** A set with duplicate answers, including two spellings with the same letters, is rejected with an error naming them. The same holds for `fill --seeds`.
**AC-IN-2** Arbitrary `meta` keys round-trip from input to emitted output unchanged.

### 6.2 Grid model
- Square N×N canvas; assoc `cell(1..N²) → empty | Letter`; row-major numbering; geometry via `cell_coord/3`, `next_cell`/`prev_cell`/`calc_num`/`calc_start`/`fits_on_grid`/`is_start_cell`/`is_end_cell`.
- No `(W,H)` plumbing (square-only, §3).

### 6.3 Clue numbering & enumeration
- Standard crossword numbering via `assign_clue_numbers/2`.
- **Enumeration** (e.g. `(4,3)`, `(4-2)`) is derived from preserved spaces/hyphens in the answer and carried on the emitted word. Required by every clue-bearing export format.

**AC-NUM-1** Numbering matches conventional crossword rules for any legal layout.
**AC-ENUM-1** A multi-word/hyphenated answer emits the correct enumeration string.

### 6.4 Metric predicates (measurement, shared)
`crossing_count/6`, `placed_bbox/4`, `word_meets_half/2` (`checked ≥ ceil(L/2)`), `checked_cells`, `max_unch_run`, connectivity. Flavour A consumes these as **optimizer signals**; Flavour B `lint` consumes them as **validators**. They are pure measurement — no side effects, no placement.

### 6.5 Emit / output contract (canonical JSON)
- Canonical output is the existing stable sorted-key JSON: `{gridLength, grid: rows, words: [{number, direction, answer, cells, meta}...]}` (the authoritative per-key contract is [`json-output-spec.md`](./json-output-spec.md) §6.2; `dir`/`num`/`len`/`start` are *internal* placed-word fields and are not emitted).
- Output is deterministic (INV-2) and the **canonical fragment schema** (§6.6) — i.e. emit is round-trippable back in as input.
- Export formats (ipuz/Exolve) are *transformations of* this canonical form (§8.2), not separate emitters.

**AC-EMIT-1** Identical input + flags ⇒ byte-identical JSON across runs and machines.
**AC-EMIT-2** Emitted JSON re-ingested as a `--fragment` reproduces the identical layout (round-trip).

### 6.6 Fragment-grid primitive
A **fragment grid** is a partial layout the engine solves *from*. It is the single mechanism behind three features: **anchors** (Flavour A — pre-placed words), **ninas** (Flavour B — fixed letters along a path), and **interactive iteration** (place some, let the engine finish).

- **Schema = the emit format made partial**, with the convention **presence = fixed**: any word/cell present is pinned; everything absent is the engine's to place. There is no separate "anchor" field — *being in the fragment is the anchor*.
- An optional **thin, hand-authorable convenience form** (e.g. `{answer, row, col, dir}` tuples + optional fixed cells) **desugars into** the canonical form. *(Implemented for `arrange --fragment` and `fill --seeds`, words-only: a top-level JSON list of `{answer, row, col, dir}` entries, 0-based start cell. It carries no `gridLength`; the consumer frames the desugar — arrange by `--size`/`--max-size` (default 15), fill by its own grid's side, so thin seeds land on exactly the grid they pin.)*
- **Words and letters both supported.** A placed word = a run of fixed cells of known identity; a lone fixed cell = a nina constraint. Words-only is a valid v1; the schema *permits* letter-level so Flavour-B ninas drop in later. Fixed letters not belonging to a list word are **free nina constraints, not entries** — they do not count toward `--strict`'s "place all words".
- **Reconciliation by answer string** against `--input`; the engine places the unmatched remainder. A fragment word absent from `--input` is an error.
- **Validate up front** against the legality core (overlaps, adjacency/merge, unsatisfiable fixed letters) and report conflicts *before* searching.
- **Size frame:** the fragment carries grid dimensions, which set `N`; `--size`/`--max-size` are then redundant (if given and they disagree with the fragment, error). Which flag is used still frames the result — `--size` exact, `--max-size` cropped.

**AC-FRAG-1** A fragment word not present in `--input` is rejected with a clear error.
**AC-FRAG-2** A self-conflicting fragment (overlap/merge/unsatisfiable letter) is reported before any search runs.
**AC-FRAG-3** Pinned words/cells appear at exactly their fragment positions in every produced layout.
**AC-FRAG-4** Thin convenience form and canonical form for the same fragment produce identical results.

*(Resolved by DP-1 (§10): the thin convenience form was **deferred** — v1 shipped canonical-only (the emit format made partial). The deferral has since been lifted in two steps: first for `arrange --fragment` (satisfying AC-FRAG-4: plunit + a golden check that byte-compares the two forms against the same golden), then extended to `fill --seeds` (same byte-identity shape, desugared on the fill grid's own side). Duplicate `--input` answers are **rejected** (answers are unique, `check_unique_answers/1`), so no fragment duplicate-answer disambiguation is needed.)*

---

## 7. Flavour A — `arrange`  **[LOCKED]**

A single verb that unifies the old `pack`/`solve` engines into one **deterministic MRV-first layout engine** that maximizes a capped interlock objective over an N×N grid (with admissible-bound pruning + within-budget improvement where it pays). Rationale: research doc "Two flavours, one CLI"; build plan + the empirical design-exploration reframe: [`arrange-implementation-plan.md`](./arrange-implementation-plan.md). *(Earlier called a "branch-and-bound optimizer"; probes showed the bound prunes little and the cap is often inert at our densities, so that label oversold the search — see §7.3 and the plan's "Empirical reframe.")*

### 7.1 Contract
| Dimension | Decision |
|---|---|
| **Scenario** | General-purpose (any word list; website-TOC is one consumer). |
| **Drop contract** | Configurable, **default `--strict`**. Strict fails only on a *genuinely unplaceable* word (no legal intersection anywhere). `--best-effort` drops unplaceable words and reports them. |
| **Sizing** | Two mutually-exclusive square framings: `--size N` = an exact N×N grid (**default**, N=**15**, the dominant blocked-cryptic size); `--max-size N` = build up to N×N, then crop to the tight enclosing square (≤ N). |
| **Aesthetic goal** | High interlock + even/balanced. Explicitly *not* raw density (old `quality.pl`) and *not* target-shape. |
| **Weak slots** | Soft-penalty only: always place any legally-placeable word; stubs are penalised, never refused. No per-word hard floor. |
| **Objective** | Capped per-word reward + small interlock tail (§7.2). |
| **Outputs** | Stable single best by default; opt-in `--candidates N` returns *meaningfully distinct* layouts (§7.4). |
| **Word distinction** | Anchors via the fragment grid (§6.6); **priority scores de-scoped** (§3). |
| **Enumerate** | `--enumerate` retained — exhaustive count of *all* different feasible full placements. |

### 7.2 Objective (LOCKED form; constants empirically calibrated)
`maximize  Σ_w [ WCap · min(checked(w), target(w)) + WTail · checked(w) ]`
- `target(w) = ceil(L/2)` by default (reuses `word_meets_half/2`).
- Default integer weights `WCap:WTail = 5:1` ⇒ `ε = 0.2`. The **cap creates balance** (stops rewarding already-checked words, redirecting effort to laggards, anti-stub in a length-aware way); the **tail keeps an interlock gradient above the cap** and breaks ties toward crossier layouts.
- Integer arithmetic for deterministic tiebreaks (mirrors `placement_key`'s idiom).
- **Reachability caveat (load-bearing — empirically confirmed).** The cap only balances when `target` is attainable at the densities Flavour A actually produces. Probes confirm this bites on realistic inputs: toc_demo reaches `ceil(L/2)` on only **1/16** words (and `--min-half` makes it infeasible outright), while the dense quality_22 mesh reaches it on **19/22** — so the cap is *inert on sparse link-sets, active on dense meshes*. Where it is inert, the objective **silently degenerates to plain total-crossings**. ⇒ `--check-target` MUST be a **real tunable**, and `target` and `ε` MUST be **calibrated against the fixtures *before weights are locked*** (calibration fixtures: toc_demo = sparse/inert, quality_22 = dense/active), lowering `target` below `ceil(L/2)` where half is unreachable, and **reporting when the objective has degenerated**. This is a calibration/tunability obligation, not a change to the objective *form*. *(Implemented as `--check-target N` (§5): it lowers the per-word target to `min(ceil(L/2), N)` — N only ever lowers, never raises — and every arrange payload reports `capInert: true` in its `diagnostics` property (json-output-spec §6.4) when no placed word reaches its target, i.e. the objective has degenerated to total-crossings; the `--verbose` summary echoes the caveat on stderr per §5.1.)*
- **`maximin`/leximin are NOT the search driver** (non-decomposable, useless early bound, defeats pruning). Reserve them only as a tiebreak among final top candidates, or as an optional hard per-word floor (a cheap forward-checkable *constraint*, not the objective).

### 7.3 Engine properties
- **Strict default (current, 2026-12-28; A-F4 in `docs/experiments.md`).** Four steps under one inference budget. (1) Build a greedy layout around the longest word. (2) If it lacks words, run `layout_proof.pl` for at most 2,000 nodes on lists of up to 15 words; for longer lists only test that the words share enough letters to be connected. "No layout" is reported at once. (3) `layout_improve.pl` improves the layout from step 2 if there is one, then the greedy layouts, the longest word's first: a step re-places one or two words and those they hold in place, and accepts a better layout or an equally good new one. There are at most 100 steps, fewer for short lists, and 900 more while words are missing. (4) If words are still missing, run `layout_proof.pl` without a node limit. When that search ends without a layout, the list is `infeasible`; when the budget ends first, `not_proven`. Steps and nodes are counted, not inferences, because native and WASM inference counts differ slightly.
- **The proof search (`layout_proof.pl`).** Every possible position of a word is one bit of a large integer. A *need* is a set of positions of which a layout must use at least one: each word goes somewhere, each group of connected words is crossed by another, something touches the top row and the left column, and two parallel words that touch at one cell have a word through both. The search branches on the need with the fewest open positions. Its tables are limited to 32 MB, and it gives up on lists with more than 20,000 positions.
- **Best-effort's strict attempt, `--enumerate`, and the start of seeded requests (§7.6) (`layout_search.pl`, 2026-12-25; the default until 2026-12-28).** The search works on relative positions: the first word is placed across on a canvas of side 2N+1, and a window keeps the bounding box within N×N. No start cell is ever chosen, so a completed search is a proof, whatever the first word. Explored placements are banned in later branches, so each layout is visited once. The driver restarts from different first words with growing **node** limits, ending with one unlimited search, under one inference budget, and emits the best-scoring of up to four layouts. A seeded request runs only the first round, stops at the first layout, and improves it. The bullets below describe the original design.
- MRV-first DFS over `crossword.pl`'s skeleton with incumbent tracking + admissible-bound pruning; branch step reuses `select_inc`/`find_intersecting_word`/`assign_word` unchanged. Whether the search layer *beyond the first incumbent* earns its keep is gated by a measurement (plan Phase 1.5) — probes suggest the bound prunes little at our sizes.
- The objective is **additively decomposable** ⇒ incremental per-placement update + cheap admissible bound for pruning.
- **Anytime with a node/inference-count budget (not wall-clock):** optimization is strictly harder than first-solution search, so the contract is **"best found within the limits,"** not "proven optimum." MRV-first finds a strong incumbent early; budget exhaustion returns best-so-far. The budget MUST be a node/inference count for determinism (INV-2); a wall-clock cap may exist only as a safety valve that marks output `truncated`. **Budget-exhausted ≠ unplaceable** (see AC-ARR-1).

### 7.4 Sizing & candidates
- **`--size N`** (default framing; bare `arrange` ⇒ `--size 15`): `N` is the *canvas*; emit a full N×N grid, uncovered cells as blocks.
- **`--max-size N`**: `N` is a *ceiling*; emit the tight crop ≤ N×N (auto-shrinks for small inputs). Implemented as the tight enclosing **square**, side `max(H,W)`, anchored at the content's top-left — the output schema is single-`gridLength` square (§6.5), so the crop is squared rather than rectangular.
- The two are **mutually exclusive** — one selects exact framing, the other cropped — and both are orthogonal to `--strict`/`--best-effort` (either can fail-strict or drop-best-effort when words don't fit N×N).
- **`--candidates N`**: default is a single deterministic best. `N` opts into alternatives selected for **diversity**. Distinctness is sourced from **constructor breadth (multiple deterministic seeds) + greedy diversity**, *not* from a single deterministic B&B's leaves (which are near-duplicates — the global optimum ± one nudged word). Then greedily pick the best, then each next-best whose **placement-distance ≥ τ** from all already-picked (distance = fraction of words placed at a different cell/orientation; τ default ~0.3, tunable/calibrated). This is why candidates ride the greedy path (plan Phase 6).

### 7.5 Acceptance criteria
**AC-ARR-1** `arrange --strict` resolves to exactly one of three outcomes and never drops silently: **(a)** all words placed in a legal layout; **(b)** search *completed* without finding a layout ⇒ exit non-zero, **naming any word that cannot cross another**; this outcome is only reported when no legal layout exists anywhere on the N×N grid; **(c)** budget exhausted before a complete placement ⇒ exit non-zero reporting **"not proven within budget"** (NOT "unplaceable").
**AC-ARR-2** `arrange --best-effort` places as many words as its greedy constructor can and, if that drops any, tries a short strict search (5M inferences) for a layout of all of them; it emits the layout, and reports the dropped set in the payload's `diagnostics.arrange.dropped` (json-output-spec §6.4; echoed on stderr under `--verbose`); never fails when ≥1 word is placeable.
**AC-ARR-3** Every emitted layout re-validates as legal against the shared legality core (free property test).
**AC-ARR-4** For the benchmark fixtures, the optimizer's reward ≥ the old `solve`'s arbitrary-fill reward (no regression in interlock quality).
**AC-ARR-5** `--max-size N` output is the tight enclosing square (side `max(H,W)` ≤ N), anchored at the content's top-left; `--size N` output is exactly N×N with blocks for empty cells. The two flags are mutually exclusive; a bare `arrange` defaults to `--size 15`.
**AC-ARR-6** Output is deterministic by default (INV-2): with no `--seed`/`--shuffle`, repeated runs are byte-identical. The opt-in perturbation (§7.6) is the sole randomization: `--seed N` is reproducible; `--shuffle` varies per run and prints its seed under `--verbose`.
**AC-ARR-7** `--candidates K` returns up to K layouts, each pairwise ≥ τ apart; fewer than K only if fewer ≥τ-distinct layouts exist (and that is reported).
**AC-ARR-8** `--enumerate` counts every different feasible full placement on the N×N grid exactly once, whatever order the words are placed in. Translations and transposes count separately.
**AC-ARR-9** The carried incremental reward equals a from-scratch `layout_reward` recompute on the final placement (delta correctness).
**AC-ARR-10** A run that hits the node/inference budget returns the best layout found so far and **flags** that the optimum was not proven.

*(Calibration **locked by DP-1 (§10)** at the v1 defaults: `WCap:WTail = 5:1` (ε = 0.2), `target = ceil(L/2)`, `τ = 0.30`. The Phase-1.5 gate showed the cap is largely inert on realistic inputs (objective ≈ total-crossings), so fine-tuning has low leverage; `--check-target` remains the tunable escape hatch where `ceil(L/2)` is unreachable.)*

### 7.6 Search perturbation — `--seed` / `--shuffle` (opt-in, off the deterministic path)

The default `arrange` search is fully deterministic (INV-2, AC-ARR-6). Two opt-in flags make the strict single-layout request start from a searched layout (`layout_search.pl`, §7.3) instead of a greedy one and perturb both the search and the improvement, for pseudo-random variety without abandoning reproducibility:

- **`--seed N`** (N ≥ 0) seeds the RNG to `N` and shuffles three orders — that in which first words are tried, that of words with equal MRV counts, and that of the improvement steps. Same input + same `N` ⇒ byte-identical output. Seeds give varied layouts, all still placing every word. Lists of fewer than ten words get half as many improvement steps, as most seeds would otherwise end at the same few layouts (`docs/experiments.md`, A-F5). If the short searches find nothing, the request goes on as the default does, from the greedy layouts of random first words.
- **`--shuffle`** draws a fresh seed each run (a different layout every time) and, under `--verbose`, prints it so a liked layout reproduces with `--seed N`. Mutually exclusive with `--seed`.

The seed never touches the deterministic flow: with neither flag, no RNG is seeded or consulted (INV-2 holds by construction). The perturbation rides the strict path only — it is rejected in combination with `--best-effort`, `--candidates`, and `--enumerate` (none reach the seam, so silently doing nothing would mislead). When set, the seed is recorded at `diagnostics.arrange.seed` (json-output-spec §6.4).

---

## 8. Flavour B — cryptic setting tools

### 8.1 `lint` — grid validator / profiles  **[LOCKED]**
Consumes a canonical layout (what `arrange` emits) and reports **PASS / WARN / FAIL per rule, per word**, plus a summary verdict. Reuses the shared metric predicates; needs no engine change.

Rules (per the research doc + symmetry/size addenda):
| Rule | Default severity | Notes |
|---|---|---|
| Min length ≥ 3 | profile-dependent | FAIL for cryptic profiles; WARN for the TOC default. Always *reported*. |
| Checked fraction ≥ `ceil(L/2)` per word | FAIL (cryptic) | Reuses `word_meets_half/2`. |
| Longest unchecked run | FAIL if ≥ 3 (triple-unch ban) | `max_unch_run`. |
| Times positional double-unch (no double-unch at word ends) | WARN/FAIL by profile | Optional floor predicate. |
| Odd-vs-even checking | WARN | Advisory. |
| Connectivity | PASS by construction | Already enforced. |
| **Symmetry deficit** | **profile-set, never unconditional FAIL** | 180° rotational symmetry is a **strong default with theme-gated exceptions**, NOT a universal rule. Report a deficit; severity by profile; honour a per-puzzle `--allow-asymmetry` override (mirrors Exet's toggle). |

Profiles (`--profile`): `blocked-uk` (enforce symmetry, ≥half checking, triple-unch ban), `barred-ximenean` (per-length unch band; relaxed symmetry), `american` (every cell checked), `toc` (advisory-only — the relaxed Flavour-A default). Inherently-judgemental checks (surface, loose synonyms) are **advisory**, never hard FAIL (Principle #7: Ximenean-configurable, never Ximenean-only).

**AC-LINT-1** Given a layout + profile, `lint` emits a per-rule per-word PASS/WARN/FAIL report and a summary verdict.
**AC-LINT-2** Exit code is 0 for PASS/WARN, non-zero only when a FAIL-severity rule trips under the chosen profile.
**AC-LINT-3** Symmetry never hard-FAILs under `--allow-asymmetry`, and never FAILs at all under a profile that doesn't enforce it.
**AC-LINT-4** Each profile applies exactly its documented rule/severity set; advisory checks never escalate to FAIL.

*(OD-7 resolved (DP-3): the barred-ximenean profile ships the **primary-sourced** Ximenean per-length unchecked-letter band — none in a 3, one in 4–5, two in 6–7, three in 8 (Azed self-limits to 2), ⌊L/3⌋ in 9+ — from Ximenes' 1966 *Ximenes on the Art of the Crossword* + the Azed slip conventions (`lint.pl` `barred_max_unch/2`). Symmetry is **relaxed to advisory** (WARN); exact per-publication barred symmetry codes are not modelled — a documented v1 simplification, not a barred-grid bar/edge model (§3).)*

### 8.2 `export` — standard-format interchange  **[LOCKED]**
Transformations of the canonical JSON (§6.5), not new emitters.
- **ipuz** (`--to ipuz`): invert `null`→`#`, split the merged cell object into parallel `puzzle`/`solution` arrays, group words by direction into a `clues` dict, add `version`/`kind`/`dimensions`. Emit **ipuz v2** (`"version":"http://ipuz.org/v2"`, `"kind":["http://ipuz.org/crossword#1"]`) plus a default `title` (optional in ipuz, so kotwords is unaffected; but Exet imports ipuz→Exolve and crashes Save on a null title, so a non-null one keeps it Exet-round-trippable — mirrors the Exolve fix, V1). ipuz carries no symmetry field — symmetry stays a crosswordsmith-side lint concept.
- **Exolve** (`--to exolve`): plain-text, git-diffable; the only common format carrying bars, ninas, definition-span marking, annotations. Line-per-element granularity (round-trips to Exet). Emits a default `exolve-title` — Exet's Save path does `title.replace(...)` and crashes on a null/absent title, so a non-null one is required to round-trip (found + fixed during the 2026-07-01 AC-EXP-2 verification; see [`exet-verification.md`](./exet-verification.md)).
- **`.puz`/`.jpz`/PDF**: reached via off-the-shelf `kotwords` from the ipuz output — **not** emitted natively (§3).

**AC-EXP-1** `export --to ipuz` produces spec-valid ipuz v2 that a third-party consumer (e.g. via kotwords) ingests without error.
**AC-EXP-2** `export --to exolve` produces text that round-trips through Exet (load → save → equivalent grid+entries). *(Verification: a byte-exact golden (`tests/golden/export_bundled_17.exolve`) pins the emitter, and Exet ingestion is a manual check — there is no in-repo Exolve parser, so third-party round-trip cannot be automated in plunit. Run the step-by-step round-trip via [`exet-verification.md`](./exet-verification.md); see revamp-audit R13.)*
**AC-EXP-3** Export preserves enumerations and `meta`-borne clue text where the target format has a field for them; no data invented.

### 8.3 Stock-grid library + house-style profiles  **[LOCKED]**
A **bundled, curated** set of pre-validated legal grid templates (black-square patterns / slot lists). Real publications curate only dozens (Times 64, Guardian ~72), so this is a small static asset. Making new grids is the job of the `grids` verb (§8.3a), which DP-12 added; this section covers only the bundled files and their format. Realistic presets for the *current block-only* world: **15×15** (primary), **13×13** (quick), **23×23** (jumbo) — all blocked, all odd. The `~12×12 barred` cluster and rectangular/thematic shapes are out of scope (need the barred engine / are different products).
- Templates double as `lint` profile inputs and (later) `fill` inputs.
- Validated once at design time with the shared metric predicates repurposed as **template validators**.

**Template schema (OD-5, resolved by DP-1): a black-square mask is the single source of truth** — required fields `{name, size, mask:["#.....", ...]}` (one string per row; `#` = block, any other char = light). An optional `symmetry` annotation MAY appear (the shipped grids carry `"rot180"`) but is **not** trusted or required — the validator re-derives symmetry from the mask, so a declared value is descriptive only (revamp-audit R10). Slots are *derived* on load by the existing run-scanning / clue-numbering, not stored — no redundant slot list. Each shipped grid is **validated at design time by `lint --profile blocked-uk`** (the metric predicates as template validators).

**OD-6 (resolved): the v1 library ships three original, `lint`-validated, license-clean grids** — `blocked_13a`, `blocked_13b` (13×13), `blocked_15a` (15×15), all 180°-rotational, all PASS under `lint --profile blocked-uk`. A small starter set, as intended (real publications curate only dozens); it grows by adding more validated masks under `grids/`. Loaded + validated by `stockgrid.pl` (the mask → lights derivation + the blocked-uk validator); the set's legality is a CI regression (`tests/stockgrid.plt`).

### 8.3a `grids` — scored grid generator  **[LOCKED — DP-12]**
Makes new legal blocked grids and returns the best-scoring ones, judged by a **rubric** the user supplies. It works only on the pattern of black and white squares: no words are involved, it reads no dictionary and tries no fill. A **slot** below is a run of white squares that will later hold one answer. Output grids use the §8.3 mask schema, so they go straight into `fill --grid`.

**Steps.** (1) Search for legal grids until the pool holds `M` distinct ones or the budget ends. (2) Score each. (3) Take the best `K`, skipping any too similar to one already taken.

**Rubric file.** One JSON object. This is the `cryptic-15` rubric:

```json
{
  "name": "cryptic-15",
  "size": 15,
  "rules": { "checking": "half", "minLength": 3, "minSlots": 26, "maxSlots": 34 },
  "score": [
    { "feature": "weakLinks",           "weight": -30 },
    { "feature": "slots",               "weight": -15, "minLength": 3, "maxLength": 3 },
    { "feature": "slots",               "weight": -10, "minLength": 13 },
    { "feature": "slots",               "weight": 5,   "minLength": 5, "maxLength": 10 },
    { "feature": "slots",               "weight": -10, "target": 30 },
    { "feature": "distinctLengths",     "weight": 20 },
    { "feature": "mostOfOneLength",     "weight": -5,  "above": 6 },
    { "feature": "blocks",              "weight": -2,  "above": 66 },
    { "feature": "largestBlockGroup",   "weight": -10, "above": 5 }
  ],
  "variety": { "minCellDifference": 12, "maxSameLengths": 1 }
}
```

- **`size`** — odd, 9 to 23. It lives in the rubric because good slot counts depend on it.
- **`rules`** — hard limits; a grid that breaks one is never scored.
  - `checking` (required): `full` (every cell crossed, American style), `half` (at least `ceil(L/2)`, the `blocked-uk` rule) or `half-rounded-down` (at least `floor(L/2)`).
  - `minLength` (default 3, never lower), and optional `minSlots`, `maxSlots`, `maxBlocks`.
  - Always on, with no key: 180° symmetry, one connected grid, no isolated cells, no run of 3 or more unchecked cells.
- **`score`** — a list of terms, summed; higher is better. A term adds `weight × value`; with `target: t` it adds `weight × |value − t|`; with `above: t`, `weight × max(0, value − t)`. `target` and `above` cannot be combined. All numbers are integers, so a score is the same on every platform.

| Feature | Value |
|---|---|
| `slots` | Number of slots; optional `minLength` / `maxLength` count only slots in that range |
| `blocks` | Number of black squares |
| `largestBlockGroup` | Size of the largest group of black squares joined edge to edge |
| `distinctLengths` | Number of different slot lengths |
| `mostOfOneLength` | Number of slots of the commonest length |
| `weakLinks` | Number of slots whose removal would split the remaining slots into groups that do not cross |

- **`variety`** — optional. `minCellDifference`: chosen grids differ from each other, and from each other's transpose, in at least this many cells. `maxSameLengths`: at most this many chosen grids share the same list of slot lengths.

Unknown keys, features or values are errors naming the key, never ignored.

**Rubrics shipped** under `rubrics/`: `cryptic-15`, `cryptic-13`, `american-15`. They use the same format as a user's own and are meant to be copied and edited. No generated grids are bundled (DP-12).

**Search.** Row by row from the top to the middle row, with the lower half following by symmetry. A branch is dropped as soon as a slot closes at an illegal length or with too few crossings, or a limit is passed. Row patterns MUST be produced on demand, not listed in advance: the full list exhausts a 1 GB stack at 21×21 American. After each find the search restarts from a new random row, because neighbouring solutions are near-copies. The number of blocks in each row is drawn around an average that aims for the middle of the rubric's slot range; drawing it evenly wastes most attempts and leaves too many full-width slots.

For the two `half` settings the search covers grids built on an **alternating pattern**: every second cell of every second row is black. A grid and its transpose count as one, which leaves three starting patterns. The one whose edge rows and columns all hold slots gets four finds in six, because published grids favour it. This is deliberately not every legal British grid.

**Flags.** `--count` (default 10), `--pool` (default 1000), `--budget` (inferences, as in §8.4b; default 3,000,000,000, checked between attempts). Without `--seed` the seed is 1, so the default is deterministic (INV-2). `--shuffle` draws a fresh seed. The seed used is always in the output.

**Output.** `{ "rubric": <name>, "seed": N, "pool": <grids scored>, "grids": [...] }`, best first. Each grid has the §8.3 keys (`name`, `size`, `symmetry`, `mask`) plus `score` and `features`: the rubric's terms in order, each with its `value` and the `points` it gave, so a user can see why a grid ranked where it did. Names are `<rubric>-s<seed>-<rank>`, such as `cryptic-15-s1-001`. [`json-output-spec.md`](json-output-spec.md) §6.7 has the schema.

**Out of scope for v1:** barred grids (§3), other symmetries, even sizes, matching a user's words to grids, checking that a grid can be filled, and a browser/SDK operation. The engine entry point MUST still be file-free (rubric dict in, result dict out) so that a browser operation can be added without reworking it.

**AC-GRID-1** Every emitted grid obeys its rubric's `rules`, and has no FAIL under `lint`'s `american` profile (`full`) or `blocked-uk` profile (`half`). For `half-rounded-down` the only permitted FAIL is `checked_half`.
**AC-GRID-2** The same rubric, flags and seed give byte-identical output; omitting `--seed` is equally repeatable.
**AC-GRID-3** Each `score` equals the sum of the rubric's terms over the reported `features`, and `grids` is in descending score order with a fixed tiebreak.
**AC-GRID-4** No two emitted grids are identical or transposes of each other, and every pair satisfies `variety`.
**AC-GRID-5** Any `grids` entry saved unchanged to its own file is accepted by `fill --grid`.
**AC-GRID-6** If fewer than `K` grids are found, those found are emitted, the shortfall and its cause (budget, pool or variety) are reported on stderr, and the exit code is 0. If none is found, nothing is written to stdout and the exit code is non-zero.
**AC-GRID-7** A malformed rubric is rejected before any search, naming the offending key, with a non-zero exit.
**AC-GRID-8** Each shipped rubric yields its default 10 grids from the default pool within the default budget.

### 8.4 `fill` — grid-first, open-dictionary auto-fill  **[LOCKED]**
The path to *authentic* cryptic layout: take a pre-validated legal blocked grid (a §8.3 stock template or a user grid), fill its slots from an open dictionary subject to crossing constraints, with the user's words pinned as **seeds** (via the fragment primitive). It is a **separate engine** from `arrange` — it shares the substrate/metric/emit layers, not the legality core (black squares delimit runs explicitly).

**Architecture (decided — DP-1/DP-2 §10):**
1. Grid template = a §8.3 black-square mask; slots derived by run-scanning (reuses `stockgrid.pl`).
2. Dictionary = an **in-memory pattern index** (by length + a (length, position, letter) index), normalised to A–Z. Default lexicon **UKACD18** (redistributable freeware — J Ross Beresford; ship its copyright + license text verbatim when bundled; **not** BSD-3, contrary to earlier drafts — see the license-pass note in [`revamp-audit-findings.md`](./revamp-audit-findings.md)); `--dict FILE` overrides; a small fixture wordlist ships for tests until the full data is bundled.
3. Search: originally **MRV/backtracking** (DP-1/DP-2) — deterministic (dictionary order + lowest-start tiebreak; INV-2), bounded by a node/inference budget. **Revised by DP-8 (§10) into the §8.4c MAC + dom/wdeg search core** (same determinism and budget contract, different — measurably stronger — search tree).
4. **Seeds** are HARD PINS via the §6.6 fragment-grid primitive (OD-3): pin-and-fill-around.
5. **No-fill contract** (OD-4, INV-3): report the unfillable slot(s) and exit non-zero — `arrange` strict's outcomes (filled / infeasible-naming-slots / not-proven-within-budget).
6. Output is the canonical layout (so it composes with `lint`/`export`).

**Bifurcation:** `fill`-blocked is built; `fill`-barred (different cell/edge model) is out of scope (§3) and may never ship.

**AC-FILL-1** Given a grid whose every white cell belongs to a slot + a dictionary, `fill` either emits a canonical layout whose every slot is a dictionary word with consistent crossings, or exits non-zero naming the unfillable slot(s) / reporting "not proven within budget".
**AC-FILL-16** A grid with an isolated white cell (no white neighbour, so in no slot) is an input error naming the cells: no fill could give it a letter. Other departures from house style (symmetry, two-letter slots) are accepted.
**AC-FILL-2** Seed words pinned via `--seeds` appear at exactly their slots in any produced fill (reuses AC-FRAG-3).
**AC-FILL-3** Output is deterministic (INV-2): identical grid + dictionary + seeds ⇒ byte-identical layout.
**AC-FILL-4** A produced fill re-validates as a legal layout against the shared metric predicates (the grid's `lint` verdict is unchanged by the fill — letters do not affect structure).
**AC-FILL-15** *(DP-10)* Exceeding the engine's memory capacity (SWI `resource_error(stack)`) at dictionary load/index or during search is an **ordinary §5.1 failure**: one report line on stderr naming the phase, the configured stack limit, and the remedies (shrink the list / raise `--min-score`; or relaunch as `swipl --stack-limit=<size> ./crosswordsmith …`, which is verified to work) — never SWI's raw stack dump — with the usual non-zero exit and no partial `--out` file. The capacity *envelope* itself is documented, not promised away (the measured bounds live in [`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)).
**AC-FILL-17** *(DP-11)* A text-dictionary fill indexes only the words whose length matches a slot of its grid, pinned slots included. This changes memory and work, never the answer: the filled layout, quality report and stderr counts are those of the full list. The one visible effect is that a budget reaches further, because a smaller index costs less of it. Saved index artifacts keep every length.

### 8.4a `fill --min-score` — score-aware candidate selection  **[LOCKED — DP-4]**
Scored fill closes the #1 *measured* competitive gap (research §D): scoreless MRV places non-word junk (`AAAAA`/`AAAAQ`, [`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)), while every serious filler (Crossword Compiler / CrossFire / ingrid_core) drives search by per-word score. This is an **extension of §8.4, not a new engine** — the same MRV/backtracking substrate with one added candidate filter and one added sort key. It stays inside the identity: score is intrinsic to the *dictionary* (word→score), **never** clue metadata (INV-1 untouched — the solver reads no `meta`), and never appears in the output layout.

**Scored-dictionary format (DP-4, units refined by DP-5):** `fill` accepts a `word;score` list (one entry per line, `score` a non-negative integer in **the dictionary's own native units** — real scales are heterogeneous: STW/Broda 0–100, XWord Info 5–60, Crossword Compiler ≤50 — with no auto-normalisation and no `--score-scale` flag in v1). Plain wordlists (no `;score`) read as before and are treated as a **uniform score** (every word equal, pinned at **1** — "unrated" ≠ "blocklisted", so unscored words always survive the default prune; DP-5), so an unscored dict is exactly backward-compatible. Malformed lines are reported, not silently dropped (INV-3). **License (INV-4):** the bundled default stays UKACD18 (permissive freeware, unscored) — the core distribution ships **no** NC/SA data. Scored fill is opt-in via `--dict FILE`. *(Amended by DP-9, §10:)* the **Collaborative Word List** (MIT, re-verified at source) now ships as exactly the clearly-flagged **optional** asset this paragraph reserved — `dicts/cwl50.dict`, a digit-filtered `score ≥ 50` derivative of a pinned snapshot, its MIT license text verbatim alongside, **never the default** (`--dict`'s default is unchanged; no golden/identity/ratchet churn). Spread the Wordlist (CC BY-NC-SA 4.0) remains point-at-only: recommended as a user-supplied source, never bundled. A small **scored** fixture wordlist ships for tests.

**`--min-score N` (DP-4, default amended by DP-5):** a **hard candidate prune** — every candidate word scoring `< N` is removed from each slot's domain *before* search (identical to the benchmark's `score≥50`-dict column, which is the regression target). `N` is in **the dictionary's own native units** (documented, deterministic; DP-5). Default **`N = 1`**: the default prune excludes only the score-0 blocklist floor (STW reserves 0 for deliberately-excluded harmful/X-rated entries), so **the default never removes *usable* words** — unrated words carry the uniform score 1 and survive it by construction. Docs *recommend* `--min-score 50` as the practical clean floor on 0–100-scale lists (documented convention, distinct from the code default). A prune that empties a slot's domain is an ordinary no-fill outcome (AC-FILL-1: name the unfillable slot, exit non-zero, INV-3).

**Ordering (DP-4, determinism-preserving):** within each slot's surviving domain, candidates are ordered **score-descending, then the existing §8.4 tiebreak** (dictionary order, lowest-start). Score is a *total* order key layered above the current one, so: (a) the first legal fill found prefers high-score words → better quality even at `--min-score 0`; (b) for an unscored (uniform-score) dict the sort collapses to exactly the §8.4 order, so AC-FILL-3 still holds byte-for-byte. INV-2 preserved.

**Fill-quality report (DP-4, INV-3):** `fill` reports the produced fill's per-slot score distribution — `n` slots, `mean`, `min`, and a below-threshold count — mirroring `lint`'s report model and the benchmark's `score_fill.py`. The report is a **sidecar** (human summary on stderr; `--report-json` for machines); the canonical layout on stdout is unchanged, so export/round-trip and AC-FILL-4 are untouched (letters and scores never affect structure).

**AC-FILL-5** `fill --min-score N` excludes every candidate scoring `< N` from each slot's domain; a produced fill contains no word scoring `< N`, matching the benchmark `>=N`-dict result ([`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)).
**AC-FILL-6** Determinism (INV-2) holds with scoring: score-descending is a total order over the §8.4 tiebreak, and for an unscored/uniform-score dict every produced fill is byte-identical to the pre-scoring engine (AC-FILL-3 unchanged).
**AC-FILL-7** `fill` emits a fill-quality report (n / mean / min / below-threshold count) per INV-3 without altering the canonical layout on stdout.
**AC-FILL-8** A `word;score` dict is ingested with integer scores in the dict's native units (no normalisation; DP-5); unscored lines default to the uniform score **1** (≥ 1, so the default prune never removes them); malformed lines are reported (INV-3); the bundled default dictionary stays permissively licensed (INV-4).

*Implementation-time refinements (surfaced by [`research/wordlist-scoring-2026.md`](research/wordlist-scoring-2026.md)) — **both resolved by the DP-5 micro-pass (§10)** and folded into the paragraphs above:* (i) **Scale units** — `--min-score N` is in **the dict's own native units** (documented, deterministic, no auto-normalisation), not a fixed 0–100 assumption. (ii) **Score-0 semantics** — the default prune is **`score ≥ 1`**, excluding only the score-0 blocklist floor, with the invariant reframed as "the default never removes *usable* words." Neither reopens the LOCKED core (DP-4).

### 8.4b `fill` search-power levers — `--budget` / `--seed` / `--shuffle`  **[LOCKED — DP-6]**

The completion gap is real but **narrow** (measured — the FS-3(b) frontier,
[`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)): the
fixed-budget MRV completes every benchmarked mask except the blocked UK-style
grids, `blocked_13b`/`blocked_15a` defeat ingrid_core too, and **`blocked_13a`
at `--min-score ≤ 30` is the single grid×threshold row where ingrid (~10s)
beats crosswordsmith**. DP-6 (§10) probed the two cheap levers against that
row and adopts them for what they measurably *are* — control and variety —
while naming crossing-aware forward-checking as the only path to the row
itself. That follow-up pass has since run — **DP-7 (§10): not adopted**, its
2026-07-16 amendment re-sized the fix as a bounded MAC + dom/wdeg search
upgrade, and **DP-8 (§10) then adopted it as the §8.4c search core**.

- **`--budget N`** (positive integer, inference count): the §8.4 search budget
  — previously the hardcoded `fill_budget(800_000_000)` — becomes a documented
  default with a CLI override. Deterministic (INV-2): the budget never changes
  *which* fill the search finds, only whether the search runs long enough to
  find it or reports the ordinary `not proven within budget` outcome
  (AC-FILL-1's third arm; a non-zero exit with `--out` still writes nothing,
  §5.2). **An escape hatch and experiment knob, NOT a completion fix** —
  measured: ×20 the default (16×10⁹ inferences, ~6 min of search) does not
  complete `blocked_13a` at `--min-score` 30 or 1. Docs must never present it
  as buying completion on hard grids.
- **`--seed N` / `--shuffle`**: §7.6's opt-in perturbation, mirrored onto
  `fill` for **variety** — alternative fills of the same grid. At dictionary
  load, only equal-score bands are permuted, so score-descending quality remains
  primary. During the §8.4c search, each restart makes weighted 4:2:1 picks from
  the top three candidates; a supplied seed drives the reproducible stream and
  `--shuffle` draws a fresh seed, reported under `--verbose` so a liked fill can
  be replayed. The flags are mutually exclusive. The default path uses the same
  restart policy on a pinned engine stream, so it remains a pure function of the
  input (AC-FILL-3/13) even though later attempts consult that pinned stream.
  The PRNG is the engine-owned portable **splitmix64**, never SWI's native RNG
  (CLI↔WASM parity; see [`wasm/README.md`](../wasm/README.md)). These remain
  variety/control levers, not completion promises; a seed may help or hurt a
  marginal run under a finite budget.
- **v1 scope**: `--seed`/`--shuffle` apply to the text `--dict` path and are
  rejected with `--index`/`--save-index` (index artifacts are order-pinned
  byte-stable caches, and — carrying no scores — they cannot honor the
  equal-score tie contract). `--budget` is a pure search parameter and
  composes with every fill mode.

**AC-FILL-9** `--budget N` overrides the documented default (800,000,000
inferences). Identical input + identical budget ⇒ byte-identical outcome
(fill or failure report; INV-2); changing the budget never alters the
*content* of a produced fill, only fill-vs-not-proven.
**AC-FILL-10** `--seed N` is reproducible (identical input + `N` ⇒
byte-identical output); `--shuffle` reports its drawn seed under
`--verbose`; with neither flag no RNG is consulted and output is
deterministic (AC-FILL-3). *(Amended by DP-8: under the §8.4c search core
the seed's perturbation is **weighted-random top-3 candidate promotion**
per expansion — an accelerator/variety lever — replacing §8.4b's original
ties-only reordering, which was specific to the retired MRV tree. The
reproducibility, verbose-reporting, and no-RNG-without-flags clauses are
unchanged.)*
**AC-FILL-11** `--seed`/`--shuffle` together, or either with
`--index`/`--save-index`, error with a usage hint (AC-CLI-2); the §8.4/§8.4a
reporting contract (INV-3, quiet-success §5.1) is unchanged by all three
flags. *(DP-8 note: the index-artifact rejection is retained as a
conservative v1 scope choice — the §8.4c top-3 pick no longer structurally
needs scores, so lifting it is possible future work, not part of this pass.)*

*Contract LOCKED at DP-6; built 2026-07-15 per
[`plans/fill-search-levers-implementation.md`](plans/fill-search-levers-implementation.md)
(the [`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md) probes
are its baseline evidence). Seed semantics amended by DP-8 (§8.4c).*

### 8.4c `fill` search core — MAC + dom/wdeg + restarts  **[LOCKED — DP-8]**

The engine's answer to the DP-6/DP-7 reference row (`blocked_13a` at
`--min-score ≤ 30`: ingrid_core ~9s, the §8.4 MRV tree budget-exhausted at
every probed budget/ordering). Adopted on the DP-7-amendment evidence
([`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md), MAC
probes section): the full recipe closes the row at quality parity with
ingrid_core while keeping the §8.4a score-first candidate order, with a
default path that is a **pure function of the input** (no OS entropy, no
run-to-run variance; see AC-FILL-13 as amended by the C3 build findings
below).

**The search core** (replaces §8.4's MRV/backtracking tree; the §8.4/§8.4a/
§8.4b *contracts* — outcomes, determinism, budget, scoring, seed flags —
are preserved, which is why this lands as a revision, not a new engine):

1. **Domains as candidate masks.** Every unfilled slot carries the bitset of
   dictionary words that can still legally fill it (over the §8.4a
   score-ordered per-length bucket, so ascending-bit materialization IS the
   score-desc-then-dictionary candidate order — the quality contract is
   structural, not re-sorted). Slots already constrained by seeds/crossings
   start from the intersection of their bound letters' masks.
2. **MAC propagation (AC-3).** Placing a word intersects each crossing
   slot's domain with the placed letter's mask, then propagates
   letter-support masks across the crossing graph to a fixpoint. A domain
   wiped to zero fails the placement immediately.
3. **dom/wdeg slot selection.** Every crossing carries a conflict weight
   (init 1, +1 whenever its revision wipes a domain — global learning state
   that survives backtracking). The next slot minimizes
   `domain-size / Σ(weights of crossings to unfilled neighbours)` —
   replacing bare MRV with failure-guided ordering.
4. **Restarts.** Attempts run under a growing node cap (500, ×1.5); on cap
   the attempt is abandoned and search restarts from the root **keeping the
   learned weights** (aged ×0.99). *(C3 amendment)* Weight learning alone
   does not diversify restarts (a greedy-only engine re-treads the same
   doomed prefix — measured: open 17×17 × full ENABLE, 23 attempts / ~1M
   nodes without converging), so attempts after the first switch pick
   policy (point 5) — restart diversity is weights **plus** diversified
   picks.
5. **Candidate picks** *(C3-amended shape)*. Default path: attempt 1 is
   strict best-first (greedy — the pure candidate order, no draws), and
   attempts ≥ 2 use the weighted top-3 promotion ([4,2,1]) on the
   engine-internal splitmix64 reseeded from a **pinned engine constant** —
   still a pure function of the input. Under `--seed N`/`--shuffle`: every
   attempt is top-3 on the user's stream (§8.4b as amended; measured as a
   ~18× accelerator on the hardest row and the variety lever).
6. **Value-order diversity** *(C3 addition)*. A dict with **no ordering
   information** — a plain word list, or a scored dict whose surviving
   words are a single equal-score band — is loaded in a **pinned-shuffle
   order** (same engine constant) instead of lexicographic: top-3 over a
   lexicographic prefix is an alphabetical clump (AAH/AAL/AAS…) with
   near-zero letter diversity, and the C3 ladder showed that clumped order
   defeats the restart portfolio on open grids over big uniform dicts
   (g17_50k, g17/g21 full-ENABLE), while the pinned shuffle completes all
   of them in seconds. Dicts with **real score bands keep the strict §8.4a
   score-desc-then-lex order** — measured in the other direction on the
   scored reference row: lex bands converge (probe 3/3), in-band
   permutation starves the budget. The seeded path's DP-6 load
   perturbation (whole-list / within-band on the user's stream) is
   unchanged.

**Outcome mapping (AC-FILL-1 unchanged):** fill found ⇒ `filled`; an
attempt exhausts its whole tree *without* hitting the node cap ⇒
`infeasible` (exhaustion under no cap is a proof; propagation and learning
reorder branches, never prune legal ones — a root-propagation wipeout is
likewise a proof and names the wiped slot); the inference budget trips
first ⇒ `not proven within budget`. `--budget N` keeps its §8.4b semantics
(inference count, AC-FILL-9) over the new tree.

**Determinism (AC-FILL-3 held, one-time re-baseline):** the default path is
fully deterministic — weights, propagation order, restarts, the pinned load
shuffle, and the pinned top-3 stream are all pure functions of the input
(the engine-internal splitmix64 on pinned constants is bit-identical on
every build, GMP and LibBF alike; no OS entropy is ever touched outside
`--shuffle`). Fills **change once** at adoption (the tree is different):
one engine version bump with a one-time golden regeneration,
`fill_identity.sha256` re-baseline, and fill perf-ratchet re-baseline.
AC-FILL-6's "byte-identical to the pre-scoring engine" clause is historical
as of this bump (it pinned the §8.4a layering over the *MRV* tree; the
§8.4a ordering contract itself — score-desc bands first — carries forward
structurally in the masks, with the single-band/lex tail amended per
point 6).

**AC-FILL-12** On the DP-6 reference row (`blocked_13a`, STW-class scored
dict, `--min-score 30` and `1`), default (RNG-free) `fill` completes within
the default budget, at fill quality ≥ the pre-§8.4c engine's on every grid
both complete ([`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)
is the standing gate).
**AC-FILL-13** *(as amended during the C3 build)* The default path is a
pure function of the input: identical input ⇒ byte-identical output
(AC-FILL-3), including across CLI/WASM. It touches no OS entropy and has
no run-to-run variance; it MAY drive the engine-internal splitmix64 from
**pinned engine constants** (the C3 pinned load shuffle and the attempt ≥ 2
top-3 stream) — "deterministic" is the contract, "draw-free" was only the
original means and survives on attempt 1. Only `--shuffle` ever touches OS
entropy.
**AC-FILL-14** An `infeasible` verdict is issued only on proof (uncapped
exhaustion or root-propagation wipeout, naming the slot); a capped/budgeted
stop reports `not proven within budget` (INV-3 — never "infeasible" on a
timeout).

*Contract LOCKED at DP-8 (§10); implementation per
[`plans/fill-mac-dwd-implementation.md`](plans/fill-mac-dwd-implementation.md).*

### 8.5 Backlog — tagged, not yet specified
These are recognised future capabilities. Each is **out of scope until specified here** (a §10 decision pass per feature). Listed so they are tracked, not so they are built. **Evidence & prioritization** for these against the 2026 competitive field live in [`research/setter-tool-landscape-2026.md`](research/setter-tool-landscape-2026.md); the ★-tagged rows below are the three the 2026 research flags as the current highest-leverage backlog and which need a decision pass + spec + implementation plan next.

| Feature | Flavour | Note |
|---|---|---|
| ★ **Scored fill** (`fill --min-score` + fill-quality report) | B | **2026 research: the #1 competitive gap.** Every serious filler (Crossword Compiler / CrossFire / ingrid_core) drives fill by per-word score; crosswordsmith's scoreless MRV places non-word junk (measured — `AAAAA`/`AAAAQ`). Closable **license-clean** via Spread the Wordlist (CC BY-NC-SA 4.0). A `score≥50` dict prefilter already recovers ingrid-parity quality in the prototype. **Built (2026-07-15): DP-4 → §8.4a (as amended by DP-5) — native `--min-score 50` matches the benchmark's `>=50`-dict column on every completable grid.** Evidence: research §D + [`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md). |
| Crossing-aware **MAC + dom/wdeg search upgrade** in `fill` — the ingrid-class completion fix | B | **ADOPTED — DP-8 (§10) → §8.4c [LOCKED].** The full arc: DP-6 elevated it to the named necessary path; DP-7 first sized it as an engine transplant (propagation alone fails the reference row), then its amendment found dom/wdeg closes the row at spike speeds with the score-first order intact, and the determinism probe showed an RNG-free variant suffices ([`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)). DP-8 took the go decision; spec at §8.4c, build per [`plans/fill-mac-dwd-implementation.md`](plans/fill-mac-dwd-implementation.md). |
| Bundle/offer the **Collaborative Word List** as a scored lexicon | B | **RESOLVED — DP-9 (§10), built per [`plans/cwl-bundling.md`](plans/cwl-bundling.md).** Bundled as the clearly-flagged optional asset `dicts/cwl50.dict` (digit-filtered `score ≥ 50` subset of a pinned MIT snapshot, 252,200 entries) + `scripts/fetch-cwl.sh` for other floors from the same pin; **defaults untouched** (§8.4a posture stands — the default-change blast radius this row flagged was weighed and declined). The staleness/band/audience caveats were converted to measurement in [`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md) (CWL sections, 2026-07-15 + 2026-07-16). |
| `fill` capacity robustness — fail cleanly at the two measured stack envelopes | B | **RESOLVED — DP-10 (§10), built per [`plans/fill-capacity-cleanfail.md`](plans/fill-capacity-cleanfail.md).** The clean-error slice was adopted (AC-FILL-15: a capacity overflow at dictionary load/index or during search reports as an ordinary one-line §5.1 failure naming the phase, the limit, and the remedies — never a raw stack dump); the *envelope itself* was left unchanged and documented (streamed/segmented index build and a raised default stack were declined — no measured need at bundled-data scale). **DP-11 later adopted the segmented build**, once the browser's 256 MB limit gave it a measured need. Original evidence: the DP-9 grounding runs ([`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md) §8.4c-CWL findings): (a) dict **load** >~500k words blows the default 1GB stack at `build_index`; (b) §8.4c **search** blows the global stack in `mac_support` bignum masks on full-13 domains at ~437k-word band width. |
| `fill --seed`/`--shuffle` load-walk is O(n²) per equal-score band — minutes on the bundled lexicon | B | **RESOLVED + BUILT (A2-KS, 2026-07-16; no contract change).** The old selection walk's exact sequence proved replayable: a local Fenwick tree consumes the same one draw per survivor, selects the same `V mod N` live rank, and deletes that original position in O(log n). Independent old/new replay matched 1,285 seed×length cases including the following PRNG draw. The `cwl50` trivial-grid reproducer fell **171.14s → 9.57s (17.88×)**; seeded golden, 11-rung identity, both inference ratchets, fuzz, and CLI/WASM parity stayed clean without re-recording. The re-contract arm was unnecessary. Evidence: [`plans/fill-perf-program-2026-07.md`](plans/fill-perf-program-2026-07.md) A2 and [`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md). |
| Per-entry cluing-potential annotation (`meta.cluing`) | B | Computed at emit-time answer→meta join; engine stays metadata-agnostic. 2026 research: MyCrossword's anagram-%/device-balance heuristic is a ready blueprint. |
| Nina seeding | Shared | **Absorbed into the fragment-grid primitive** (§6.6) — not a separate feature. (Qxw "free lights" confirm the capability is served nowhere open.) |
| `min_len:3` hard floor option | B | Soft default for TOC; always *report* sub-3. |
| ★ Clue stockpile keyed by answer (`meta`) | B | Pure data plumbing on the answer key. **2026 research: unserved across the entire surveyed field (both passes) — a genuine differentiator, and low-effort.** Needs decision pass + spec + plan. |
| Prolog-native pattern/anagram query endpoint | B | Maps onto unification/backtracking. 2026 research: Nutrimatic's `A/C/V/#/_` + `<…>` + `&` syntax is a ready model. |
| Wordplay-decomposition engine (`meta.clueCandidates`) | B | Generate + verify via backtracking; prune hard. |
| Batch/deck interface + shell exit codes | Shared | Pipeline embedding. |
| Scored `arrange` drop-order/tiebreak | A (legacy) | Secondary to the scored-fill row above; scores were de-scoped for `arrange` (§3), so this is a tiebreak/drop-order signal only (must preserve determinism + the closed-set model). Currently dormant. |

> The third ★ priority — **`stats`/`inspect` + `diff` verbs on the `xword` companion** — is tracked in [`xword-status.md`](xword-status.md) (xword lives on its own spec/status, not §8.x); the full xword breadth shortlist is [`plans/xword-breadth-expansion.md`](plans/xword-breadth-expansion.md).

---

## 9. Cross-cutting requirements

Re-stated as testable obligations (the invariants from §4 plus determinism/license):
**AC-X-1** No component threads `meta` through placement or numbering (INV-1) — verifiable by a placement run being identical with `meta` stripped.
**AC-X-2** All output is stable sorted-key JSON; no nondeterministic ordering (INV-2).
**AC-X-3** Every drop/compromise/infeasibility is reported in output, never swallowed (INV-3).
**AC-X-4** No bundled data carries a non-permissive license (INV-4).

---

## 10. Open-decisions register

The **only** sanctioned places where scope is still undecided. A component cannot be promoted from DEFERRED/PARTIAL to LOCKED until its rows here are resolved in a recorded decision pass.

| # | Component | Open decision | Status |
|---|---|---|---|
| OD-1 | `fill` (§8.4) | Blocked-only v1, or design barred-compatibility in from the start? | **resolved (DP-1): blocked-only v1** — reuse the existing blocked cell model; barred is a separate engine, deferred indefinitely (§3). |
| OD-2 | `fill` | Dictionary integration shape: in-memory index, external index, query protocol? Which lexicon as default (UKACD18 confirmed license-clean)? | **resolved (DP-2): in-memory pattern index** (by length + a (length,position,letter) index), normalised to A–Z; **default lexicon UKACD18** (redistributable freeware — **not** BSD-3; ship its license text verbatim when bundled) via `--dict FILE` (bundled when the data is on hand; a small fixture wordlist ships for tests). |
| OD-3 | `fill` | How seeds/fragment-grid semantics carry into open-dictionary fill (pin-and-fill-around vs. seed-as-hint). | **resolved (DP-1): pin-and-fill-around** — seeds are HARD PINS via the §6.6 fragment-grid primitive, identical to `arrange`. |
| OD-4 | `fill` | Which house-style profiles ship in v1, and the failure contract when no fill exists. | **resolved (DP-2): the §8.3 stock-grid templates ARE the v1 profiles** — `fill` fills any pre-validated blocked grid (stock or user-supplied) from the dictionary, seeds pinned. **No-fill contract:** report the unfillable slot(s) and exit non-zero (INV-3), mirroring `arrange` strict's outcomes (filled / infeasible-naming-slots / not-proven-within-budget). |
| OD-5 | Stock-grid library (§8.3) | Template schema (black-square mask vs. explicit slot list vs. both). | **resolved (DP-1): black-square mask** is the single source of truth; slots are derived on load (no redundant slot list). |
| OD-6 | Stock-grid library | Which specific grids seed the bundled library, and provenance/license of each. | **resolved (§8.3 build): ships `blocked_13a`, `blocked_13b`, `blocked_15a`** — original, 180°-symmetric, all PASS under `lint --profile blocked-uk`. Set grows by adding validated masks. |
| OD-7 | `lint` barred profile (§8.1) | Exact barred-Ximenean per-length unch table; per-publication barred symmetry codes — primary-source before building. | **resolved (DP-3): the Ximenean band is primary-sourced + built** (Ximenes 1966 + Azed); symmetry relaxed to advisory (per-publication codes not modelled — documented simplification). |
| OD-8 | Backlog (§8.5) | Each backlog feature needs its own decision pass + spec section before implementation. | open |
| OD-10 | `fill` scored extension (§8.4a) | Scored-dict format + default lexicon; `--min-score` as hard prune vs soft tiebreak; determinism under scoring; fill-quality report shape; license of any bundled scored list. | **resolved (DP-4, refined by DP-5): see §8.4a** — `word;score` dict in the dict's native units (DP-5); `--min-score N` hard prune (default `score ≥ 1` per DP-5 — excludes only the score-0 blocklist floor, so the default never removes *usable* words) + score-descending ordering layered on the §8.4 tiebreak (INV-2 held; unscored dict byte-identical to the pre-scoring engine); fill-quality sidecar report (INV-3); bundled default stays permissive UKACD18, STW (CC BY-NC-SA) opt-in via `--dict`, never bundled as default (INV-4). |
| OD-9 | `arrange` (impl, not product) | Empirical calibration of `ε`/`target`/`τ`; thin fragment-form syntax; duplicate-answer disambiguation. | **resolved (DP-1):** calibration locked at `WCap:WTail=5:1` (ε=0.2) / `target=ceil(L/2)` / `τ=0.30`, with `--check-target` the tunable escape hatch; thin fragment-form **deferred** (canonical-only) *(since implemented for `arrange --fragment` and `fill --seeds` — AC-FRAG-4, see §6.6)*; duplicate input answers **rejected** (answers are unique). |

### Decision passes

- **DP-12 (2026-12-28).** Adopts a scored grid generator, the `grids` verb (§8.3a), and removes §8.3's "not a generator" clause. *Why the old reasoning no longer holds:* a few dozen grids are enough for a newspaper, whose setters fit words to its grids. The use now in view is the reverse, finding a grid for words a setter already has ([`research/setter-grid-start-2026.md`](research/setter-grid-start-2026.md)), and there the choice of grids decides whether the words fit. No collection we could bundle was found either: GNOME Crosswords' 149 British 15×15 grids sit in a GPL-3.0 project with no stated origin, and the Words Up library states no licence (INV-4). *Evidence that scoring matters* (throwaway Python, 148 grids a side, random lists of British words of 4–11 letters): some grid held all of an 8-word list for 40/40 lists with top-scored grids, 35/40 with GNOME's and 36/40 with unscored legal grids; for 10 words, 25/30, 15/30 and 13/30. All 148 top-scored grids passed `blocked-uk` without a FAIL and filled from a 63k-word list (median 237 ms). *Evidence that the search is cheap* (throwaway Prolog on the engine's PRNG, 1,000 distinct grids each): 15×15 British took 2–5 s depending on the starting pattern, with 96–99% passing `lint`; 13×13 took 1.4 s; 15×15 American 0.9 s, 99.7% passing; 21×21 British 77 s. `lint` adds 3–6 ms a grid up to 15×15 and 13.5 ms at 21×21. Blind random placement had managed about 1.5% legal. *Choices:* (1) the user's rubric is data, with a fixed set of features rather than an expression language; (2) British grids come only from the alternating pattern, which covers 144 of GNOME's 149 but none of our three `blocked_*` grids; (3) `half-rounded-down` exists because 27 of the 149 meet that level and not `half`; (4) integer scores and the engine's own PRNG keep results equal between native and browser builds. *Deferred:* choosing a generated set to ship, until an app needs one. *Not measured:* whether setters like the look of the results, `half-rounded-down` search, 23×23, and the weights for `cryptic-13` and `american-15`, which the build must calibrate and record here. *Calibration (the build, same day; 148 grids a side, random lists of 4–11 letter words not used while tuning):* some grid held the whole list for 8 words: 55/60 lists with a pool of 1,000, 59 with 3,000, 59 with 6,000, 56 with GNOME's grids and 58 with the throwaway Python set; 10 words: 30, 42, 43, 34 and 48 of 60; 12 words: 1, 7, 6, 7 and 6 of 40. So a pool of 1,000 is slightly behind GNOME's set and 3,000 is ahead of it up to 10 words. Pool size matters more than any weight tried, and at 12 words 148 grids of any kind are too few. GNOME's set still has more fitting grids per list at 10 words (4.5, against 3.0 for a pool of 3,000), because more of its slots are of middling length (25 of 30 are 5–10 letters, against 20 of 30). Three terms were added to `cryptic-15` for this: `blocks` above 66 and `largestBlockGroup` above 5 (the first grids had thick black slabs at the edges; GNOME's typical values are 65 and 5), and a reward for slots of 5–10. *Time for the default 1,000-grid pool (rough):* `cryptic-13` 1.5 s, `cryptic-15` 3 s, 21×21 and 23×23 British 6–8 s, `american-15` 25 s, 21×21 American 3 min 39 s. American grids are slow because most attempts miss the slot range. `cryptic-13` and `american-15` were tuned by eye and by their feature values only; neither has had the word-fitting test.
- **DP-11 (2026-12-25).** Reopens DP-10's declined segmented index build: the concrete need arrived. *Grounding:* the browser worker caps the Prolog stack at 256 MB on purpose, so a runaway search ends as a clean error rather than a killed tab. Under it a 172,823-word list (`enable1`) failed on every grid tried, although the loaded data is only about 100 MB; the peak was garbage from indexing every letter of every word at once. *Resolution:* (1) `build_index/2` indexes one word length at a time; (2) a fill passes its grid's slot lengths to the loader (AC-FILL-17), which filters after the dedupe, prune, shuffle and ordering so that results are unchanged. The filter is an explicit loader option that defaults to every length, because the artifact builder and `load_dict/3` do not know the grid. *Measured (smallest working stack, native):* `enable1` on 13a 857 → 302 MB, `cwl50` on `amer11` 658 → 279 MB. In Chrome at 256 MB, `enable1` now fills 13a, 17a, 21a and `amer11`; a 12-length grid is at the limit and fits only sometimes. The two do not compare directly: native can need more than Chrome for the same fill. *Not solved:* `cwl50` on `amer11` still exceeds 256 MB in Chrome. The worker's total memory grew with each large fill until fills failed; that was a separate leak in how SWI-Prolog's stacks are freed under Emscripten, fixed the same day in the WASM build (`wasm/build/web-alloc.c`), which also took these fills from about 720 to 500 MB. A hard grid that used to fail fast on memory now searches until its budget ends. *Rejected for now:* keeping words as strings until they are indexed. It saves more on short-slot grids, but adds 4–6% to every full load (over the `load_inf` ratchet) and needs a second word representation in the scored path.
- **DP-10 (2026-07-16).** The §8.5 capacity-robustness row's decision pass, deliberately scoped to the **cheap slice**: make both measured stack-overflow modes fail *cleanly*; change nothing about the envelope itself. *Grounding (same day):* both crashes already exit 1 — the top-level CLI catch maps them — so the defect is purely the report: SWI's `resource_error(stack)` rendering is a multi-line raw dump (stack stats + a backtrace that includes kilobyte-scale bignum mask spew on the search mode), indistinguishable from an engine bug, with no remedy named. That violates the spirit of §5.1's failure-report contract (INV-3: report, don't dump). *Resolution:* **adopt AC-FILL-15** (§8.4) — `fill.pl` guards its two phases (dictionary load/index: `load_dict`/`fill_load_index`/`fill_save_index`; search+emit: `fill_place_and_emit`) with a `resource_error(stack)` catch that emits the house one-line failure (phase + configured `stack_limit` + remedies) and fails, exactly the budget-exhaustion report shape; every other exception rethrows untouched. The remedy line can name a **working** escape hatch with zero new CLI surface: `swipl --stack-limit=<size> ./crosswordsmith …` was verified to run the shebang launcher normally (the runtime `set_prolog_flag(stack_limit, N)` path per the local manual, cmdline §2.4.3). *Declined, explicitly:* raising the default stack limit (moves the cliff, changes memory behavior for every user); a streamed/segmented index build (no measured need — the bundled lexicon and every documented workflow sit inside the envelope; reopen on a concrete user need); a new `--stack-limit` CLI flag (§5 surface for something the swipl invocation already provides). *Boundary notes:* the browser/wasm path inherits the same guard (a capacity overflow becomes the ordinary clean failure instead of an unhandled error; the wasm build's own stack configuration is out of scope), and failure-path-only changes mean goldens, `fill_identity.sha256`, and both ratchets are untouched by construction. Verification: white-box plunit on the guard mapping (+ a real-overflow test under a lowered per-thread `stack_limit` if it proves stable), full `make test`/`make fuzz`.
- **DP-9 (2026-07-16).** The §8.5 CWL-bundling row's decision pass (the "decision pass pending" left by DP-6's naming note): **GO — bundle the clean-floor derivative as an opt-in asset; defaults untouched.** *License (INV-4):* re-verified at source this pass, not taken from the research doc — the [Collaborative Word List](https://github.com/Crossword-Nexus/collaborative-word-list) repo carries SPDX **MIT** (LICENSE © 2021 Crossword-Nexus, verbatim copy fetched), is not archived, and its `xwordlist.dict` was last changed **2023-02-12** (pinned: commit `2efe76e11ef3`, raw sha256 recorded in `dicts/README.md`). *Evidence* (all in [`../benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md), "CWL on the §8.4c engine"): quality — native `--min-score 50` with CWL **beats ingrid_core on all five completable masks** (means 78.1–83.1 vs 77.0–78.8, report-json gate passing); capacity — the full 566k list crashes `build_index` at the default 1GB stack and the ≥30 band (437k) crashes §8.4c MAC propagation on full-13 grids, both as raw overflows, so **the `score ≥ 50` subset (252,200 entries) is the largest floor measured inside both engine envelopes** — and it coincides with the documented clean-floor convention; hygiene — the digit-bearing entries the 2026-07-15 measurement flagged (992 lines, the eager-`MPJS` artifact) are filtered from the shipped derivative. *Resolution, three decisions:* (1) **Distribution — bundle + pinned fetch script.** `dicts/cwl50.dict` ships in-repo (3.7MB, ~1.1MB packed — priced against the repo's 4.7MB pack and accepted) with the MIT text + provenance/regeneration record in `dicts/`; `scripts/fetch-cwl.sh` re-materialises the bundled artifact **byte-identically** (sha256-gated against the pinned upstream commit — an *unpinned* fetch was rejected as breaking the determinism claims) and can emit other floors (`≥30` loads but is documented as outside the search envelope on full-13 grids; the full list cannot load). Doc-only and fetch-only were rejected: the row exists because users can't see the §8.4a/§8.4c wins without a scored list in hand. (2) **Default semantics — unchanged.** `--dict` still defaults to the bundled tiny sample; CWL is opt-in. Changing the default would re-run the DP-8-class churn (goldens, `fill_identity.sha256`, ratchet, wasm payload/parity) for demo convenience only, and CWL's American-style register is the wrong default for a UK/cryptics-oriented toolkit (§8.4a's default-lexicon posture stays LOCKED; no §5 change — no new flags). (3) **`--min-score` guidance — the 50-convention ports.** CWL is 0–100 and 50-compatible in practice (85.9k entries at exactly 50; floor 0/1 = misspellings + flagged-sensitive), but band *meanings* are observed, not documented — docs say so. The bundled `cwl50` needs no flag at all (floor pre-applied; the DP-5 default `≥ 1` prune is a no-op on it); `--min-score 75`/`90` are the stricter in-file bands. *Adjacent adoption:* `amer11` — the benchmark's authored American 11×11, original and in-repo — is promoted to `grids/amer11.json` under OD-6's "set grows" clause (mask PASSes `stockgrid_report`; its `cwl50` fill PASSes `lint --profile blocked-uk`, 222 checks) so the bundled list has a shipped grid it demonstrably fills (6.4s end-to-end, mean 78.1, 0 below-clean). *Honesty pins:* staleness (frozen 2023-02-12) is documented at the point of use, not hidden; **no loadable CWL floor fills `blocked_13a`** (@50 defeats both engines exactly as with STW — clean 3m57s not-proven exit; @30 is the capacity crash) — the DP-8 reference-row completion is STW-specific and the docs must not pair the CWL bundle with the UK stock grids as a demo; the two capacity overflows are recorded as a NEW §8.5 engine-robustness row (raw crash ≠ the §5.1 failure contract), deliberately **not** built in this pass (data distribution only — DP-8/§8.4c is not reopened).
- **DP-8 (2026-07-16).** Go/no-go on adopting the DP-7-amendment search recipe into the engine: **GO** — the §8.5 "MAC + dom/wdeg search upgrade" row is promoted through its decision pass into the LOCKED **§8.4c** search core, accepting the contract churn DP-6/DP-7 priced (one engine version bump: fills change once, golden regeneration, `fill_identity.sha256` re-baseline, fill perf-ratchet re-baseline). *Why now:* every design unknown was measured before this pass — completion (3/3 seeds, both gap thresholds), quality (mean 44.81 vs ingrid 44.4, score-first order intact), determinism (an RNG-free variant closes both thresholds; randomness is only an accelerator), and validity (fills hard-verified by unification) — so the remaining cost was pure churn, and the alternative was carrying a documented completion gap against the closest competitor with a measured fix in hand. *Contract shape:* §8.4's search description revised (MRV → §8.4c); §8.4b's seed semantics amended (ties-only → top-3 promotion; the ties framing was MRV-tree-specific); AC-FILL-12/13/14 added; AC-FILL-6's backward-byte-identity clause marked historical; the §8.4b index-artifact seed rejection retained as conservative scope. *Honesty pins carried into the ACs:* "infeasible" only on proof (AC-FILL-14 — the probe's own timeout-mislabel bug, promoted to a contract clause); the fill-quality benchmark stays the standing gate (AC-FILL-12); `blocked_13b`/`blocked_15a` remain expected failures (they defeat ingrid too — completion there is NOT promised by this adoption). The crossing-aware forward-checking decision pass — the follow-up DP-6 named as the necessary path to the one measured completion gap (`blocked_13a` at `--min-score ≤ 30`; ingrid_core ~9–10s, crosswordsmith budget-exhausts). *Evidence* (MAC probes in [`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md), run against the engine at the §8.4b build): (1) **ingrid_core 1.3.1 is not plain forward-checking** — source analysis shows a full Balafoutis-style MAC stack: AC-3 to fixpoint with *incremental* per-cell glyph counts, dom/wdeg variable ordering with persistent conflict-weight learning, a **static fillability value order that dominates word score ×180** in its default weights, weighted-random top-3 picks, and randomized restarts. (2) A validated throwaway MAC probe (AC-3 fixpoint over the crossing graph on the F-H2 letter-mask index; fills 3×3 and 9×9, cleanly replays the engine's 9×9 solution) **fails the reference row in all three configurations** at 1800s: deterministic MAC (191,297 nodes), MAC+restarts (211,115 nodes), MAC+restarts+fillability value order (186,954 nodes) — vs ingrid_core 8.8s re-timed the same day. (3) The probe runs ~10ms/node; ingrid's incremental-AC node rate is 2–3 orders of magnitude faster, and fillability ordering alone collapsed 9×9 node counts ~13× — the completion therefore lives in the *combination* (MAC propagation + dom/wdeg learning + fillability order + native-rate incremental AC), not in propagation as such. (4) Honesty pins: the fillability value order that powers ingrid **inverts the §8.4a quality-first contract** (score-descending; measured +5–16 pts mean-score advantage), and naive MAC is *slower* than the shipped engine on completable grids (9×9: ~1.4s engine vs 2.0–6.1s probe). *Resolution:* **no engine-contract change now.** MAC-class propagation is necessary but measurably not sufficient; closing the row means adopting essentially ingrid's whole search core — a new engine, with §8.4/AC-FILL-3 churn, a quality-contract tension, and an easy-grid regression — not a pruning patch on the current one. The reference row is reclassified from "open gap" to a **quantified, documented engine-class limitation** (README limitation + `benchmarks/fill_quality/` record). The §8.5 row stays on the backlog with this evidence attached; what would reopen it: a concrete user need for dense themeless-style fills at low `--min-score`, or a design that reconciles fillability ordering with the §8.4a quality contract (e.g. fillability as tiebreak *within* score bands, unmeasured). `blocked_13b`/`blocked_15a` remain genuinely-hard pins (defeat ingrid too) — not re-run, per the DP-6 report-don't-chase pin. *(Incidental: the probe surfaced an SWI-Prolog `\` int64-boundary arithmetic quirk, recorded in the benchmark README as a re-runner caveat and candidate upstream report.)* ***Post-DP-7 evidence (2026-07-16) — sizing AMENDED:*** the one stack component the pass never isolated, **dom/wdeg conflict-weight learning**, was probed the next day (`probe_mac_dwd/6`, results in the benchmark README) and **closes the reference row at spike node rates with the §8.4a score-first value order intact**: 3/3 seeds complete `blocked_13a` @ 30 in 7–12s / 451–908 nodes (and @ 1 in 12.6s), each fill hard-verified by unification onto shared cell variables, at quality parity with ingrid_core (mean 44.81 vs 44.4). This falsifies two of the resolution's three sizing claims — native node rates are **not** required, and the fillability quality-inversion is **not** required (score-first beat fillability on wall time *and* quality) — while the third stands (propagation without learning stays a timeout). Corrected sizing: the row is closable by a **bounded search upgrade** (MAC propagation + dom/wdeg + seeded restarts, quality contract untouched), not an engine transplant. The **"do not adopt now" resolution stands as a product decision** — the §8.4/AC-FILL-3 contract churn (engine version bump, golden regeneration, ratchet re-baseline, restart-determinism posture) is unchanged and adopting it remains its own decision pass — but the "engine-class limitation" framing is withdrawn: the §8.5 row now reads as a buildable, measured-recipe upgrade awaiting a go/no-go *(since taken: DP-8, adopted as §8.4c)*. A same-day determinism probe closed the last design unknown: a **fully RNG-free variant** (strict best-first picks; restart diversity from the learned weights alone) still completes both gap thresholds (`@1` 9.1s / 604 nodes, `@30` 125.7s / 10,517 nodes, quality mean 44.63) — the seeded top-3 randomness is an accelerator (~18× on the hardest row), not a requirement, so an adopted engine can keep today's no-RNG-by-default contract with `--seed`/`--shuffle` as the opt-in fast/variety lever (§8.4b's existing shape).
- **DP-6 (2026-07-15).** The FS-4 search-power decision pass ([`plans/fill-scoring-uplift.md`](plans/fill-scoring-uplift.md) §3 FS-4), taken on fresh measurement. *Evidence:* (1) the FS-3(b) completion×min-score frontier (`matrix.sh`, [`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md)) narrowed the gap to a **single row** — `blocked_13a` at `--min-score ≤ 30` (ingrid_core ~10s): the authored fully-checked American 11×11 completes at every threshold, and `blocked_13b`/`blocked_15a` defeat *both* engines at every threshold. (2) A **budget ladder** (×2/×4/×10/×20 over the hardcoded 800M inferences) fails the row at every rung — 16×10⁹ inferences buy ~6 min of search and no completion; the tail is exponential, confirming the perf campaign's "speedups buy latency, never completion" from the product side. (3) An **ordering-diversity probe** — 8 salted deterministic reorders within equal-score bands, exactly the perturbation a `fill --seed` would apply — completes 0/8 at the default budget: no lucky-ordering escape exists. *Resolution:* adopt the two cheap levers for what they measurably are — **`--budget N`** (control/escape hatch) and **`fill --seed N`/`--shuffle`** (variety, mirroring §7.6 with the engine-internal xorshift PRNG) — as the new **§8.4b** [LOCKED], with the spec required to present neither as a completion fix; and **elevate crossing-aware forward-checking from menu option to the named necessary path** to the reference row — deliberately *not* spec'd here, because it changes the search contract (revises §8.4's search description and AC-FILL-3 across an engine version bump, one-time golden regeneration, fill perf-ratchet re-baseline) and carries FS-4's high-effort tag: it takes its own decision pass (§8.5 row), with this DP's probes as baseline evidence. Honesty pins: `blocked_13b`/`blocked_15a` are genuinely hard, not crosswordsmith-hard — report, don't chase (INV-3); pruning never flipped completion anywhere on the frontier (§8.4a's "never present `--min-score` as helping completion" stands measured). *(Naming note: the §8.5 CWL-bundling candidate was provisionally tagged "DP-6 candidate" before this pass ran; it is relabelled "decision pass pending" — the number is taken.)*
- **DP-5 (2026-07-15).** Micro-pass resolving §8.4a's two recorded implementation-time refinements, adopting the recommendations of [`research/wordlist-scoring-2026.md`](research/wordlist-scoring-2026.md) §5. **(i) Scale units — research §5.2 option (a):** `--min-score N` is in **the dictionary's own native units** — documented, deterministic, no auto-normalisation and no `--score-scale` flag in v1. Real scored lists are scale-heterogeneous (STW/Broda 0–100, XWord Info 5–60, Crossword Compiler ≤50), and auto-detection was rejected in the research itself as non-deterministic-feeling and data-hiding; AC-FILL-8's "scores 0–100" is reworded to native units accordingly. **(ii) Score-0 default — research §5.3 option (b):** the default prune becomes **`score ≥ 1`**, amending DP-4's "default `N = 0`" sentence — STW reserves score 0 for a deliberate blocklist (harmful/X-rated), so a default that admits score-0 words admits intentionally-excluded entries. The feasibility invariant is reframed from "never silently changes feasibility" to **"the default never removes *usable* words."** Consequence, intended and reported per INV-3: a grid fillable *only* by blocklisted words now fails by default (ordinary AC-FILL-1 no-fill). Two adjacent pins land with (ii): unscored lines' uniform score is **1** ("unrated" ≠ "blocklisted" — it survives the default prune, and claims nothing more), and docs *recommend* `--min-score 50` as the practical clean floor on 0–100-scale lists (documented convention: STW FAQ, XWord Info FAQ, ingrid_core's default) — distinct from the code default. DP-4's core (hard prune + score-descending ordering + sidecar report + license posture) is untouched; OD-10 stays resolved.
- **DP-4 (2026-07-15).** Resolved OD-10, promoting the ★ scored-fill backlog item (§8.5) through its required decision pass into the LOCKED **§8.4a** extension. Rationale: the 2026 landscape research (§D) + the [`benchmarks/fill_quality/`](../benchmarks/fill_quality/README.md) prototype *measured* scoreless MRV placing non-word junk while a `score≥50` prefilter recovered ingrid_core-parity quality — making scored fill the #1 competitive gap and its fix a small, no-regret extension of the existing MRV engine (one filter + one sort key, not a new engine). Score is treated as an intrinsic dictionary property (word→score), keeping the solver metadata-agnostic (INV-1) and the output layout score-free. `--min-score` defaults to 0 so feasibility is never silently changed; score-descending ordering is layered *above* the §8.4 tiebreak so determinism (INV-2) holds and an unscored dict stays byte-identical to the pre-scoring engine. The bundled default lexicon stays the permissively-licensed UKACD18 (INV-4) — Spread the Wordlist (CC BY-NC-SA) is an opt-in `--dict`, never bundled as default — and the `benchmarks/fill_quality/` harness is the standing regression (native `--min-score 50` must match its `>=50`-dict column). **Not yet implemented at DP-4 time; since built (2026-07-15, [`plans/scored-fill-implementation.md`](plans/scored-fill-implementation.md)) with the harness gate passing on all four completable grids.** *Post-DP-4 evidence:* [`research/wordlist-scoring-2026.md`](research/wordlist-scoring-2026.md) (2026-07-15) confirmed the "50 = clean floor" convention and the licensing verdicts (no cleanly-bundleable scored list *known at that time* — the default-stays-unscored choice is validated; the FS-6(b) follow-up, 2026-07-15, has since confirmed the **Collaborative Word List is MIT + scored**, so a bundleable candidate now exists — bundling it would be its own future decision pass, and the §8.4a default-lexicon posture is unchanged), and surfaced two implementation-time refinements recorded in §8.4a (scale-units + score-0 blocklist), since resolved by DP-5 above.
- **DP-1 (2026-06-30).** Resolved OD-1, OD-3, OD-5, OD-9 (see rows above). Rationale: these are no-regret — OD-9 was already settled by the shipped `arrange` (Phases 1–7); OD-1/OD-3 reuse existing primitives (the blocked cell model, the fragment-grid pins) so `fill`, *when built*, inherits `arrange`'s seed semantics; OD-5 picks the smallest asset (a mask; slots are derivable). **`fill` (§8.4) stays DEFERRED** — promotion to LOCKED still needs OD-2 (dictionary shape/lexicon) and OD-4 (profiles + no-fill contract). **Stock-grid (§8.3)** moves to buildable: OD-5 fixed here, OD-6 closes as its grids are authored.
- **DP-3 (2026-06-30).** Resolved OD-7. The Ximenean per-length unchecked-letter band was **primary-sourced** (Ximenes' 1966 *Ximenes on the Art of the Crossword* + the Azed slip conventions, two corroborating sources) and built as the `barred-ximenean` `lint` profile (`checked_band` rule over `barred_max_unch/2`). Barred symmetry is **relaxed to advisory** (WARN); exact per-publication symmetry codes are *not* modelled and barred linting applies the checking math to the canonical layout's words — a dedicated bar/edge model stays out of scope (§3). Documented simplification, recorded so the deviation is explicit.
- **DP-2 (2026-06-30).** Resolved OD-2, OD-4 (see rows above), completing the OD-1…4 set, so **`fill` (§8.4) is promoted DEFERRED → LOCKED** and built. Rationale: a single-puzzle CLI fill wants the simplest self-contained machinery — an in-memory pattern index over a bundled, license-clean lexicon (UKACD18, `--dict`-overridable) — and it should reuse what already exists: the stock-grid templates as the grid/profile, the fragment-grid primitive as hard pins (OD-3), and `arrange` strict's report-and-fail outcome contract (INV-3). The full UKACD18 is added when the data is on hand; a small fixture wordlist ships so the engine is tested end-to-end now.

---

## 11. Glossary

- **Flavour A / Flavour B** — the two product surfaces under one CLI (§1).
- **Closed-set / closed-set inversion** — placing only the user-supplied words, no filler dictionary (Flavour A).
- **Grid-first** — designing a legal black-square pattern up front, then filling it from a dictionary (Flavour B `fill`).
- **Checking / checked cell** — a cell shared by an across and a down word (occupancy ≥ 2).
- **Unch / unchecked run** — consecutive cells belonging to only one word; runs ≥ 3 are the triple-unch FAIL.
- **Fragment grid** — a partial layout the engine solves from; presence = fixed (§6.6).
- **Capped reward / cap target** — `min(checked, ceil(L/2))`; the cap is what produces balance (§7.2).
- **Anytime / budget** — return best-so-far within a node/inference-count budget (not wall-clock, for determinism) rather than proving the optimum (§7.3).
- **Blocked vs. barred** — black-square grid vs. bar-delimited grid; barred is a separate engine (out of scope for now).
- **Stock grid** — a pre-validated, bundled legal grid template (§8.3).
- **LOCKED / PARTIAL / DEFERRED** — implementation-readiness tags (see "How to read this document").
