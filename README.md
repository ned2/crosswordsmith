crosswordsmith
===============================================================================

A CLI-first crossword **layout, validation, and fill** toolkit in SWI-Prolog. It
covers the setter's grid workflow end to end — arrange a closed set of words into
a layout, validate a grid against house-style rules, generate blank grids, fill a
blocked grid from a dictionary, and export to standard interchange formats — emitting deterministic,
diffable output throughout. It feeds clue-writing tools; it is not one (no
auto-cluing). The full product vision and acceptance criteria live in
[`docs/design-spec.md`](docs/design-spec.md).

Everything is **deterministic by default**: identical input and flags always
produce byte-identical output — no fresh randomness. (`arrange`,
`grids` and `fill` take opt-in `--seed N` / `--shuffle` flags for a reproducible or fresh
pseudo-random result; neither ever touches the default deterministic path —
see below.) One CLI, one verb per capability:

- **`arrange`** — lay out *these specific* words into an interlocking,
  crossword-shaped layout (*Flavour A* — a closed word set, aesthetic interlock).
  It places words so each crosses an already-placed word and never sits flush
  against another, maximising a capped interlock objective over an N×N grid.
- **`lint`** — validate a layout against a profile (`toc`, `blocked-uk`,
  `american`, `barred-ximenean`): PASS / WARN / FAIL per rule, per word.
- **`fill`** — take a legal blocked grid and fill every slot from a dictionary,
  your own words pinned as seeds (*Flavour B* — grid-first, open-dictionary).
- **`grids`** — generate blank blocked grids, score them against a rubric you
  supply, and return the best ones that are not too alike, ready for `fill`.
- **`export`** — convert a layout to ipuz v2 or Exolve (onward to `.puz`/`.jpz`/
  PDF via off-the-shelf [kotwords](https://github.com/jpd236/kotwords)).

Four of the verbs are glued together by one **canonical layout JSON**: `arrange`
and `fill` emit it, `lint` and `export` consume it, and it round-trips back in
as a seed/fragment. A small bundled **stock-grid library** (`grids/`) of
lint-validated blocked templates feeds `lint` and `fill`. The core is portable
Prolog; the clue-input and JSON paths use SWI-specific features (see
Requirements).

The implementation lives under `prolog/crosswordsmith/`, driven by the
`crosswordsmith` CLI.

The Python `xword` companion views, converts, renders, prints, describes, and
semantically compares native/ipuz/Exolve/`.xd` layouts and read-only binary
`.puz` inputs; see
[`docs/xword-spec.md`](docs/xword-spec.md). The same engine also runs
**client-side in the browser** (SWI-Prolog compiled
to WASM, in a Web Worker) behind a typed JS SDK — every verb but `grids` (`arrange`,
`lint`, `fill`, and `export`), value-locked against the CLI's output. See
[`wasm/README.md`](wasm/README.md). The measured plan to reduce its browser
payload and startup cost is
[`docs/plans/wasm-payload-performance.md`](docs/plans/wasm-payload-performance.md).

Words — and optional per-word metadata (a clue, a link, anything) — are supplied
to `arrange` as a JSON file or a Prolog `clues/1` fixture. The bundled
`fixtures/bundled_17_clues.pl` attaches a URL to each word (it was originally for
embedding in a web page, where the clues/solved words are links).


## Requirements

[SWI-Prolog](https://www.swi-prolog.org/) 11.x. The solver core is plain
Prolog, but the input and output paths are SWI-specific: clue metadata and
the JSON output both use SWI dicts and `library(http/json)`, so porting to
another Prolog would mean replacing those. It is developed and tested against
the SWI development release currently on `PATH` as `swipl` (11.1.2 at the time
of writing). The CLI goldens under `tests/golden/` are byte comparisons, so they
also lock `json_write_dict`'s whitespace: SWI 10.1.x indents nested arrays
differently and fails the golden check on otherwise identical output. The
browser build pins its own SWI commit separately (`wasm/build/pins.sh`), and
its parity checks compare parsed JSON, so that whitespace doesn't affect them.


## Usage

`crosswordsmith` is an executable SWI-Prolog script (note the `#!/usr/bin/env
swipl` shebang, so it follows your `PATH`). A bare invocation prints usage and
exits non-zero; every capability is a verb. If you do not have execute permission
set, run it as `swipl crosswordsmith <args…>`.

The script loads the source on every run, which takes most of the time of a small
request. `make cli` builds the same program into one precompiled file,
`bin/crosswordsmith`, which cuts such a request from about 100 ms to about 35 ms:

    $ make cli
    $ bin/crosswordsmith arrange --input <file> [options]

The file is a SWI-Prolog saved state, for use on the machine that built it: it needs
the same `swipl`, and takes `fill`'s default word list from this checkout. Run
`make cli` again after changing the source or updating SWI-Prolog. It ignores
`--stack-limit`, so use the script when a `fill` needs a larger stack.

    $ ./crosswordsmith arrange --input <file> [options]

### `arrange` — lay out a closed set of words

    # Strict (place every word) on an exact 17x17 grid — the bundled set has a
    # 16-letter answer, so it needs a side of at least 17. Uncovered cells are
    # emitted as blocks. (--size is the default framing; --strict is the default.)
    $ ./crosswordsmith arrange --size 17 --input fixtures/bundled_17_clues.pl

    # --max-size instead builds up to NxN and crops to the tight enclosing
    # square, so the result auto-shrinks to fit the placed words.
    $ ./crosswordsmith arrange --max-size 17 \
        --input fixtures/bundled_17_clues.pl

    # Best-effort: place a maximal subset, cropped to a tight grid; the dropped
    # words are recorded in the output's diagnostics property.
    $ ./crosswordsmith arrange --best-effort --max-size 11 \
        --input fixtures/bundled_17_clues.pl

    # Seed from a partial layout (anchors): pin some words, let the engine
    # finish. The fragment's gridLength sets the size.
    $ ./crosswordsmith arrange --fragment fixtures/bundled_17_fragment.json \
        --input fixtures/bundled_17_clues.pl

    # The same pins in the thin hand-authorable form - a JSON list of
    # {answer, row, col, dir} (0-based start cell). No gridLength, so
    # --size/--max-size frames it (default 15). Identical output (AC-FRAG-4).
    $ ./crosswordsmith arrange --fragment fixtures/bundled_17_fragment_thin.json \
        --size 17 --input fixtures/bundled_17_clues.pl

    # Up to K meaningfully-distinct layouts, emitted as a JSON array.
    $ ./crosswordsmith arrange --candidates 3 --size 17 \
        --input fixtures/bundled_17_clues.pl

    # Count every feasible full placement (the old `--all`).
    $ ./crosswordsmith arrange --enumerate --size 17 \
        --input fixtures/bundled_17_clues.pl

    # Write to a file instead of stdout (composes with any form above; the file
    # is written only on success, so a failed run leaves no partial file).
    $ ./crosswordsmith arrange --size 17 --input <file> --out solution.json

**Options** (parsed with `library(optparse)`, so they compose in any order and
accept the `--flag=value` form):

| flag | meaning |
| --- | --- |
| `--input <file>` | **required** — the word/clue set (`.json` or `.pl`). |
| `--strict` | fail unless every word is placed (the **default**). |
| `--best-effort` | place a maximal subset; the dropped words are recorded in the output's `diagnostics` property. |
| `--size <N>` | exact grid side — an N×N grid, uncovered cells emitted as blocks (default `15`, a standard crossword side). Mutually exclusive with `--max-size`. |
| `--max-size <N>` | build up to N×N, then crop to the tight enclosing square (`≤ N`). Mutually exclusive with `--size`. |
| `--fragment <file>` | seed from a partial-layout fragment (JSON), in either §6.6 form. **Canonical** (the emit format made partial): its `gridLength` sets `N`; `--size`/`--max-size` are then redundant, and an error if they disagree. **Thin** (hand-authorable): a top-level list of `{answer, row, col, dir}` entries (0-based start cell, `dir` = `across`/`down`); it carries no `gridLength`, so `--size`/`--max-size` frames it (default 15). Both produce identical results for the same pins (AC-FRAG-4). |
| `--candidates <K>` | emit up to `K` diverse layouts as a JSON array. Returns fewer than `K` (reported on stderr) when fewer ≥τ-distinct layouts exist. |
| `--enumerate` | count every feasible full placement instead of emitting a layout. |
| `--out <file>` | write output to `<file>` instead of stdout. |
| `--verbose` | report the success summary (grid, placed, dropped, reward, cap status) on stderr; by default a clean success is silent there — quality caveats live in the output's `diagnostics` property instead. Fewer-than-K-candidates warnings and failures print regardless. |
| `--help` / `-h` | print the arrange options. |

`--strict` and `--best-effort` are mutually exclusive; `--enumerate` does not
combine with `--candidates`/`--fragment`, and `--candidates` does not combine
with `--fragment` (v1). The output is **deterministic**: identical input + flags
⇒ byte-identical JSON. `--strict` resolves to exactly one of — a full legal
layout (exit 0); a non-zero exit naming a genuinely unplaceable word; or a
non-zero *"not proven within budget"*. On any failure with `--out`, no partial
file is written.

> **Note on `--enumerate`:** it counts every different full placement on the
> grid, each once. The same arrangement in another position on the grid, or
> transposed, counts separately. The search is exhaustive, so use it on small
> clue sets.

### `lint` — validate a layout against a profile

`lint` consumes a **canonical layout** (exactly what `arrange` emits) and reports
**PASS / WARN / FAIL per rule, per word**, plus a summary verdict, under a named
profile. It is a validator — no engine — so it works on any canonical layout,
including hand-authored ones.

    # Validate a saved layout under the relaxed (advisory) default profile.
    $ ./crosswordsmith lint --profile toc layout.json

    # Pipe arrange straight into lint under a strict profile.
    $ ./crosswordsmith arrange --size 17 \
        --input fixtures/bundled_17_clues.pl --out layout.json
    $ ./crosswordsmith lint --profile blocked-uk layout.json

| flag | meaning |
| --- | --- |
| `--profile <name>` | **required** — `toc` (advisory-only), `blocked-uk`, `american`, or `barred-ximenean` (the Ximenean per-length unchecked-letter band). |
| `--allow-asymmetry` | symmetry never hard-FAILs (its deficit is downgraded to WARN). |
| `--out <file>` | write the report to `<file>` instead of stdout. |
| `--help` / `-h` | print the lint options. |

The report is deterministic JSON: a `verdict` (`PASS`/`WARN`/`FAIL`), a `summary`
count, grid-level results (`connectivity`, `symmetry`), and per-word `results`
(min length, checked fraction, longest unchecked run, double-unchecked ends,
odd/even balance — exactly the rule set the chosen profile defines). The report
is always emitted; the **exit code** is non-zero only when a FAIL-severity rule
trips under the chosen profile.

### `export` — convert a layout to a standard format

`export` transforms a canonical layout into a standard interchange format (it is
a transformation, not a new emitter):

    # ipuz v2 (JSON). From here, reach .puz/.jpz/PDF via off-the-shelf kotwords.
    $ ./crosswordsmith export --to ipuz   layout.json > puzzle.ipuz

    # Exolve plain text (git-diffable; round-trips to Exet).
    $ ./crosswordsmith export --to exolve layout.json > puzzle.exolve

| flag | meaning |
| --- | --- |
| `--to ipuz\|exolve` | **required** — the target format. |
| `--out <file>` | write to `<file>` instead of stdout. |
| `--help` / `-h` | print the export options. |

Enumerations are derived from the space, hyphen, apostrophe, and period
separators in each answer (e.g. `(5,5)`, `(4-5)`, `(3'1)`, `(2.2)`); clue text
rides through from each word's `meta.clue`. Nothing is invented — a word with no
clue exports an empty clue. (Spec-valid ingestion by a third party — kotwords
for ipuz, Exet for Exolve — is the intended consumer; that round-trip is a
manual verification step.)

### `grids` — generate and score blank grids

Makes legal blank blocked grids, scores each against a **rubric** (a JSON file of
hard rules and weighted features) and returns the best, skipping near-copies. No
words are involved.

    # The best 10 of 1,000 generated British 15x15 grids:
    $ ./crosswordsmith grids --rubric rubrics/cryptic-15.json --out grids.json

    # Save the best one on its own and fill it:
    $ jq '.grids[0]' grids.json > grid.json
    $ ./crosswordsmith fill --grid grid.json --dict UKACD18.txt

`rubrics/` has `cryptic-15`, `cryptic-13` and `american-15`. To set your own
taste, copy one and change it: every rule and scoring feature is listed in
[design-spec §8.3a](docs/design-spec.md), and each grid in the output shows the
points it got for each term. The output format is
[json-output-spec §6.7](docs/json-output-spec.md).

| flag | meaning |
| --- | --- |
| `--rubric <file>` | **required** — size, hard rules, scoring terms and variety. |
| `--count <K>` | how many grids to return (default `10`). |
| `--pool <M>` | how many legal grids to generate and score first (default `1000`). A bigger pool takes longer and gives better grids. |
| `--budget <N>` | inference budget for the search (default 3,000,000,000). If it ends first, the grids found so far are used. |
| `--seed <N>` / `--shuffle` | a different set, reproducible or fresh; the output records the seed (default `1`). Mutually exclusive. |
| `--verbose` | report the success summary on stderr. |
| `--out <file>` | write to a file instead of stdout. |

If fewer than `--count` grids turn up, you get those, with the reason on stderr.
If there are none, the exit code is 1 and nothing is written.


### `fill` — grid-first auto-fill

`fill` takes a **legal blocked grid** (a stock-grid mask under `grids/`, or your
own) and fills every slot with a dictionary word so that crossings agree, with
your own words pinned as **seeds**. Output is a canonical layout, so it composes
with `lint`/`export`.

    # Scored fill out of the box: the bundled Collaborative Word List
    # clean-floor derivative (dicts/cwl50.dict, MIT — see dicts/README.md)
    # on the bundled American-style 11x11. High-score-first, ~6s.
    $ ./crosswordsmith fill --grid grids/amer11.json --dict dicts/cwl50.dict

    # UK-style grids want a UK lexicon (the bundled CWL is American-style
    # and does not fill the blocked_* stock grids): supply your own, e.g.
    # UKACD18 (redistributable freeware).
    $ ./crosswordsmith fill --grid grids/blocked_13a.json --dict UKACD18.txt

    # Pin some answers (a §6.6 fragment, canonical or thin form) and fill
    # around them. A thin seed file is just [{"answer": "COW", "row": 0,
    # "col": 0, "dir": "across"}, ...], framed by the grid itself.
    $ ./crosswordsmith fill --grid grids/blocked_13a.json --seeds seeds.json \
        --dict UKACD18.txt

    # Scored fill: point --dict at a word;score list (e.g. Spread the
    # Wordlist - CC BY-NC-SA, download it yourself; it is never bundled).
    # Candidates are tried high-score-first; --min-score 50 is the usual
    # "clean" floor for 0-100-scale lists.
    $ ./crosswordsmith fill --grid grids/blocked_13a.json \
        --dict spread-the-wordlist.txt --min-score 50 --report-json quality.json

| flag | meaning |
| --- | --- |
| `--grid <file>` | **required** — the grid template (a `grids/` black-square mask). |
| `--seeds <file>` | seed words to pin (a fragment, §6.6, canonical or thin form — a thin `[{answer,row,col,dir}]` list is framed by the grid itself, no `gridLength` needed); filled around as hard pins. |
| `--dict <file>` | word list, one per line, **UTF-8** (default: a small bundled sample; for real fills pass `dicts/cwl50.dict` — the bundled scored lexicon, opt-in by design — or your own list, e.g. UKACD18). Words are normalized to A–Z: accented Latin letters fold to their base (café → CAFE, Straße → STRASSE), punctuation/digits are squeezed; a word with letters that cannot be folded (Cyrillic, Greek, …) is dropped, and the drop count is reported on stderr (unconditionally — pure-ASCII lists load in silence). A file containing `;` is read as a **scored** list (`word;score`, integer scores in the list's **own** units — no normalisation): candidates are tried score-descending (band order strict; the equal-score tail order is deterministic — lexicographic for multi-band lists, the engine's pinned shuffle when every word scores the same), unscored lines score 1, malformed lines are dropped + reported, and a duplicate word keeps its highest score. |
| `--min-score <N>` | hard-prune every candidate scoring below `N` (native units) *before* search; default `1` drops only score-0 blocklist entries, so unscored dictionaries are unaffected. `50` is the documented clean floor for 0–100-scale lists (STW/Broda). Pruning shrinks slot domains, so it can only *reduce* feasibility — a hard grid may lose its fill (reported as the ordinary no-fill outcome). Any nonzero prune count is reported on stderr. Text `--dict` path only (index artifacts carry no scores). |
| `--report-json <file>` | write the fill-quality report for the produced fill to `<file>` as one sorted-key JSON object: `{"belowThreshold":…,"mean":…,"min":…,"n":…,"threshold":50}` (threshold 50 = the clean-floor convention; entries absent from the dict score 0). The stdout layout is byte-unchanged; nothing is written when no fill is produced. Text `--dict` path only. |
| `--budget <N>` | override the search's inference budget (default 800,000,000). Deterministic: a budget change never alters a *produced* fill, only fill-vs-not-proven — an **escape hatch** for marginal grids (the default covers every bundled benchmark rung and the reference hard 13×13; [`benchmarks/fill_quality/`](benchmarks/fill_quality/README.md)). Composes with every other flag and both index modes. |
| `--seed <N>` | (N ≥ 0) a *reproducible alternative fill* of the same grid: every restart attempt picks among the top-3 candidates (weighted 4:2:1) on a PRNG stream seeded by `N`, and equal-score candidate order is seed-perturbed at load — the score-descending band order is untouched, so quality stays score-first. Variety with real per-seed variance (a seed can complete a marginal grid faster *or* exhaust the budget where the default completes). Equal-score bands use an O(n log n) order-statistic replay that preserves the historical draw sequence and exact permutation. Text `--dict` path only; mutually exclusive with `--shuffle`. |
| `--shuffle` | a *fresh* random alternative fill each run (same scope as `--seed`). Recoverable: `--verbose` prints `fill: shuffle seed N (reproduce with --seed N)` on stderr (the fill payload carries no diagnostics). Text `--dict` path only. |
| `--out <file>` | write to `<file>` instead of stdout. |
| `--verbose` | report the success summary (grid, filled slots) and the fill-quality line (`n/mean/min/below50`) on stderr; a clean success is silent there by default. Failures print regardless. |

Each white cell is a shared logical variable, so crossings are consistent by
construction. The search (design-spec §8.4c) keeps per-slot candidate sets as
bitmask domains over the pattern index, propagates crossing constraints to an
arc-consistency fixpoint after every placement, picks the next slot by
dom/wdeg conflict-weight learning, and restarts under a growing node cap —
and it is **deterministic**: the default path is a pure function of the
input (its diversification runs on pinned engine constants; no OS entropy,
byte-identical CLI and browser), while opt-in `--seed`/`--shuffle` swap in a
user-seeded stream for reproducible/fresh variety. When no complete fill
exists, `fill` reports the unfillable slot(s) and exits non-zero (it never emits
a partial grid). The `--dict` default is a tiny sample for the demo grids;
production fills pass a real lexicon explicitly — the bundled scored
`dicts/cwl50.dict` (Collaborative Word List clean-floor derivative, MIT,
provenance in [dicts/README.md](dicts/README.md)) or your own (UKACD18 —
redistributable freeware — for UK-style grids).


## Word/clue input (for `arrange`)

`arrange`'s `--input` is a word/clue set. The bundled example lives in
`fixtures/bundled_17_clues.pl`. Prolog fixture files define a single `clues/1`
term whose argument is a list of `[Answer, Metadata]` pairs:

    clues([
           ['OMEGA POINT',
            _{clue: 'Transcending entropy',
              link: 'http://en.wikipedia.org/wiki/Omega_Point'}],
           ['FLOW',
            _{clue: 'Autotelic activity',
              link: 'http://en.wikipedia.org/wiki/Flow_(psychology)'}],
           ...
          ]).

- **Answer** — the word. Spaces are allowed for multi-word answers; they
  are stripped before the letters are placed on the grid (so
  `'OMEGA POINT'` occupies a single 10-cell run). The answer keeps its
  spaces as a display label in the output.
- **Metadata** — an optional dict of arbitrary data carried through to the
  output verbatim. By convention it holds a `clue` and a `link`, but the
  solver never inspects it, so any keys are fine. The metadata element may
  be omitted entirely (just `['BIAS']`) or given as an empty dict
  (`['FLOW', _{}]`); either yields an empty `meta` object in the output.

Answers must be unique: the output associates metadata with each placed
word by its answer string, so a repeated answer is rejected up front.

To use your own words with the main CLI, pass either a JSON clue file or a
Prolog fixture file with `--input`.

### JSON clue file

For programmatic use you can supply the clue set as a JSON file instead,
without editing any Prolog:

    $ ./crosswordsmith arrange --size 17 --input puzzle.json

The file is a JSON object with a `clues` array; each entry mirrors an
output `words[]` object minus the solver-computed fields:

    {
      "clues": [
        { "answer": "OMEGA POINT",
          "meta": { "clue": "Transcending entropy",
                    "link": "http://en.wikipedia.org/wiki/Omega_Point" } },
        { "answer": "FLOW" },
        { "answer": "BIAS", "meta": {} }
      ]
    }

- **`answer`** — required string. Spaces are allowed and stripped before
  placement, exactly as in the bundled Prolog fixture.
- **`meta`** — optional object (default `{}`), copied verbatim to the
  output entry's `meta`. By convention `clue` and `link`, but any keys are
  fine; the solver never inspects it. Omitting `meta` and giving `{}` are
  equivalent.

The two sources are otherwise identical: JSON files and Prolog fixtures
produce the same internal word list as `clues/1`, so uniqueness checking,
solving, and output are unchanged. A missing file, malformed JSON, Prolog
fixture without `clues/1`, unsupported extension, or JSON schema violation
(no `clues` array, a non-string `answer`, a non-object `meta`) is reported
and the program exits non-zero. See
[`docs/json-input-spec.md`](docs/json-input-spec.md) for the full schema and
rationale; `tests/clues.json` is a worked example.


## How it works

### Modules

One shared substrate, two solver tops, with the Flavour-B tools as
transformations/validators over the canonical JSON:

The implementation lives under `prolog/crosswordsmith/`, one SWI-Prolog module
per file (`crosswordsmith_core`, `crosswordsmith_metrics`, ... — a
`crosswordsmith_` prefix because module names share a flat namespace) with
explicit export lists; the root `load.pl` loads it all (the CLI, tests, and
benchmarks go through it):

| file | role |
| --- | --- |
| `prolog/crosswordsmith/core.pl` | **shared substrate** — grid model, the free-canvas legality core, clue numbering, JSON emit + input loading. |
| `prolog/crosswordsmith/metrics.pl` | shared **metric predicates** (checked cells, unchecked runs, bbox) consumed by `arrange` as optimizer signals and by `lint` as validators. |
| `prolog/crosswordsmith/arrange.pl` | **Flavour A** — the layout engine's driver: construct + improve + rescore + emit, with fragment seeding, diverse candidates, and the greedy density constructor. |
| `prolog/crosswordsmith/layout_improve.pl` | **Flavour A** — improves a layout by re-placing a few words at a time, and places words it lacks. |
| `prolog/crosswordsmith/layout_proof.pl` | **Flavour A** — decides whether a list has a layout at all. |
| `prolog/crosswordsmith/layout_search.pl` | **Flavour A** — the search from a first word, behind `--best-effort`, `--enumerate` and the start of seeded requests. |
| `prolog/crosswordsmith/lint.pl` | **Flavour B** — the profile-driven grid validator (consumes the canonical layout, reuses the metric predicates). |
| `prolog/crosswordsmith/export.pl` | **Flavour B** — ipuz v2 / Exolve transforms of the canonical layout. |
| `prolog/crosswordsmith/stockgrid.pl` + `grids/` | **Flavour B** — the bundled stock-grid library: black-square masks, slots derived on load, each validated by `lint --profile blocked-uk`. |
| `prolog/crosswordsmith/gridgen.pl` + `rubrics/` | **Flavour B** — the scored blank-grid generator: random row-by-row search under 180° symmetry, scored by a rubric file (design-spec §8.3a). |
| `prolog/crosswordsmith/fill.pl` | **Flavour B** — grid-first auto-fill: each white cell a shared logical variable, MAC + dom/wdeg + restarts over bitmask domains (design-spec §8.4c), seeds pinned. |
| `load.pl` | loads the implementation in the known-good order; defines the `crosswordsmith` file-search alias. |
| `crosswordsmith` | the CLI: verb dispatch (`arrange`/`lint`/`export`/`grids`/`fill`). |

The rest of this section describes the shared substrate and the `arrange`
engine; the `lint`/`export`/`grids`/`fill` sections above describe their own behaviour.

### Data structures

The substrate uses two structures (see the comments at the top of
`prolog/crosswordsmith/core.pl`):

1. **The grid** — an association list (`library(assoc)`) keyed by cell
   number. Cells are numbered `1 .. grid_length²` in row-major order
   (left to right, top to bottom). Moving **across** is `+1` (along a
   row); moving **down** is `+grid_length` (down a column). Each value
   is initially the atom `empty`.

2. **Placed words** — a list, one entry per word already laid down. Each
   entry is a dict:

       word{answer:Answer, letters:Letters, cells:Cells, dir:Dir,
            len:Len, start:Start, num:ClueNum}

   where `letters` is the space-stripped character list, `cells` is the
   list of grid-cell numbers it occupies, `dir` is `across`/`down`,
   `len` is the length, `start` is the starting cell, and `num` (the clue
   number) is added at the end by `assign_clue_numbers/2`. The solver
   carries no clue text or link here — metadata is rejoined to each word by
   its answer string only at output time.

### The algorithm

`arrange --strict` builds a layout quickly, improves it, and falls back on an
exhaustive search only if words are still missing:

1. **Start.** The `--best-effort` constructor builds a layout around the longest
   word. It may leave words out.
2. **Quick check.** If it did, a list of up to 15 words gets a short search for
   any complete layout, or for a proof that there is none
   (`layout_proof.pl`). For longer lists only one test is made: do the words
   share enough letters to be connected at all?
3. **Improve** (`layout_improve.pl`). Each step takes out one word or two, and
   any that they held in place, and tries other ways to put them back. A better
   layout is kept, and so is an equally good one not seen before. After the
   first layout come those built around the other words. The number of steps is
   fixed: up to 100, fewer for short lists, and 900 more while no layout has
   every word.
4. **Search to the end.** If words are still missing, `layout_proof.pl` searches
   without a limit of its own. It finds a layout, which is then improved, or
   proves that there is none. Very long lists skip this step (above 20,000
   possible positions: 40 words on 25×25 have about 38,000).

Step 4 stops when the request's inference budget runs out. The answer is then
"not proven", as it is when the step was skipped. The other steps count their own work, so the same words give the
same layout everywhere, and by default nothing is random.

`layout_proof.pl` numbers every position each word could take, and holds sets of
positions as the bits of large integers. Every layout must use at least one
position from certain sets: one per word, one that connects each group of words
to the rest, and so on. The search always branches on the smallest of these
sets, and a set that has become empty ends the branch.

**The search from the first word** (`layout_search.pl`) was the default before. It
still serves `--best-effort` and `--enumerate`, and finds the layouts that
`--seed` and `--shuffle` start from:

1. The first word goes across in the middle of an oversized canvas. Only the
   words' *relative* positions matter, so the search never chooses a start
   cell. It only keeps the layout's bounding box within N×N, and moves the
   finished layout to the top-left of the grid.
2. For each unplaced word, count the legal positions it still has (up to two).
   The word with the fewest goes next. A word with none ends the branch.
3. Each candidate position crosses a word already placed and must pass the
   layout rules, checked by `assign_word/9`:
   - each cell must either already hold the *same* letter (a legal
     crossing) or be empty; and
   - an empty cell's perpendicular neighbours must be free
     (`adj_is_free/4`), plus the cells just before the start and just
     after the end must be empty (`check_prev_cell/4`,
     `check_next_cell/4`). Together these stop words being laid flush
     alongside one another — only genuine crossings are allowed.
4. Once a position has been fully explored it is banned for the rest of that
   branch, so no layout is visited twice.

A search that finishes without a layout proves there isn't one. Because an
unlucky first word can make this search very slow, `--best-effort` runs short
searches from several first words before a full one, scores up to four of the
layouts found and emits the best. All of this shares one inference budget too.

The layout rules live in the shared **legality core**
(`prolog/crosswordsmith/core.pl`). The older `assign_words/8` driver there,
which starts from a named grid corner, remains only for the strategy research
matrix.

For variety, two opt-in flags start from a different layout and improve it. Short
searches from up to eight first words, in random order and with equally
constrained words in random order, stop at the first layout they find. The steps
above then improve it, also in random order. If the searches find nothing, the
request goes on as the default does, from the greedy layouts of random first
words. Lists of fewer than ten words get half as many steps, because with more,
most seeds would end at the same few layouts. So a short list's seeded layout
often scores a little lower than the default one:

- **`arrange --seed N`** (N ≥ 0) — a *reproducible* pseudo-random layout: a
  given `N` always reproduces the same grid.
- **`arrange --shuffle`** — a *fresh* random layout on every run (seeded from
  OS entropy). It stays recoverable: `--verbose` prints the seed it drew
  (`arrange: shuffle seed 508756889 (reproduce with --seed 508756889)`), so a
  layout you like is never lost. Mutually exclusive with `--seed`.

Both live entirely on this opt-in path — with neither flag, no RNG is seeded or
consulted, so the deterministic default is byte-for-byte untouched. They apply
to the strict search (with or without `--fragment`) and are rejected with
`--best-effort`, `--candidates`, or `--enumerate`, which don't route through
that seam. (Use `--candidates K` for *deterministic* diverse layouts.)

### Finishing and output

Once all words are placed:

- `assign_clue_numbers/2` sorts the placed words by their start cell and
  assigns clue numbers in that order (cells that start both an across
  and a down word share a number).
- `emit_json/3` builds the grid and word list and writes the whole
  solution as a single JSON object via `json_write_dict/2` — to standard
  output, or to the named file when `--out <file>` is given.

The output is one JSON object with three top-level keys (`json_write_dict`
emits object keys in sorted order, so on the wire they appear as `grid`,
`gridLength`, `words`):

    {
      "gridLength": 17,
      "grid":  [ ...gridLength rows... ],
      "words": [ ...one entry per placed word... ]
    }

- **`grid`** — a dense `grid_length` × `grid_length` array, row-major and
  0-indexed `[row, col]`. Each entry is either `null` (an empty cell) or a
  cell object `{"letter", "number", "across", "down"}`:

  - `letter` — the cell's letter;
  - `number` — the corner-label clue number, or `null` unless a word
    starts in this cell (across and down words starting together share it);
  - `across` / `down` — the clue numbers of the across/down words passing
    through the cell, or `null` for none. A crossing cell carries both, so
    both words (and both links) stay reachable; the consumer decides which
    to follow.

- **`words`** — one object per placed word: `number`, `direction`
  (`"across"`/`"down"`), `answer` (space/hyphen/apostrophe/period separators
  preserved), `cells` (the ordered `[row, col]` pairs it occupies), and `meta`
  (the verbatim metadata dict from the input clue set, `{}` if none). To follow
  a link from a cell, match the cell's `across`/`down` number **and** direction
  against `words`.

- **`diagnostics`** *(optional; `arrange` output only)* — quality caveats
  about how the layout was produced, under a per-producer key:
  `diagnostics.arrange` carries `capInert` (no placed word reached its
  checking target — the quality objective degenerated to plain
  total-crossings; tune with `--check-target`), `dropped` (best-effort's
  unplaced answers, `[]` when everything placed), and `reward` (the engine's
  objective value). Arrange output is best-effort by nature, so these ride
  the payload rather than stderr; consumers may ignore the property entirely.

If no layout exists for the requested `grid_length`, the program produces
no output and exits non-zero (and with `--out`, no file is written).

The full schema and design rationale live in
[`docs/json-output-spec.md`](docs/json-output-spec.md).


## Implementation notes / limitations

- **Grid size is not inferred.** You pass `--size N` (an exact N×N grid) or
  `--max-size N` (a ceiling, cropped to fit). Too small for the words and `--strict` reports the
  failure and exits non-zero rather than silently mangling the layout; under
  `--best-effort` the unplaceable words are dropped and recorded in the
  output's `diagnostics`.
- **Best found, not proven-optimal.** `arrange` constructs a layout and improves
  it for a limited number of steps; it does not prove the optimum (the
  search superstructure was descoped after measurement — see
  [`docs/arrange-implementation-plan.md`](docs/arrange-implementation-plan.md)).
- **`--enumerate` is expensive.** It visits every layout, and their number grows
  very quickly with the number of words.
- **`fill`'s default dictionary is a tiny sample** (enough for the demo
  grids — the default deliberately never changed, design-spec §10 DP-9);
  production fills pass a lexicon explicitly. A **scored list is bundled**:
  `dicts/cwl50.dict`, the MIT Collaborative Word List clean-floor derivative
  (252,200 `word;score` entries ≥ 50, snapshot pinned + regenerable —
  [dicts/README.md](dicts/README.md)). Caveats, documented not hidden: CWL
  is American-style (it does not fill the UK `blocked_*` stock grids — pair
  it with `grids/amer11.json`; UK fills want your own UKACD18) and its
  upstream data has been frozen since 2023-02. Lists much beyond the
  bundled size hit measured engine capacity: the full 567k-entry CWL
  exceeds SWI's default 1GB stack at dict load, and its ≥30 band (437k)
  can exceed it in search on full-length-slot grids. Since DP-10
  (design-spec §8.4 AC-FILL-15) both report as an ordinary one-line
  failure naming the limit and the remedies — shrink/`--min-score`, or
  relaunch as `swipl --stack-limit=4g ./crosswordsmith …` — instead of a
  raw stack dump. Those two bounds were measured before DP-11, which made
  loading need far less memory, and have not been re-measured
  ([`benchmarks/fill_quality/`](benchmarks/fill_quality/README.md)). A fill
  loads only the words that match its grid's slot lengths, so a grid with
  few distinct lengths can take a longer list. In the browser the limit is
  256 MB; see [wasm/README.md](wasm/README.md).
- **`fill` quality needs a scored dictionary.** With a plain (unscored)
  list the search places any *legal* word — it can pick obscure/junk
  entries a scored filler would reject (measured: it fills a small open
  grid with `AAAAA` where a scored filler yields real words). A scored `--dict` + `--min-score`
  (design-spec §8.4a) closes that quality gap — the bundled
  `dicts/cwl50.dict` needs no flag at all (its ≥ 50 floor is baked in),
  and on it the §8.4c engine *beats* `ingrid_core` on every completable
  benchmark mask (means 78–83 vs 77–79). Stricter floors: `--min-score
  75`/`90`. Other scored sources stay user-supplied: Spread the Wordlist
  (CC BY-NC-SA, never bundled), etc. The once-documented
  completion gap against the closest competitor is **closed**: the §8.4c
  search core (MAC propagation + dom/wdeg + diversified restarts, adopted
  at design-spec §10 DP-8) fills the reference blocked 13×13 that used to
  budget-exhaust — `--min-score 30` in ~2½ min and `--min-score 1` in ~20s
  under the default budget, at a mean fill score *above* `ingrid_core`'s on
  the same row (45.0 vs 44.4, score-first order intact; measured with a
  user-supplied Spread the Wordlist — the row is not completable from the
  bundled CWL, whose loadable floors are too high for it). Two honest edges
  remain: a `--min-score` prune shrinks slot domains, so high thresholds
  still make hard grids *less* fillable, never faster; and the two
  hardest benchmark grids (`blocked_13b`/`blocked_15a`) stay out of reach —
  they defeat `ingrid_core` too, and completion there was never promised.
  Both axes are quantified in
  [`benchmarks/fill_quality/`](benchmarks/fill_quality/README.md).
- **`export`'s third-party round-trip is a manual step.** The output is
  spec-valid ipuz v2 / Exolve by construction, but actual ingestion by kotwords
  (ipuz) or Exet (Exolve) is verified by hand, not in CI.
- **The stock-grid library is a curated starter set.** A handful of
  lint-validated blocked grids under `grids/`. Use the `grids` verb to make more.
- **`grids` does not look at words.** It does not check that a grid can be filled
  or match your words to grids. British grids come only from the usual
  alternating pattern, and American ones are slow (about 25 s for the default
  pool at 15×15, minutes at 21×21).
- **No barred bar/edge model.** The `barred-ximenean` lint profile applies the
  Ximenean per-length checking math to a canonical (blocked-shaped) layout's
  words; a dedicated barred-grid representation is out of scope.


## Development

Run the full regression suite with:

    $ make test

The Python conversion companion under `xword/` has its own suite, not run by
`make test`:

    $ make test-xword

Its read-only analysis verbs accept every supported format:

    $ cd xword
    $ uv run xword stats --json ../layout.json
    $ uv run xword diff ../layout.json ../puzzle.ipuz

The data plane reads native JSON, ipuz, Exolve, `.xd`, and binary `.puz`;
`.xd` is writable interchange, while `.puz` is deliberately read-only (use
kotwords for binary writes). `.puz` support is an optional exact-pinned extra:

    $ cd xword
    $ uv sync --extra puz
    $ uv run xword convert --to native puzzle.puz > layout.json
    $ uv run xword convert --to xd layout.json > puzzle.xd

Physical-page PDF composition is a separate, Linux x86-64-only optional extra.
On Ubuntu 24.04, install its native text stack and then enable `xword[print]`:

    $ sudo apt-get install libpango-1.0-0 libpangoft2-1.0-0 \
        libharfbuzz0b libharfbuzz-subset0 fontconfig
    $ cd xword
    $ uv sync --extra print
    $ uv run xword print puzzle.ipuz --out worksheet.pdf
    $ uv run xword print puzzle.ipuz --paper letter --orientation landscape \
        --section worksheet --section answer-key --out pack.pdf

`print` defaults to A4 portrait, a 12 mm margin, and one blank worksheet;
ordinary solution letters are removed but source-marked prefilled letters are
retained. An answer-key section requires a fully solved board. Printing a
`.puz` input needs both optional extras (`uv sync --extra print --extra puz`).
The backend is exact-pinned at WeasyPrint 69.0 and uses the bundled DejaVu Sans
2.37 font; it composes PDF bytes only and never discovers or controls printers.
macOS, Windows, and non-x86-64 architectures are not enabled in Phase 4.

`diff` exits 0 when semantically equal, 1 after reporting differences, and 2 on
an operational input/read/parse/write failure. `stats` is descriptive only;
engine quality policy stays in `crosswordsmith lint`.

`make xword-parity` byte-diffs the engine's ipuz/exolve exports against
xword's over one layout (best-effort parity — see `docs/xword-spec.md` §14).

The permanent measurement tooling covers strict arrange, greedy arrange, fill,
strategy research, and fill quality. The three product runners share
`benchmarks/bench_core.pl` (warmup, iterate, summarize; one median definition).
Wall time and RSS are machine-specific and reporting-only. Inference counts are
SWI-version-locked regression signals: compare a row only with a baseline
recorded by the same SWI-Prolog version. They also depend on the `optimise`
flag, which `load.pl` and `wasm/client/solve_browser.pl` set for every module:
it compiles arithmetic in line, which then costs no inferences. The search
budgets are counted in inferences too, so both files must use the same setting,
or the CLI and the browser would give up at different points. Native/WASM inference parity is a
separate empirical gate, not an assumption made by the ratchets.

The persisted `swi_prolog` partition is the semantic `Major.Minor.Patch` value.
When using a development build that shares that value with other commits,
matching `version_git` is an operator precondition; the current baseline runtime
is `11.1.2` (the V11.1.2 release tag, migrated on 2026-12-19 from
`11.1.1-133-g2ecdb58d4`, which replaced `11.1.0-31-g6429d4aca` on 2026-12-13 and
`10.1.10-17-gaa6289399` on 2026-11-28; each time all three baselines were
re-recorded together. 11.1.0 cut strict and greedy arrange counts about 8–10%;
11.1.1 raised them about 6–11%, back to within ~1% of 10.1.10, through upstream's
member/2 rewrite (SWI-Prolog/swipl-devel#1660). 11.1.2 fixes most of that: strict
arrange counts are now 3–5% above 11.1.0's, and fill search counts fell 0.3–4.5%.
See [docs/research/swi-member-1660.md](docs/research/swi-member-1660.md)).
A future full-build metadata migration must update
all three accepted baselines and history schemas together, rather than silently
relabeling them during an unrelated cleanup.

The supported product-ladder operations are:

| operation | strict arrange | greedy arrange | fill |
|---|---|---|---|
| measure core | `make bench` | `make bench-greedy` | `make bench-fill` |
| include heavy rows | `make bench BENCH_ARGS=--heavy` | `make bench-greedy BENCH_ARGS=--heavy` | `make bench-fill BENCH_ARGS=--heavy` |
| tolerance ratchet | `make bench-check BENCH_ARGS=--heavy` | `make bench-greedy-check BENCH_ARGS=--heavy` | `make bench-fill-check BENCH_ARGS=--heavy` |
| exact refactor gate | `make bench-exact` | `make bench-greedy-exact` | `make bench-fill-exact` |
| full adjudication | `make bench-arrange-verify BENCH_ARGS=--heavy` | `make bench-greedy-verify BENCH_ARGS=--heavy` | `make bench-fill-verify BENCH_ARGS=--heavy` |
| accept a checked improvement | `make bench-arrange-promote BENCH_ARGS=--heavy` | `make bench-greedy-promote BENCH_ARGS=--heavy` | `make bench-fill-promote BENCH_ARGS=--heavy` |
| render history | `make bench-history` | `make bench-greedy-history` | `make bench-fill-history` |

**Strict arrange benchmark** — how long `arrange --strict` takes a user, for the
workloads in `benchmarks/workloads.pl`: a synthetic mesh **cost ladder** (the
hill-climbing instrument, 9×9/15×15/21×21) plus **real-word realism anchors** at
the blocked daily sizes 13/15 (`fixtures/real_*`, ENABLE dictionary words planted
on a legal witness layout by `benchmarks/gen_real_fixture.py`):

    $ make bench

For each workload it reports three layers over the same word set: `cmd_wall`
(end-to-end `crosswordsmith arrange` process latency), `search` (the in-process
strict search alone), and `rest` (the CLI-wrapper overhead
between them, `cmd_wall - search`). Core workloads run by default; the heavy
tail — the hard ladder rungs (subsecond to a few seconds each) plus one
budget-saturating **latency probe**
(`toc_demo` at 14×14, ~30–45 s per layer; its inference count pins to the
budget constant, so it is reported latency-only and never gates) — is opt-in:

    $ make bench BENCH_ARGS=--heavy
    $ make bench BENCH_FORMAT=csv BENCH_ARGS="--fixture real"

`rss` is the whole-process peak footprint, not a search-memory metric. Note that
`arrange` latency is bimodal: most inputs take ~0.1-1 s, but a word list that is
very tight for its grid can use the whole inference budget (~35 s) and end as
"not proven" — the latency probe exists to keep that cliff visible.

The tracked metric is **search inferences**. `benchmarks/baseline.json` records
the SWI-Prolog version and each rung as a **ratchet**: on the same SWI version,
`make bench-check` fails on a rise past tolerance and a drop is a win you accept
with `make bench-record` (which also appends the run to the
`benchmarks/history.jsonl` trend ledger; `make bench-history` renders it).
Across SWI versions, all classifications are informational and promotion is
refused. Use `make bench-record` only for an explicit runtime-baseline migration.
That migration must measure every core and heavy row under its recorded workload
protocol. Check, exact, record, promote, and history-log paths reject protocol
drift; persistence also rejects `--warmup` and `--iterations` overrides, including
for first-seen rows.
`make bench-arrange-verify` runs the native tests, diagnostics-bearing ladder
identity, and ratchet in one fail-fast flow. `make bench-arrange-promote` checks
and records one measurement (rather than rerunning an accepted result), then
read-verifies every persisted measured rung; add `BENCH_ARGS=--heavy` to either
target for the complete core+heavy selection.

For a pure refactor, `make bench-exact` requires every core and heavy gated
inference count to equal the same-SWI baseline exactly; both increases and
decreases fail.

**Greedy arrange benchmark** — the permanent best-effort/candidates workloads in
`benchmarks/greedy_workloads.pl`. It reports construction, sweep, postprocess,
and command layers; the three inference layers gate independently, with sweep
as the primary metric. Its semantic identity covers the complete raw pool and
selected output.

`make bench-greedy-identity` runs the semantic identity check alone; the full
adjudication command in the table includes it.

**Fill benchmark** — the permanent grid/dictionary workloads in
`benchmarks/fill_workloads.pl`. It separates end-to-end command, dictionary
load, grid derivation, and search. `search_inf` and `load_inf` are both ratchet
metrics; grid inferences, wall time, and RSS are informational.

The fill adjudication command includes both raw CLI and saved-index artifact
identity before applying the ratchet.

The independent fill-quality checks are separate from the performance ladder.
Their no-data unit layer is `make bench-fill-quality-test`; the standing hard-row
AC-FILL-12 gate needs the exact external STW snapshot documented in
[`benchmarks/fill_quality/`](benchmarks/fill_quality/README.md):

    $ make bench-fill-quality-check STW=/path/to/spread-the-wordlist.txt

**Strategy matrix** — algorithm research (comparing the solver strategies, not a
shipped path). One CSV row per (strategy, fixture) over `benchmarks/fixtures.pl`,
each on its manifest grid:

    $ make bench-matrix
    $ make bench-matrix BENCH_STRATEGIES="baseline mrv_capped"

The matrix measures the single-corner search directly, so its per-fixture numbers
are not comparable with the product command, which uses other engines (see
[The algorithm](#the-algorithm)).
The companion start-position sweep runs every named start for its retained
strategy subset:

    $ swipl -q benchmarks/start_sensitivity.pl

The synthetic fixtures it drives:

| fixture | words | grid |
| --- | ---: | ---: |
| `fixtures/benchmark_08_words.pl` | 8 | 13 |
| `fixtures/benchmark_14_words.pl` | 14 | 17 |
| `fixtures/benchmark_16_dense_words.pl` | 16 | 17 |
| `fixtures/benchmark_20_words.pl` | 20 | 37 |
| `fixtures/benchmark_26_words.pl` | 26 | 49 |
