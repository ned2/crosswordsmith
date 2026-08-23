# Spec: `xword` — a terminal viewer & format multitool for crossword layouts

Status: **implemented through Phase 4** — Phases 0–4 are done; later platform
enablement and a possible interactive TUI remain deferred/unspecified, see
[`xword-status.md`](xword-status.md).
This file is the single source of truth; it absorbed the original standalone
decision record (2026-07-03).

`xword` is a standalone **Python** tool, a downstream consumer of the
crosswordsmith engine — **not** part of the engine's four-verb design-spec. The
Prolog core stays pure and dependency-light; `xword` is a separate toolchain.

## Background & rationale — why this tool, this shape

Origin (2026-07-03): we wanted to *see* the boards `crosswordsmith arrange` (and
the other verbs) produce, and weighed keeping rendering in Prolog against
building a separate tool on the pipe. The analysis that fixed this design:

- **Rendering is not the hard part.** All three formats carry the grid as a
  near-render-ready structure — native `grid[][]` (`null` = block, else
  `{letter, number, across, down}`) *is* the board; Exolve is a letter/`.` text
  grid; ipuz is `puzzle[][]` + `solution[][]`. A box-drawn grid is ~50–80 lines
  against any of them. The real decision axes are **static-vs-interactive**,
  **distribution**, and **where this sits relative to the pure-Prolog core**.
- **"Render the board" hides two tools** — a static pipe filter (`… | xword`)
  and an interactive TUI, which *takes over* the terminal and cannot sit in a
  pipe. They pull opposite ways, so they stay **distinct**: the Rich-based
  static filter is implemented, while a Textual TUI remains a possible future
  application over the same `Board`.
- **Leaving Prolog is right — not because Prolog can't render** (it can; it's
  `format/2`) but for (a) **architectural cleanliness** — the engine "feeds
  tools; it is not one," so a viewer is a downstream consumer and presentation
  stays out of the deterministic core; (b) a **format-agnostic** viewer
  shouldn't be re-implemented in Prolog; (c) the Rich/Textual ecosystem, which
  Prolog lacks.
- **Python over Go/Rust** matches the maintainer's preference and supports a
  shared Rich/Textual rendering lineage should that future application be
  commissioned.
  Distribution — Python's weak spot vs a single binary — is handled by shipping
  a package run via `uv`/`uvx`/`pipx` (§12); a Go rewrite is revisited only if
  we ever distribute to non-Python users, not before.

## 1. Problem statement

The engine emits deterministic layout data (native canonical JSON) and can
transform it to interchange formats (ipuz, Exolve via its `export` verb), but
there is **no way to *see* a layout** short of reading JSON, and no way to move
*between* the interchange formats or into visual artefacts. A setter wants to
preview "how this looks in print," convert a layout to whatever a downstream
tool eats, and produce a shareable image — none of which belongs inside a
deterministic Prolog engine whose job is to *feed* tools, not *be* one.

`xword` is that tool: pipe a layout in, and view it, convert it, render it,
inspect its descriptive structure, compare it semantically with another
layout, or compose it as a physical-page PDF.

## 2. Goals

- **G1.** **View** any supported layout in the terminal, emulating the printed
  puzzle — grid + Across/Down clue lists — with a solved and a blank mode.
- **G2.** **Convert** between supported data formats in any direction
  (*any → any*), preserving semantics and staying git-diffable.
- **G3.** **Render** a layout to a visual artefact (SVG master; HTML; PNG/PDF
  derived from the SVG behind an optional dependency).
- **G4.** Be a **good Unix citizen**: read stdin, write stdout, compose in
  pipes, honour TTY detection and `NO_COLOR`, `--out` to a file.
- **G5.** **Grow cheaply**: one normalised model so a new input format is one
  parser, a new data format one serializer, a new visual target one renderer.
- **G6.** Preserve a clean path to a possible interactive **`xword tui`**
  application over the *same* model — no second parse/layout path.
- **G7.** Report deterministic, descriptive **statistics** over any supported
  blocked-layout input without duplicating the engine's lint or quality policy.
- **G8.** Compare two supported inputs by normalised puzzle **semantics**, not
  source bytes, so format conversions can be checked directly.
- **G9.** Compose a polished, deterministic, physical-page **PDF worksheet**
  (and optional answer key) without changing the bounded `render --to pdf`
  artefact path.

## 3. Non-goals

- Not a clue-writing tool, and not a solver or setter (consistent with the
  engine's boundary).
- Does **not** modify the Prolog engine or its output formats.
- Adds **no** dependency to the Prolog core.
- Does not read PDF/`.jpz` or write `.puz`/`.jpz`; read-only `.puz` is D13/§9,
  and binary crossword interchange writes remain an offload to kotwords. Phase
  4 adds PDF *composition* as an output only (D15, §6.6).
- Does not assign quality scores, lint verdicts, or dictionary-based fill
  scores. `stats` is descriptive; policy remains in the engine.

## 4. Decisions taken

- **D1. Six verbs: `view`, `convert`, `render`, `stats`, `diff`, `print`.**
  Deliberately avoids the
  engine's `export` (which means *data* export). `view` presents to the
  terminal; `render` presents to a visual file; `convert` is data interchange;
  `stats` describes one normalised board; `diff` compares two.
  `view` and `render` are the **same operation, different backend** (§5.2).
  `print` is different: it composes physical pages and may paginate clues.
- **D2. One `Board` model is the spine.** Every command is
  `parse → Board → {serialize | present | analyse | compose}`. Data plane =
  `convert`; presentation plane = `view`/`render`/(future Textual); analysis
  plane = `stats`/`diff`; document plane = `print`. See §5.
- **D3. `view` defaults to the *solved* grid**, with `--blank` for the empty
  reader's view. (A setter most often wants to see the fill; the blank preview
  is a toggle, not the default.)
- **D4. SVG is the master visual format.** HTML is a separate semantic page;
  **PNG and PDF are conversions *of the SVG***, gated behind an optional
  `xword[raster]` extra — one geometry/layout implementation feeds terminal,
  HTML, SVG, and thence PNG/PDF.
- **D5. v1 input/output formats: native canonical JSON, ipuz v2, Exolve.**
  `.puz` and friends are deferred (§9). *(Amended 2026-08-22: `.puz` read and
  `.xd` interchange are now spec'd — D13/D14, §9.)*
- **D6. Deterministic output everywhere.** No timestamps, no random ids, stable
  key/element ordering — so `convert`/`render` output is git-diffable and
  golden-testable, mirroring the engine's contract.
- **D7. Strict on *structure*, drop-and-warn on *metadata*.** Source properties
  split in two:
  - **Puzzle structure** (grid shape, blocks, bars, rebus, cell styling,
    numbering, letters, clues, enumeration) — **strict**: if the target cannot
    represent it, the conversion **fails**. Dropping it would yield a
    *different puzzle*.
  - **Metadata annotations** (native's per-word `link`, arbitrary `meta` keys) —
    **dropped** when the target has no home for them, with a **warning on
    stderr** (never stdout). Rationale: they don't change the puzzle, and
    blocking on them would make `convert` frustrating for a user who already
    knows the target can't hold them and accepts the loss.

  So there are no `--force`/`--best-effort` fidelity flags in v1, only a
  `-q/--quiet` to silence the drop warnings. The two former "deferred escape
  hatches" are now decided (D9): **uplifting native's model** is adopted on
  lossless-only terms (title/author landed P1+P2, styling landed P3,
  enumeration separators landed P4), while **best-effort *structural* conversion**
  (crop/flatten with warnings) is **rejected** — it would produce a different
  or invalid puzzle.
- **D8. CLI built with [`cyclopts`](https://github.com/BrianPugh/cyclopts).**
  Python-native subcommand dispatch for all six verbs with typed
  params, enum `--from`/`--to`, and per-verb help. Its idioms and the resulting
  app skeleton (package layout, `xword` console entry point, stdin-as-default,
  exit codes) are pinned down by spike **S1** before Phase 1 (§13,
  [`xword-spikes.md`](xword-spikes.md)).
- **D9. Native-schema uplift — additive-optional anchors + riders,
  lossless-only.** (Ratified 2026-07-07,
  [`plans/native-schema-uplift-plan.md`](plans/native-schema-uplift-plan.md).)
  The native schema is extended where the engine can *compute-or-carry*, every
  conversion stays lossless, and the lossy best-effort escape hatch (§10 (a)) is
  **rejected**, not deferred. **Landed:** optional top-level `title`/`author`
  (P1 engine + P2 xword), closed-subset cell styling (P3, 2026-08-22:
  per-cell `circle`/`color`, json-output-spec §6.6) and the `'`/`.`
  enumeration separators (P4, 2026-08-22 — the separator charset is now
  space/hyphen/apostrophe/period on both sides). Every addition is
  **additive-optional** — an absent field means today's semantics, old layouts
  stay valid, and nothing new is ever required; since neither the native payload
  nor json-output-spec carries a `version` field, additive-optional *is* the
  compatibility story. **Permanent fail-strict** (no uplift, no lossy fallback):
  rectangular grids and rebus cells — native's model is square-N×N single-letter,
  and flattening either yields a *different* or *invalid* puzzle (ipuz is the
  rectangular/rebus carrier). **Bars** stay **gated** on
  [`cryptic-layout-spec.md`](cryptic-layout-spec.md) landing.
- **D10. The analysis surface is exactly `stats` + `diff` (2026-07-19).**
  There is no `inspect` alias: `stats` accurately names a fixed descriptive
  report, while `inspect` suggests validation or arbitrary payload display.
  Both commands are read-only compositions over normalised `Board` values and
  never call engine quality policy.
- **D11. `stats` is descriptive, deterministic, and blocked-layout-only
  (2026-07-19).** It reports dimensions, block/light/fill/checking counts,
  entry and enumeration histograms, four-neighbour light-cell connectivity,
  and 180-degree block-pattern symmetry. Word lengths are cell counts, so a
  rebus occupies one cell. Checked, unchecked, and orphan mean membership in
  two, one, or zero derived entries. A board carrying bars fails clearly:
  current entry derivation is block-delimited, and silently reporting barred
  entry metrics would be false. Bar-aware derivation is separate future scope.
- **D12. `diff` compares normalised puzzle structure (2026-07-19).** It
  compares dimensions; block/light topology; letters (including rebus tokens),
  numbering, circles, bars, prefilled state, and residual cell style; entry
  geometry, clue, and effective enumeration; and title/author. Entries match by
  direction + cells, not list position. Missing and empty clues are equivalent,
  and an absent enumeration means the entry's cell-count enumeration. It
  excludes display `answer`, arbitrary word `meta`, top-level `diagnostics`,
  source formatting/order, and advisory source numbering. Exit 0 means equal,
  1 means differences found, and 2 means an operational failure (input,
  read/decode, parse, or output write).
- **D13. `.puz` is READ-only, via `pypuz` behind an optional extra
  (2026-08-22).** Inbound `.puz → Board` closes the one real ingestion gap —
  [`xword-dl`](https://github.com/thisisparker/xword-dl) emits `.puz`-only, so
  reads unlock `xword-dl → xword convert --to native` pipelines and give every
  verb the most-distributed real-world format. Library:
  [`pypuz`](https://github.com/crosswordnexus/pypuz) (MIT, actively released
  through 2026) over `puzpy` (the deeper `.puz`-specific round-trip pedigree) —
  only pypuz's read leg is used, its version is pinned, and gating spike
  **S8** must map real-world `.puz` files (plain, circled, rebus) before the
  parser locks (best-effort stop condition like S1–S6). Shipped lazy-import
  behind an **`xword[puz]`** extra mirroring `[raster]`; tests `importorskip`
  so the base suite runs without it; exactly one domain failure form (an
  `ImportError` anywhere in the optional dependency stack maps to the install
  hint; S8 found pypuz eagerly declares/imports lxml and Unidecode, but there is
  no separately mapped `OSError` form). **Read-only**: pypuz's own
  README marks its `.puz` write lossy, so the outbound `.puz` write boundary
  stands unchanged (kotwords handoff; never a hand-rolled CRC-16 writer) and
  there is deliberately no `--to puz` (§9.1).
- **D14. `.xd` is full interchange, hand-rolled stdlib-only (2026-08-22).**
  Both directions (`Board ⇄ xd`) over the v3.0 text format
  ([century-arcade/xd](https://github.com/century-arcade/xd)): all three
  existing parsers are in-repo pure Python, a plain-text format warrants no
  dependency, and owning the serializer is what makes D6 canonical emit
  possible (fixed section headers/key order/clue order, deterministic
  rebus-digit assignment — §9.2). The official `xdformat` package was
  considered and rejected on the same grounds. Scope guards: clue markup is
  stripped-with-warning on read, never emitted; per-clue `^Key:` metadata,
  the Notes section, and unknown metadata keys drop-and-warn (metadata class,
  D7); non-A/D clue groups and uniclues fail-strict (the Board is Across/Down
  only); Schrödinger/quantum rebus conventions are out of scope
  (unformalized extensions — STOP condition if they fight the Board model,
  per [`plans/xword-breadth-expansion.md`](plans/xword-breadth-expansion.md)).
  Provenance guard (INV-4): format/tooling are MIT-clean but the gxd corpus
  data is NOT cleared ([clue-data-models-2026](research/clue-data-models-2026.md))
  — fixtures self-made, never corpus-derived.
- **D15. `print` is deterministic PDF composition through exact-pinned
  WeasyPrint, initially on Linux x86-64 (2026-08-23).** G1 passed every backend,
  font, pagination, PDF-structure, determinism, and installation criterion on
  the Ubuntu host and a clean Ubuntu 24.04 LTS x86-64 environment
  ([research record](research/xword-print-design-2026.md#7-gating-spikes)). The
  command owns paper, margins, document sections, grid sizing, clue flow,
  bundled typography, and PDF metadata behind the `xword[print]` extra. It does
  **not** replace or alter `render --to pdf`: that remains SVG conversion under
  `xword[raster]`. Linux x86-64 is the only enabled and supported platform in
  Phase 4; macOS, Windows, other architectures, and broader distro
  certification require later verification and a deliberate spec amendment.

## 5. Architecture

```
                          ┌── serialize → native / ipuz / exolve / xd →  convert   (data plane)
  any input ── parse ───► │ Board │── analyse ────────────────────→  stats     (analysis plane)
  any §9 format           │       │
                          ├── present ──► terminal (Rich)          →  view      (presentation
                          │          ├──► svg / html / png / pdf   →  render     plane)
                          │          └──► interactive (Textual)    →  xword tui (possible future)
                          └── compose physical pages ─────────────→  print     (document plane)

  any input ── parse ───► Board ─┐
                                  ├── semantic comparison ────────→  diff      (analysis plane)
  any input ── parse ───► Board ─┘
```

### 5.1 The `Board` model

One normalised structure all four planes consume. It is the *union superset* of
what the supported formats carry, tolerant of missing pieces (a stock-grid
template has blocks and numbers but no letters or clues).

| Field | Meaning |
|---|---|
| `height`, `width` | grid dimensions. Native is square (`gridLength`); ipuz/Exolve may be rectangular, so the model carries both dims. |
| `grid[r][c]` | a **block** or a **cell** `{letter?, number?, across_num?, down_num?}`. Row-major, `[row,col]`, 0-indexed — matching the native `grid`. |
| `words[]` | `{number, direction, cells[], answer?, enumeration, clue?, meta?}`. |
| `meta` | puzzle-level: `title?`, `author?` — carried by every supported format (native as optional top-level anchors since the D9 uplift; ipuz/Exolve natively; `.xd` natively; `.puz` read-side, D13/D14). |

**Numbering is derivable, not required from input.** Standard crossword
numbering (scan row-major; a cell is numbered iff an across or down word starts
there) is computed by `xword` when a source omits it — so a bare block template
still renders correct labels.

**Enumeration** (`(5,5)`, `(4-5)`) is normalised from the source: derived from
the answer's separators (space/hyphen/apostrophe/period, P4) for native (as
the engine's `export` does), taken
from the field for ipuz, parsed from the clue for Exolve. "Invent nothing": a
word with no clue carries an empty clue, never a fabricated one.

The **Exolve parse-back rule** (S5) is normative, because Exolve embeds the
enumeration in the clue string (`… (5,5)`): the enumeration is the **last**
parenthesised group anchored at end-of-string whose interior is only the enum
alphabet — digits and the separators `, - . ' ` and space
(`\s*\(([0-9]+(?:[,\-. ']*[0-9]+)*)\)\s*$`); everything before it (rstripped) is
the clue. This keeps clue-internal parens intact (`Send (a letter) to HQ (4)` →
clue `Send (a letter) to HQ`, enum `(4)`). It is irreducibly ambiguous when the
clue text itself ends in a bare `(n)` (`Beethoven's Fifth (5)`, `See 12 (4)`);
the **disambiguator is the grid** — accept the enum only if its integer runs sum
to the word's cell count, else treat the parens as clue text. This reduces but
does not fully eliminate the ambiguity (`(10)` on a real 10-cell entry still
collides); on mismatch, derive the enum from the cell count.

**Cell-encoding gotchas for the parsers** (S4/S5): ipuz `block`/`empty` are
*declared* top-level fields with defaults `"#"`/`"0"` and must be **read, not
hardcoded** — the engine emits an **integer** `0` for `empty` where real-world
files use the string `"0"`; and a styled/labelled ipuz cell is an **object**
(`{cell, style}`), so a block test must special-case dicts. In Exolve, an
**unfilled light cell is `0`** (matters for `--blank`/stock-grid templates) and
**decorators are cell suffixes** (bars `|`/`_`, circle `@`, prefill `!`, rebus
via `exolve-option: rebus-cells`), so grid rows must be **tokenised**
(main-char + trailing decorator run), never column-indexed.

### 5.2 Planes

- **Data plane** — `parse(fmt) → Board` and `Board → serialize(fmt)`. `convert`
  is their composition.
- **Presentation plane** — `Board → present(renderer)`, where a renderer is
  terminal (Rich), svg, html, or (later) Textual. `view` = present→terminal;
  `render` = present→file. The **grid geometry and clue-list layout are
  computed once** and shared by all renderers; a renderer only decides how a
  cell/number/block/clue is *drawn* in its medium. The terminal renderer is a
  **pure `BoardGeom → Rich renderable`** function built from `Text`/`Segment`
  (not Rich `Table` — see S2); a future Textual grid widget could return the
  same renderable over the identical `BoardGeom`, so the seam (S7) is only
  interactivity (cursor/highlight = restyling cells in the same geometry) —
  validated low-risk, no separate spike needed. Such a TUI is a distinct
  application/command, not a persistent mode of the one-shot `view` filter.
- **Analysis plane** — pure `Board → report` (`stats`) and
  `Board × Board → report` (`diff`) operations. Human output has a fixed plain
  text order; machine output uses the same canonical JSON helper as the data
  plane. No terminal width, colour, clock, or source filename enters a report.
- **Document plane** — `Board + PrintSpec → PDF bytes` (`print`). It reuses the
  existing grid SVG drawing pass but owns print-only semantic projection,
  trusted HTML/CSS, physical units, pagination, bundled typography, metadata,
  resource confinement, and backend error mapping. These details stay behind
  one internal module interface; there is no public page tree and no speculative
  backend adapter.

## 6. Commands

Common CLI conventions (§8) apply to all six.

### 6.1 `view` — see it in the terminal

    crosswordsmith arrange --size 17 --input clues.json | xword view
    xword view --from ipuz --blank puzzle.ipuz

- Reads a layout (stdin or a positional file), detects the format (§7) or takes
  `--from`, and renders **grid + Across/Down clue lists** laid out like the
  printed puzzle.
- **`--blank`** renders the empty reader's view (no letters, numbers kept);
  default shows the **solved** fill (D3).
- Colour is optional, on only for a TTY and when `NO_COLOR` is unset —
  `enabled = stdout.isatty() and not os.environ.get("NO_COLOR")`, passed to
  `Console(no_color=not enabled, force_terminal=enabled)` (S2).
- **Cell geometry (resolved S2):** 3-char-wide × 1-row-tall cell interior with
  single-line box borders (`─ │ ┼ …`); the 4×2 char pitch cancels the terminal's
  ~2:1 aspect so the grid reads square (a 17-grid is 69w×36h, fits 80 cols).
  Blocks are solid `█`×3 (**not** reverse-video — an SGR attribute vanishes in
  `NO_COLOR`/piped/golden output, making a block indistinguishable from empty).
  Corner numbers are **superscript digits inline before the letter** (`¹O `);
  colour = `bold cyan` numbers / default letters / `grey42` borders.
- Terminal-width aware: clue lists wrap; the grid **never wraps**. It is rendered
  at fixed geometry and printed with Rich reflow disabled (`console.print(grid,
  soft_wrap=True)`); if the grid is wider than `console.width` it overflows /
  scrolls (optionally a stderr note), never garbled by wrapping.

### 6.2 `convert` — data-format interchange

    xword convert --to exolve < layout.json > puzzle.exolve
    xword convert --from ipuz --to native puzzle.ipuz --out layout.json
    xword convert --from puz --to xd fetched.puz --out puzzle.xd   # needs [puz] (D13)

- `--to native|ipuz|exolve|xd` **required**; `--from
  native|ipuz|exolve|xd|puz` optional (else detect). There is deliberately **no
  `--to puz`** — `.puz` is read-only (D13); requesting it fails with a message
  naming the kotwords offload for binary writes.
- *Any → any* among the supported writable formats (the reverse/cross
  directions the engine's one-way `export` cannot do are the point).
- **Strict on structure, drop-and-warn on metadata (D7, §10)** — a conversion
  *fails* if the target cannot hold a **structural** property; native's
  **metadata annotations** (`link`, arbitrary `meta`) are *dropped* with a
  **stderr** warning when the target has no home. `-q/--quiet` silences the
  warning; stdout is never touched by it.
- **Invent nothing** — enumeration/clue are *derived* where absent, never
  fabricated; nothing puzzle-level (e.g. a placeholder title) is manufactured.
  **One sanctioned exception (Q5, §14):** a title-less board targeting
  **Exolve** gains the engine's default `exolve-title: Untitled` at the
  `convert` boundary (warned on stderr, `-q`-silenceable) — an ecosystem
  requirement (Exet's Save crashes on a null title), not parity-chasing. The
  serializers themselves stay invent-nothing; ipuz output invents nothing.
- **`native → native` is payload-lossless.** The native target holds
  everything metadata-class (per-word `link`/`meta` verbatim, top-level
  `diagnostics` passed through), so D7's drop-when-homeless rule never
  triggers and no warning is emitted. `diagnostics` is carried on the `Board`
  and re-emitted only when present (a payload without it stays without it).
- **No `exolve-id` is emitted** (invent-nothing; resolved Phase 2). Exolve
  documents the directive as optional: when absent it "create[s] one from a
  signature of the grid and the clues", so consumers require nothing — the
  only cost is that solving state keyed on the auto-id resets if the puzzle
  is edited, which an invented constant id would not fix anyway. Since the
  uplift's P1 (D9) the **engine agrees** — it dropped its constant
  `exolve-id: crosswordsmith-export`, so neither side emits one.
- **Engine cross-check** — dropping `link` now matches the engine's own
  `export`. Since the native-schema uplift's P1 (D9) the engine invents a
  default title on **Exolve only** (`exolve-title: Untitled`, confirmed S5) —
  the invented ipuz `title:"Untitled"` was retired — and `xword` matches that
  Exolve default at the convert boundary, so the title line is byte-identical
  on both sides while ipuz carries no title on either. With `exolve-id` gone
  from both (above), the cross-check is **structural** agreement (§11) — the
  guaranteed contract. **Byte-level parity is best-effort, not claimed either
  way** (§14): `xword`'s Exolve header now leads with title/setter like the
  engine's, so in practice the two currently match byte-for-byte; ipuz differs
  only in JSON serializer formatting (SWI `json_write_dict` vs Python
  `json.dumps`). Neither is pinned as a byte-identity contract.

### 6.3 `render` — visual artefact

    xword render --to svg  < layout.json > puzzle.svg
    xword render --to html --blank layout.json --out puzzle.html
    xword render --to png  layout.json --out puzzle.png     # needs xword[raster]

- `--to svg|html|png|pdf` **required**. `--blank` applies here too (D3).
- **SVG** = self-contained master: title + grid + two-column clue lists,
  deterministic element ids (`cell-r{r}-c{c}`, `word-{n}-{dir}`); glyphs are
  `<text>` (Q3 resolved — cairosvg embeds outlines in the PDF regardless).
- **HTML** = semantic page: grid as inline SVG + clue lists as HTML (`<ol>` with
  per-clue `value`/id), styled by **one built-in inline `<style>`** — the page
  is self-contained and deterministic (Q2 resolved); a `--css` hook is deferred.
- **PNG/PDF** = rasterised/converted *from the SVG* (`xword[raster]` extra,
  `cairosvg`); no second layout path. Tested by dimensions/magic, not
  byte-golden (host-font `<text>`, §11).
- **Binary-to-TTY guard**: `png`/`pdf` refuse to write to a terminal — require
  `--out` or a redirect.

### 6.4 `stats` — descriptive structure

    xword stats layout.json
    xword stats --from ipuz --json puzzle.ipuz

- Reads one positional file or stdin; `--from` overrides detection. Human
  fixed-order plain text is the default; `--json` emits sorted, indented UTF-8
  JSON with one final newline; `--out` follows §8.
- The JSON object is:

      {
        "blocks": N,
        "cells": {"checked": N, "filled": N, "light": N,
                  "orphan": N, "unchecked": N, "unfilled": N},
        "connectivity": {"components": N, "connected": true|false},
        "dimensions": {"height": N, "width": N},
        "fillState": "blank"|"partial"|"solved",
        "symmetry": {"deficit": N, "rot180": true|false},
        "words": {"across": N, "down": N,
                  "enumerations": [{"count": N, "enumeration": "(N)"}, ...],
                  "lengths": [{"count": N, "length": N}, ...],
                  "total": N}
      }

- Connectivity counts four-neighbour components over all light cells; zero or
  one component is connected. `fillState` is `blank` when no light is filled,
  `solved` when every light is filled (and at least one exists), otherwise
  `partial`. Symmetry deficit counts light cells whose 180-degree partner is a
  block. Histograms sort lengths numerically and enumerations lexically.
- A cell with two/one/zero derived entry memberships is checked/unchecked/orphan.
  The categories are disjoint and sum to light cells. Bars are rejected per D11.

### 6.5 `diff` — semantic comparison

    xword diff layout.json puzzle.ipuz
    producer | xword diff --from-left native - expected.exolve --json

- Takes two required operands. Each is independently detected or overridden by
  `--from-left` / `--from-right`; at most one operand may be `-` for stdin.
- Compares the D12 structural projection, not bytes. The human report is a
  summary followed by one stable-order `path: left -> right` line per difference.
  `--json` emits `{"differences":[{"left":...,"path":"...","right":...}],
  "equal":bool}` through canonical JSON. A missing entry is represented as
  JSON `null`; entry values are objects, so this is unambiguous.
- Difference order is dimensions, row-major cells in fixed field order,
  row-major entries (across before down), then title/author. A difference report
  is valid output: it is written to stdout/`--out` before exit 1. Operational
  failure exits 2; read/parse failures occur before `--out` is opened.

### 6.6 `print` — page-oriented PDF composition

```console
xword print puzzle.ipuz --out worksheet.pdf
xword print puzzle.ipuz --paper letter --orientation landscape \
  --section worksheet --section answer-key --out pack.pdf
```

`print` consumes the same detected/`--from`-overridden `Board` as every other
verb, but writes one physical-page PDF rather than a visual canvas. It never
discovers printers, opens a print dialog, or spools a job. There is no `--to`.
The existing `render --to pdf` interface and output remain unchanged.

#### 6.6.1 Command interface and defaults

```text
xword print [FILE]
  [--from native|ipuz|exolve|xd|puz]
  [--paper a4|letter]
  [--orientation portrait|landscape]
  [--margin MILLIMETRES]
  [--section worksheet|answer-key]...
  [--out FILE]
```

- Defaults are `a4`, `portrait`, `12` mm, and one `worksheet` section. Paper is
  fixed by the option/default, never inferred from locale, printer, environment,
  or input metadata.
- `--margin` is one symmetric decimal millimetre value for all four sides,
  inclusive range `8`–`25`, with at most three fractional digits. Four-sided
  margins and non-millimetre units are out of scope.
- Repeated `--section` values define document order. Each of `worksheet` and
  `answer-key` may occur at most once; duplicates and an empty section list are
  errors. Every section begins on a new physical page.
- PDF is binary: terminal stdout is rejected before importing WeasyPrint or
  rendering. Redirected stdout and `--out` are supported. Input parsing,
  validation, composition, and PDF generation complete before `--out` is
  opened, following §8's non-transactional write rule.
- Execution is enabled only when `sys.platform == "linux"` and the normalised
  machine is `x86_64`/`amd64`. Other platforms fail early with
  `xword print currently supports Linux x86-64 only`; help/version and every
  other verb remain available there.
- A `.puz` input continues to require `xword[puz]` as well as `xword[print]`;
  its existing lazy missing-extra behavior is unchanged.

#### 6.6.2 Internal module interface

The document-plane module is `xword.printing`. Its one interface, used by the
CLI and tests, is:

```python
@dataclass(frozen=True)
class PrintSpec:
    paper: Paper = Paper.a4
    orientation: Orientation = Orientation.portrait
    margin_mm: Decimal = Decimal("12")
    sections: tuple[PrintSection, ...] = (PrintSection.worksheet,)

def print_pdf(board: Board, spec: PrintSpec = PrintSpec()) -> bytes: ...
```

The Python package does not promise this as a third-party public-library
interface; it is the internal module seam and test surface. `Paper`,
`Orientation`, and `PrintSection` are application enums, never backend strings.
HTML/CSS, physical page objects, column placement, font configuration, resource
loading, metadata mutation, WeasyPrint imports, and PDF inspection are
implementation details. There is one backend, so no backend adapter or public
`PrintDocument(Page...)` model is introduced.

#### 6.6.3 Section semantics

Both templates carry the Board title and author when present. The visible
author line is `By {author}`. Missing title/author fields are omitted and their
space reclaimed; `Untitled`, a filename, and other placeholders are never
invented. Copyright, preamble, notes, and clues-with-answers need a separate
Board/spec uplift and are not inferred from arbitrary metadata.

**`worksheet`** is the solver handout:

- It prints a blank grid followed by Across then Down clues. Ordinary solution
  letters are removed; cells marked `prefilled` retain their letters, including
  a prefilled rebus. A blank, partial, or solved input is therefore valid.
- Each entry is number + clue text (when present) + effective enumeration.
  Missing clue text emits no placeholder; a missing enumeration derives from
  the entry's cell count, as elsewhere in the Board model.
- Portrait uses two clue columns; landscape uses three. Reading order is top to
  bottom, then left to right on each page, then page order. Across flows first;
  Down begins immediately after it. Each direction heading occurs exactly once,
  stays with its first clue, and is omitted only when that direction is empty.
  Non-final pages fill sequentially; the final clue page balances columns while
  preserving order.
- A clue item uses keep-together pagination. It may split only when the complete
  formatted item is taller than an otherwise empty column; that continuation
  remains visibly indented and must not clip. Long unbroken tokens wrap within
  the column rather than overflow it.

**`answer-key`** is a solved grid, not a clues-with-answers review:

- Every light cell must contain a letter/rebus. A blank or partial Board fails
  with `answer-key requires a solved board` before any output is written.
- The section prints the deterministic label `Answer key`, optional
  title/byline, and one solved grid. It contains no clue list and fits on one
  physical page or fails the legibility check.

#### 6.6.4 Physical layout and classic theme

- A4 is exactly `210 × 297 mm`; Letter is exactly `8.5 × 11 in`. Landscape
  transposes the dimensions. Every page MediaBox must match within `0.001 pt`.
- Grid aspect follows Board rows/columns. Cell size is at most `9 mm` and never
  below `5.5 mm`. A worksheet first tries a grid-plus-clues first page while
  reserving at least 45% of printable height for clues. If that would breach the
  cell floor, page 1 becomes grid-only and clues start on page 2. If the grid
  still cannot fit the printable rectangle at the floor, composition fails and
  suggests the other orientation/paper. An answer key uses the grid-only rule.
- Fixed minimum type sizes are 9 pt clues, 12 pt direction/section headings,
  5.5 pt cell numbers, and 10 pt ordinary solution letters. Rebus text may
  shrink to 6 pt; if it still cannot fit, composition fails rather than clips.
  Title and byline are 18 pt and 10 pt respectively.
- Phase 4 has one built-in `classic` theme and no `--theme` option: black text,
  grid, circles, and bars on white; black blocks; source-shaded cells at 20%
  black regardless of source hue; `0.25 mm` ordinary grid/circle strokes and
  `0.6 mm` bars. Screen blue never leaks into print. Ink-saver and colour themes
  are deferred until a second real theme justifies an interface.
- The existing `grid_svg()` drawing pass is embedded inline to retain vector
  grid content. Print-owned deterministic styling/projection may override it,
  but default SVG/HTML/PNG/PDF render output and goldens must not change.

#### 6.6.5 Typography, PDF, security, and determinism

- `DejaVuSans.ttf` 2.37 is a bundled package resource under the upstream DejaVu
  licence, accompanied by its licence text. Required font-file SHA-256 is
  `b4c632e3cdf9acc7f28758fb5a323c8524d7fc6660d46904d9b6cbe2809c419c`.
  Trusted CSS loads those bytes through `@font-face`; host-family lookup is not
  a fallback. The PDF must embed a subset and all clue text must remain
  selectable.
- Supported text is printable ASCII, Latin-1 Supplement, Latin Extended-A/B,
  Combining Diacritical Marks, General Punctuation, Currency Symbols,
  Letterlike Symbols, Mathematical Operators, and Dingbats, provided each
  scalar exists in the bundled font. Tabs/newlines are normalised to spaces for
  layout. Bidi controls, strong right-to-left text, unsupported scalars, and
  missing glyphs fail before rendering and name the offending `U+XXXX` values.
  This is a Latin-script baseline, not a bidi/RTL or universal-script claim.
- The Info dictionary contains only present Board `Title`/`Author` values and
  deterministic Producer `xword (WeasyPrint 69.0)`. There are no creation or
  modification dates, trailer IDs, XMP timestamps, generated UUIDs, external
  references, launch actions, or locale-derived fields.
- HTML, CSS, inline SVG, and the bundled font are application-generated trusted
  resources. The backend fetcher accepts only the exact bundled `data:` font
  resource and rejects `file:`, network schemes, arbitrary `data:` resources,
  and redirects. User CSS/HTML, remote images/fonts, and arbitrary local files
  are outside the interface.
- Canonical semantic HTML/CSS is byte-deterministic. Page count and semantic
  layout signature must repeat on the supported reference stack. PDF bytes
  repeat for an identical Python/native dependency stack, but are not promised
  across different Pango/HarfBuzz/Fontconfig versions; content/order, page
  boxes, resources, and absence of volatile metadata remain guaranteed.
- Output is an ordinary untagged PDF with selectable text. Tagged PDF, PDF/UA,
  PDF/A, PDF/X, CMYK, bleed/crop marks, forms, encryption, signatures, and
  direct printer control are explicitly outside Phase 4.

#### 6.6.6 Acceptance criteria

| ID | Observable contract |
|---|---|
| **AC-PRINT-1** | Defaults and every option/validation rule in §6.6.1 are exact; CLI stdin/file/stdout/`--out` behavior follows §8 and binary TTY rejection precedes backend import. |
| **AC-PRINT-2** | A4/Letter portrait/landscape pages have MediaBoxes within `0.001 pt`; margins and the `5.5–9 mm` cell limits hold or composition fails clearly. |
| **AC-PRINT-3** | Worksheet projection strips ordinary letters, retains prefilled letters/decorations, and emits each heading/clue/enumeration exactly once in defined reading order without clipping or an unacceptable split. |
| **AC-PRINT-4** | Answer-key projection requires a solved Board, starts a new page, contains one solved grid and no clue list, and preserves circles/bars/rebus/shading. |
| **AC-PRINT-5** | The exact bundled font is loaded without host lookup, embedded/subset, covers the declared corpus, and PDF clue text is selectable while the grid stays vector. |
| **AC-PRINT-6** | Title/byline and PDF metadata follow §6.6.3/§6.6.5 exactly; no time, random ID, external reference, or unsupported resource fetch enters output. |
| **AC-PRINT-7** | Canonical source, page count, semantic signature, and same-stack PDF bytes repeat in-process and across fresh processes in the Ubuntu 24.04 LTS x86-64 reference environment. |
| **AC-PRINT-8** | Base installs and all existing verbs remain backend-free; missing extra/native libraries and unsupported platforms produce the specified actionable errors. |
| **AC-PRINT-9** | The self-made fixture matrix covers 15/17/21 and rectangular grids; blank/partial/solved/prefilled states; missing/short/long clues; both section types; circles/bars/rebus/shading; every supported text block; both papers/orientations/column counts. |
| **AC-PRINT-10** | `render --to pdf` behavior, dependencies, tests, and goldens are byte-unchanged; full xword, parity, and engine regression suites pass. |

Implementation follows
[`plans/xword-print.md`](plans/xword-print.md); G1 evidence and rejected
alternatives remain in
[`research/xword-print-design-2026.md`](research/xword-print-design-2026.md).

## 7. Format detection

An explicit ladder; `--from` always overrides.

1. **Binary magic `ACROSS&DOWN\0`** → **`.puz`** (D13, §9). Requires the
   `xword[puz]` extra; when missing, the error is the distinct missing-extra
   form (§12) — never a parse failure.
2. **JSON parses?** → check **ipuz first** (S4): the signal is a `version` or
   `kind` **value that contains the `ipuz.org` host** (`kind` is a list of such
   URLs) — not the mere presence of a `version` key. Else **native**
   (`grid` + `words` + `gridLength`).
3. **Otherwise text** → **`.xd` markers** first (D14, §9): a leading
   `<ACROSS PUZZLE>` line or explicit `## Metadata` / `## Grid` / `## Clues`
   section headers.
4. **Exolve** markers (`exolve-begin` / `exolve-width`).
5. **Implicit-header `.xd`** (legacy form: bare `Key:` metadata block + grid
   rows, neither marker above) is tried last, before giving up — the `.xd`
   grammar's strict section shape keeps this false-positive-free against
   arbitrary text.
6. No match → a clear error naming the tried formats and suggesting `--from`.

## 8. CLI conventions (all verbs)

- **stdin → stdout** by default; a positional file overrides stdin; `--out
  FILE` overrides stdout. Parsing and processing complete before writing starts,
  so those failures leave the destination untouched; output writes themselves
  are not transactional and a write failure is reported non-zero. `diff` exit 1
  is a successful comparison result, so its completed difference report is
  written before that result exit.
- `diff` is the two-input exception: it requires two operands, allows one `-`
  operand to consume stdin, and rejects two `-` operands.
- **`--from FMT`** overrides detection; **`--to FMT`** selects the target where
  applicable.
- **TTY / `NO_COLOR`** honoured for `view`; colour off when piped.
- **Diagnostics on stderr, data on stdout.** Metadata-drop warnings (§10) and
  all errors go to stderr, so a piped/redirected stdout is always clean data.
  **`-q/--quiet`** silences the drop warnings.
- **`--help`/`-h`** per verb; a bare `xword` prints usage and exits non-zero
  (mirrors the engine's CLI shape). **Impl note (S1):** this is *not* cyclopts'
  default — a bare app prints help and exits 0. Register an `@app.default`
  handler that prints help to a stderr `Console` and raises `SystemExit`.
  cyclopts already renders parse/validation errors to **stderr** with exit 1
  automatically, so only *domain* errors need a manual hook in a thin `main()`.
- Errors are clear and actionable (bad format, non-square grid on `→native`,
  missing raster extra), non-zero exit. The **missing-raster** case has two
  distinct forms the error must tell apart (S6): the `[raster]` extra not
  installed (`ImportError: cairosvg`) vs the extra installed but the **system
  cairo library missing** (`cairocffi` `OSError` on `libcairo.so.2`) — the
  latter points the user at `apt install libcairo2` / distro equivalent.

## 9. Format breadth — `.puz` (read) & `.xd` (interchange)

Spec'd 2026-08-22 (D13/D14) from the landscape finding that these are "the two
format gaps that matter"
([`research/setter-tool-landscape-2026.md`](research/setter-tool-landscape-2026.md)
#10, [`plans/xword-breadth-expansion.md`](plans/xword-breadth-expansion.md)).
Implementation follows [`plans/xword-format-breadth.md`](plans/xword-format-breadth.md)
(gated by spike S8); the tracker records status. Both additions ride
the same `Board` hub (D2), so every verb gains them at once; the v1 formats
(native/ipuz/Exolve) are unchanged.

### 9.1 `.puz` — inbound read via `xword[puz]` / `pypuz` (D13)

- **Read-only boundary:** outbound `.puz` writes stay delegated exactly as
  before (kotwords offload; never a hand-rolled CRC-16 `.puz` writer), and
  pypuz's own README calls its `.puz` serialisation lossy — which settles the
  direction. There is no `--to puz`; requesting it fails with the remedy named.
  `.jpz` stays out of scope entirely.
- **Dependency:** [`pypuz`](https://github.com/crosswordnexus/pypuz), pinned,
  lazy-imported behind the optional **`xword[puz]`** extra mirroring
  `[raster]` (§12): `importorskip` tests keep the base suite green without it;
  exactly one domain failure form — an `ImportError` anywhere in the optional
  dependency stack maps to the extra-install hint. Unlike raster, there is no
  separately mapped system-library `OSError` form (S8 dependency gotcha: the
  wider pypuz distribution does eagerly declare/import lxml and Unidecode).
- **Gating spike S8:** before the parser locks, load real-world `.puz` files
  covering plain / circled / rectangular / rebus and verify the Board mapping;
  findings fold into [`xword-spikes.md`](xword-spikes.md). Best-effort stop
  condition like S1–S6: if pypuz's read leg fights the model, document the gap
  and stop.
- **Mapping:** width×height (rectangular ✓), solution grid, blocks, circle
  flags, rebus tokens, title/author → `meta`; clues by number/direction. What
  `.puz` lacks simply isn't there (shading, bars); source fields beyond the
  Board (copyright, notes, and transient GEXT incorrect/revealed state) each
  drop-and-warn (metadata class, D7). GEXT circle bits still map structurally.

### 9.2 `.xd` — full interchange, hand-rolled stdlib parser (D14)

- **Grammar basis:** the v3.0 text format
  ([century-arcade/xd](https://github.com/century-arcade/xd),
  [`doc/xd-format.md`](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md)):
  sections Metadata (`Key: value` lines) / Grid / Clues / Notes, separated
  implicitly (blank-line runs) or explicitly headed (`## [Metadata]` …);
  detection per §7.
- **Grid charset:** uppercase `A–Z` solution letters; `#` block; `_` block
  (edge/non-existing); `.` unfilled light cell (the Board already carries
  unfilled cells); lowercase `a–z` special cells whose letter survives
  case-insensitively plus the flag the `Special:` header declares (`circle`,
  `shaded`) — a lowercase cell with no `Special:` header is a parse error;
  binary `shaded` normalises to Board's canonical `color: "gray"` (other hues
  fail-strict on write because `.xd` cannot preserve them);
  digits/symbols are rebus tokens translated by the `Rebus:` header
  (`Rebus: 1=HEART`); uppercase `A–Z` and the reserved block/unfilled tokens
  `#`/`_`/`.` cannot be rebus keys. Rectangular grids parse fine here (the
  Board carries both dims); only `→ native` fail-stricts on them, unchanged
  (D7).
- **Clues:** `A51. clue ~ ANSWER` — split on ` ~ `; group letter `A`/`D`
  maps to across/down; the answer supplies the display answer directly (the
  role ipuz's answer plays). Multi-line clues (`\` separator) join with a
  space. Clue markup (`{/i/}`, `{*b*}`, `{_u_}`, `{-s-}`) is stripped on read
  with one aggregate warning and is never emitted (Board clue text is plain);
  a plain Board clue containing the same literal delimiter syntax fail-stricts
  on write because XD has no escape that could preserve it.
- **Drop-and-warn (metadata class):** per-clue `^Key:` metadata lines, the
  Notes section, and non-carried metadata keys (`Editor`, `Copyright`,
  `Date`, …) each warn individually, `-q`-silenceable — same policy as §6.2.
- **Fail-strict (structure):** non-A/D clue-group letters and uniclues have
  no Board home — fail naming the property. Schrödinger/quantum rebus
  conventions are unformalized extensions, out of scope; STOP condition if
  they fight the Board model
  ([`plans/xword-breadth-expansion.md`](plans/xword-breadth-expansion.md)).
- **Canonical emit (D6):** explicit `## Metadata` / `## Grid` / `## Clues`
  headers; fixed key order (Title, Author, then remaining keys sorted); grid
  rows from Board state — blocks `#`, unfilled `.`, specials lowercase under
  one `Special:` header (flags in circle-then-shaded order); rebus tokens
  assigned digits `1`–`9` by first appearance scanning
  top-left→bottom-right (more than nine distinct ordinary expansions
  fail-stricts toward ipuz/Exolve), except a rebus that is also Special uses
  the first unambiguous lowercase key as v3.0 requires; mappings are recorded
  in a sorted `Rebus:` header; Across group then Down, each number-sorted;
  ` ~ ` separator; plain clue text; single-line Title/Author; no Notes section
  (notes don't survive the Board). Output is byte-golden stable and idempotent
  (`dump == redump`).
- **Round-trip target:** `.xd → native → .xd` is puzzle-lossless minus the
  warned drops (markup/metadata/notes), matching §10's round-trip semantics.
- **Provenance guard (INV-4):** the format and its tooling are MIT-clean, but
  the gxd corpus data has no cleared licence
  ([`research/clue-data-models-2026.md`](research/clue-data-models-2026.md)) —
  support the format; fixtures self-made, never corpus-derived.

## 10. Conversion fidelity

Loss is not random per-format quirks — it follows from the formats having
different **expressive power**, with native the narrowest box:

| Property | Class | native | ipuz v2 | Exolve | .puz (read-only) | .xd |
|---|---|---|---|---|---|---|
| Rectangular grid | structure | ✗ (square N×N) | ✓ | ✓ | ✓ | ✓ |
| Multi-letter (rebus) cells | structure | ✗ | ✓ | ✓ | ✓ | ✓ (`Rebus:` header; canonical emit ≤9 ordinary expansions) |
| Circled / shaded cells | structure | ✓ (closed subset, P3/D9) | ✓ | ✓ (shade serialize-only) | circles only | ✓ (`Special:` header) |
| **Bars** | structure | ✗ (gated on cryptic-layout-spec) | ✓ | ✓ | ✗ | ✗ (absent from v3 spec) |
| Puzzle title / author | structure | ✓ (D9) | ✓ | ✓ | ✓ (read side) | ✓ (single-line emit) |
| Blocks, numbering, clues, enumeration, single letters | structure | ✓ | ✓ | ✓ | ✓ | ✓ |
| Per-word `link` + arbitrary `meta` | **metadata** | ✓ (only native) | ✗ | ✗ | ✗ | ✗ |
| Top-level `diagnostics` (engine quality caveats, json-output-spec §6.4) | **metadata** | ✓ (only native) | ✗ | ✗ | ✗ | ✗ |

The `.puz` column governs reads only — no writer exists (D13). Source-side
extras without a Board home (`.puz` copyright/notes/transient GEXT state; `.xd`
`Editor`/`Copyright`/`Date` keys, notes, clue markup, `^Key:` clue metadata) are
metadata-class drops with warnings (D7), never failures.

**The rule (D7)** splits on the *Class* column:

- **structure** the target shows as `✗` → the conversion **fails**. No silent
  crop or flatten; the error names the property and suggests a target that
  supports it. (Dropping structure would produce a *different puzzle*.)
- **metadata** the target shows as `✗` → **dropped**, with a **stderr** warning
  naming what was dropped (`-q/--quiet` silences it). It doesn't change the
  puzzle, and a user targeting ipuz/Exolve is assumed to accept that those
  formats can't carry native's annotations.

Consequences of the table:

- **The one metadata case is native → {ipuz, Exolve}** — native alone carries
  `link`/`meta` and `diagnostics`. So converting **current crosswordsmith
  output (every word has a `link`) to ipuz/Exolve now succeeds**, dropping the
  links (and any `diagnostics`) with a warning. **native → native drops
  nothing** — the target holds it all (§6.2), so the identity conversion is
  payload-lossless and silent.
- **Structural loss is the blocking direction, mostly `→ native`** (native can't
  hold rectangular grids, rebus, bars) — the native-schema uplift (D9)
  splits that list: rectangular and rebus are **permanent** fail-strict, bars
  wait on cryptic-layout-spec, cell styling landed as a lossless closed-subset
  in P3 (2026-08-22 — `circle`/`color` per-cell fields, json-output-spec §6.6),
  and puzzle **title/author** already landed (P1+P2, 2026-07-07) — optional
  top-level anchors that convert into native losslessly.
- **Enumeration survives `→ native` by answer reconstruction.** Native encodes
  the enumeration in the answer's display form, so an answer-less source word
  (ipuz/Exolve) has its answer rebuilt from the grid letters split per the
  enumeration (`,` → space, `-` → hyphen, `'` → `'`, `.` → `.` — the P4
  separator charset, matching the engine's derivation) — `(5,5)` over
  `OMEGAPOINT` regains `"OMEGA POINT"`; `(3'1)` over `DONT` regains `"DON'T"`.
  On enum/grid mismatch the grid wins (the enum re-derives as
  `(n)`, same principle as the Exolve disambiguator, §5.1); separators outside
  that charset are a **structural failure**.
- **Round-trips are *puzzle*-lossless, not *payload*-lossless.**
  native→ipuz→native preserves the whole puzzle but drops `link`/`meta` at the
  ipuz hop; native→Exolve→native likewise. Payload-lossless round-trips need a
  format that carries the metadata (today only native→native qualifies).
- **The three former v1 serializer coverage gaps are now closed** — they each
  emit the target's native representation instead of fail-striking as a `✗`
  would (the D7 rule that a serializer gap behaves like a `✗` cell still governs
  anything genuinely unmappable):
  - **prefilled cells → ipuz** — a given cell serializes to a puzzle-cell
    `value` and round-trips back (the ipuz parser reads that `value` as a
    prefilled letter).
  - **rebus → Exolve** — a multi-char cell flips the whole grid into
    `exolve-option: rebus-cells` mode (space-separated tokens) and round-trips
    back through the rebus-mode tokeniser; a grid with no rebus cell stays in
    the compact non-spaced form byte-for-byte (D6).
  - **shaded/styled cells → Exolve** (**serialize-only**) — a background-shade
    `color` style emits a top-level `exolve-colour` directive. Exolve's colour
    model is strictly coarser than the ipuz StyleSpec, so `exolve→ipuz` cannot
    reconstruct the exact StyleSpec — that direction is **puzzle-lossless only**.
    A shade is *structure* not metadata, so it never warns: the serializer maps
    the `color` shade or fails-strict on an unmappable style key (text/border
    colour, `imagebg`, `mark`, boolean `highlight`, … — a narrow, not a removal).
- **The format-breadth columns (§9, D13/D14) follow the rule unchanged.**
  Bars are the one structural ✗ shared by `.puz` and `.xd`: a barred board
  fail-stricts toward both, naming ipuz/Exolve as carriers. `.xd` shading maps
  through its Special header; `.puz`'s read side carries circles but has no
  shade concept at all. Round-trip target: `.xd → native → .xd` is
  puzzle-lossless minus the warned drops (markup/metadata/notes), matching
  the semantics above.

**Escape hatches — resolved (D9, 2026-07-07).** The two former deferred hatches
are decided: (a) **best-effort *structural* conversion** (crop/flatten with
warnings) is **rejected** — dropping structure yields a different or invalid
puzzle, which the D7 strict rule exists to prevent; (b) **native-model uplift**
is **adopted on lossless-only terms** — the schema grows where the engine can
compute-or-carry, additive-optionally. Landed: `title`/`author` (P1 engine + P2
xword) and **closed-subset cell styling (P3, 2026-08-22 — both sides; `circle`
+ `color` per-cell fields, now ✓ for native above)**; the **`'`/`.`
enumeration separators landed too (P4, 2026-08-22 — both sides)**. The uplift
is complete. Staying **permanent**
fail-strict: rectangular grids and rebus (uplift would break native's
square-N×N single-letter model — ipuz is their carrier). Bars stay **gated** on
[`cryptic-layout-spec.md`](cryptic-layout-spec.md). Engine byte-parity: P1
retired the invented ipuz title and the constant `exolve-id`; the Exolve header
was then aligned to lead with title/setter (Stretch), so Exolve currently
matches the engine byte-for-byte and ipuz differs only in JSON serializer
formatting. **Byte-level parity is best-effort and not claimed either way** —
the guaranteed contract is *structural* agreement (§11, §14).

## 11. Testing

- **Parser round-trips** — `native → Board → native` is identity where
  lossless; same for ipuz, Exolve.
- **`convert` fidelity** — assert *structural failures* (rectangular/rebus/bars
  → native error, each naming the property) **and** *metadata drops*
  (`link`-bearing native → ipuz/Exolve succeeds, drops `link`, warns on stderr;
  `-q` silences the warning but stdout is byte-identical either way). Since the
  native-schema uplift (D9) **title/author no longer fail-strict** — assert they
  round-trip *into* native instead (a title-less source that gains the Q5 Exolve
  default carries `title: "Untitled"` back through native: gains the ecosystem
  default, loses nothing). Assert puzzle-lossless round-trips over an
  intersection fixture. **JSON output rule (S3, D6):** serialize with
  `json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=False) + "\n"` —
  deterministic, idempotent (`dump==redump`), and **key-order-identical to the
  engine** (whose output is already fully key-sorted at every depth), so
  `convert`'s native/ipuz output matches the engine's key order. Full ipuz
  byte-identity is **not** a goal: the engine's SWI `json_write_dict` formatting
  differs from `json.dumps`, and matching it would abandon this clean-JSON rule
  — byte-level parity is best-effort only (§10, §14).
- **Engine cross-check (structural + anchor-field parity)** — the engine's
  `export` drops `link` and injects the Exolve `Untitled` default (P1), so v1
  asserts that `xword`'s ipuz/Exolve *structurally* agrees with
  `crosswordsmith export` (grid, numbering, clues, enumeration) — not full
  byte-identity. After P1 retired the invented ipuz title and the constant
  `exolve-id`, **title/author agree on both sides**: ipuz carries neither for a
  title-less layout, Exolve carries the byte-identical `  exolve-title: Untitled`
  line (both sides), and neither emits `exolve-id`. **Byte-level parity is
  best-effort, not asserted as a contract** (§14): the test checks structural
  agreement plus a few order-agnostic line checks, deliberately *not* a
  whole-file byte-equality (which would couple the suite to the engine's exact
  output). In practice Exolve currently matches byte-for-byte (header aligned to
  lead with title/setter); ipuz differs only in JSON serializer formatting.
- **`view`** — render to a string and compare golden snapshots (solved and
  `--blank`). **Exact capture recipe (S3):** `Console(width=<pinned>,
  no_color=True, force_terminal=False, record=True, file=io.StringIO(),
  legacy_windows=False)` → `print(renderable)` → `export_text(styles=False)`.
  The **pinned `width` is required** — an unpinned width leaks `COLUMNS` and
  de-stabilises the golden (clue lists wrap to console width); use one
  project-wide constant (S2/S3 used 200) so grids never wrap. Capturing to
  `io.StringIO()` (not real stdout) makes the golden invariant under
  TTY/pipe/`NO_COLOR`/`TERM`/`LANG`. An ANSI-preserving variant uses
  `force_terminal=True, color_system="truecolor"` + `export_text(styles=True)`.
- **`render`** — golden SVG/HTML (deterministic, so byte-comparable). **SVG-id
  discipline (S3, D6):** element ids are pure functions of grid coordinates
  (`cell-r{r}-c{c}`, `word-{n}-{dir}`); `uuid`/`datetime`/counters are banned
  from the serializer, and a one-line lint (grep output for `uuid`/`urn:`/4-digit
  years) guards the rule. PNG/PDF
  tested lightly (produced, correct dimensions/magic), not byte-golden —
  *because* the master SVG's `<text>` glyphs render against the **host font**
  (S6), so raster bytes are deterministic per-machine but not guaranteed
  cross-machine. A future cross-machine byte-golden would need text-as-`<path>`
  or a bundled/pinned font (§14).
- **`print`** — test through `xword.printing.print_pdf`: `PrintSpec`
  defaults/validation, semantic worksheet/answer-key projection, byte-golden
  trusted HTML/CSS, exact page boxes, ordered anchors, vector operators,
  selectable text, font subset/resource confinement, deterministic metadata,
  and repeat signatures. Subprocess coverage owns the Linux/platform gate,
  lazy optional-extra/native-library errors, binary TTY refusal, streams, and
  no-output-on-processing-failure. A small raster snapshot set catches visual
  clipping/legibility regressions; PDF bytes are same-stack assertions, not
  cross-native-stack goldens (D15, §6.6).
- **`stats`** — exact metric units cover blank/partial/solved, rebus cell counts,
  checked/unchecked/orphan partitioning, connectivity, symmetry deficit, and
  stable histograms. Equivalent native/ipuz/Exolve blocked boards produce the
  same report; barred boards fail clearly. Human and canonical-JSON output are
  deterministic.
- **`diff`** — equivalent cross-format boards compare equal despite byte/order,
  display-answer, arbitrary metadata, and diagnostics differences. Every D12
  structural field has a focused difference case; ordering and the 0/1/2 result
  exits are pinned, including report-before-exit-1 and no output on parse error.
- **Format breadth (§9)** — `.puz`: detection units (magic bytes; the distinct
  missing-extra error form), Board-mapping units over S8's sample set
  (`importorskip pypuz`, so the base suite runs without the extra), and
  convert-through compositions (`.puz → native → ipuz`). `.xd`: parser units
  across the grid charset (block/`_`/`.`/special/rebus), clue syntax (markup
  strip + aggregate warning, `^Key:` drop warnings, multi-line join),
  fail-strict cases (non-A/D groups, uniclues, lowercase without `Special:`),
  detection units (explicit markers, implicit-form last-resort, `--from xd`
  override), and a **byte-golden canonical-emit** suite (D6) including
  idempotence (`dump == redump`) and a `.xd → native → .xd`
  puzzle-lossless round-trip fixture.
- Fixtures reuse the engine's (`bundled_17`, a stock-grid mask, an ipuz and an
  Exolve sample); once §9 lands it adds self-made `.puz` samples (from S8) and
  hand-written `.xd` files in both header forms — never corpus-derived (D14
  provenance guard). `pytest`.

## 12. Dependencies, layout & distribution

- **Core deps:** `rich` (rendering) + **`cyclopts`** (CLI, D8) + stdlib
  (`json`). **`xword[raster]`** extra = **`cairosvg`** (SVG→PNG *and* SVG→PDF),
  fixed by spike **S6**. Chosen over `resvg-py` (emits PNG only; PDF is required
  by D4/§6.3) and a headless browser (weight + non-deterministic PDF metadata).
  cairosvg output is byte-deterministic (no dates/ids to scrub) and its PDF is
  true vector. Its **one non-pip prerequisite is the system cairo library**
  (`cairocffi` dlopens `libcairo.so.2` at import) — `apt install libcairo2` or
  the distro equivalent; present on most dev machines, an extra line on minimal
  CI/containers. **Textual** joins only if a separate TUI plan is commissioned.
- **`xword[puz]` extra** = **[`pypuz`](https://github.com/crosswordnexus/pypuz)**,
  version-pinned (D13, §9): lazy import mirroring `[raster]`, `importorskip`
  tests, and exactly one domain failure form — dependency-stack `ImportError`
  maps to the extra-install hint. S8 found that pypuz eagerly declares/imports
  lxml and Unidecode; unlike cairosvg, xword exposes no second system-library
  `OSError` form.
- **`xword[print]` extra** = exact `weasyprint==69.0` (D15, G1). It is imported
  only inside the document-plane backend; the base CLI and other verbs never
  import it. Linux requires Pango ≥1.44 plus Fontconfig and HarfBuzz (including
  the subset library); Debian/Ubuntu package guidance is
  `libpango-1.0-0 libpangoft2-1.0-0 libharfbuzz-subset0 fontconfig`. The wheel
  and lock carry Python dependencies; the OS libraries remain an explicit
  install prerequisite. `pypdf==6.16.1` is an exact inspection/test dependency,
  not a runtime print dependency. The bundled DejaVu Sans file/licence is a
  package resource pinned by §6.6.5's digest. Any WeasyPrint or font upgrade
  requires rerunning G1, the full AC-PRINT-9 matrix, structural/visual review,
  and a deliberate pin/digest/spec update; it is never an unconstrained
  dependency bump.
- **Repo layout:** a self-contained Python package under **`xword/`** at the
  repo root (own `pyproject.toml`, `tests/`), isolating the Python toolchain
  from the Prolog tree. Use **src-layout** (`xword/src/xword/…`, hatchling with
  `[tool.hatch.build.targets.wheel] packages=["src/xword"]`); the console entry
  point is `xword = "xword.cli:main"` — a `main()` wrapper (**not** `:app`), so
  domain errors map to a non-zero exit (§8). The `[raster]` extra is
  `[project.optional-dependencies].raster`, exercised via `uv run --extra raster`
  / `pipx install 'xword[raster]'` (S1).
- **Distribution:** installed/run via **`uv` / `uvx` / `pipx`** so it stays a
  drop-on-`PATH` command with deps materialised on first run (`uv sync` for
  editable dev, `uv run xword …`, `uvx --from . xword …` for ephemeral,
  `uv tool install .` / `pipx install .` for a PATH command — all confirmed in
  S1). (The decision-record's single-file PEP 723 idea suits an initial spike
  only; a six-verb tool with parsers/renderers/analysis/document composition
  ships as a package.)

## 13. Phasing

| Phase | Deliverable |
|---|---|
| **0 (spikes)** | Ephemeral technical spikes to resolve tool choices + surface gotchas; **findings** (not code) fold back into concrete stories + spec corrections. **Gates Phase 1.** Seed set S1–S6 + backlog in [`xword-spikes.md`](xword-spikes.md); agents may add gating spikes. |
| **1 (MVP)** | `Board` + parsers (native/ipuz/Exolve) + `view` (solved default, `--blank`), grid + clue lists, `--from`, detection, Unix conventions. |
| **2** | `convert` any→any (D7): structural failures block; metadata drops warn on stderr (`-q`); structural engine cross-check. |
| **3** | `render` to SVG + HTML; PNG/PDF behind `xword[raster]`. |
| **3A** | Deterministic analysis: descriptive `stats` + cross-format semantic `diff`. |
| **3B** | Format breadth (D13/D14): `.puz` read via `xword[puz]` (gated by spike S8) + `.xd` interchange, over the same `Board` hub. |
| **4** | **Done (2026-08-23).** Page-oriented PDF composition (D15): Linux x86-64 `xword print`, worksheet/answer-key sections, bundled font, trusted paged HTML/CSS, and exact-pinned `xword[print]`; completed delivery plan [`plans/xword-print.md`](plans/xword-print.md). |
| **future** | Possible interactive **`xword tui`** application over the same `Board`, distinct from the implemented one-shot `view`; scope it in a separate plan if commissioned. |
| **later** | **Native-model uplift** (D9) — **complete**: title/author landed (P1+P2), cell styling landed (P3, 2026-08-22), enumeration separators landed (P4, 2026-08-22). Best-effort *structural* conversion is **rejected** (D9). Engine byte-parity is best-effort (§14), not a phase deliverable. |

A `STATUS`-style tracker — [`xword-status.md`](xword-status.md) — is the system
of record for build progress (Phases 0–4 done as of 2026-08-23). This table is
the high-level phasing; the completed Phase-4 delivery sequence is
[`plans/xword-print.md`](plans/xword-print.md), and the tracker says where we
are.

## 14. Resolved questions and decisions

- ~~**Colour scheme & cell geometry** for the terminal grid~~ — **resolved by
  S2** (see §6.1): 3w×1h cell interior, single-line box borders (pitch 4×2 ⇒
  square), `█` blocks, superscript inline corner numbers, `bold cyan`/default/
  `grey42` colour scheme gated on TTY-and-not-`NO_COLOR`.
- ~~**HTML styling surface** — a single built-in stylesheet vs a `--css`
  hook~~ — **resolved (Phase 3)**: one built-in inline `<style>`, so the HTML
  page is self-contained and deterministic (D6). A `--css` hook stays a cheap
  future add, not v1.
- ~~**SVG glyphs for the raster/PDF path** (S6) — `<text>` vs `<path>`~~ —
  **resolved (Phase 3)**: `<text>`. cairosvg already embeds glyph outlines into
  the PDF (S6), so the PDF is print-quality regardless; `<path>` glyphs (and the
  cross-machine raster byte-goldens they would enable) stay deferred (§11). The
  raster path is therefore tested by dimensions/magic, not byte-identity.
- **Rectangular native** — confirmed **permanent** hard-error (structural,
  D7/D9); the native-schema uplift (2026-07-07) **rejected** the
  square-padding/uplift option outright — ipuz is the rectangular carrier.
  Decided, not deferred.
- ~~**Engine byte-parity** — reachable once we decide whether `xword` should
  match the engine's *invented* default title on **both** ipuz (`"Untitled"`)
  and Exolve (`exolve-title: Untitled`) (currently: no, invent nothing)~~ —
  **resolved (2026-07-07)**: match on **Exolve only**. A title-less board
  targeting Exolve gains the engine's default at the `convert` boundary
  (warned, `-q`-silenceable; the serializers stay invent-nothing so library
  round-trips are untouched). Rationale: `docs/exet-verification.md` records
  Exet's *Save* crashing on a null title — the same evidence that made the
  engine inject its default — so this is a format-ecosystem requirement, not
  parity-chasing; it also closes the "Exet re-save of `xword`'s title-less
  Exolve" flag once considered for Phase 2. ipuz stays invent-nothing (title
  optional there, no breakage evidence). **Update (native-schema uplift P1+P2,
  2026-07-07, D9):** the engine itself dropped the invented ipuz `"Untitled"`
  and the constant `exolve-id`, and native now carries title/author, so
  byte-parity is no longer gated on either. **Byte-parity endgame (Stretch,
  2026-07-07) — closed as best-effort:** `xword`'s Exolve header was reordered
  to lead with title/setter (like `export.pl`), so Exolve output currently
  matches the engine byte-for-byte. For ipuz, a full-payload probe brought the
  two to within **7 of 697 lines** using engine options `[step(2), tab(80),
  width(1)]` + Python `separators=(",", ":")`; the residual is SWI
  `json_write_dict`'s *type-dependent* colon-spacing (`": "` before object/array
  values, `":"` before scalars), which no `json.dumps` flag reproduces —
  closing it would need a bespoke `xword` encoder that abandons its own
  clean-JSON rule (§11, D6) and diverges ipuz from native. **Decision:
  byte-level parity is best-effort, and no compatibility claim is made either
  way; the guaranteed contract is *structural* parity (§11).** Not chased
  further absent a consumer that needs identical bytes.
