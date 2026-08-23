# xword format breadth implementation plan — `.puz` read + `.xd` interchange

**Status:** DONE (2026-08-23). Implements xword-spec **D13/D14**, §7 (ladder), §9
(both formats), and the §10/§11 additions of 2026-08-22. Strategic rationale:
[`xword-breadth-expansion.md`](xword-breadth-expansion.md) #3/#5; landscape
leverage: [`../research/setter-tool-landscape-2026.md`](../research/setter-tool-landscape-2026.md)
#10 ("the two format gaps that matter").

Post-implementation review follow-up is tracked in
[`xword-format-breadth-review.md`](xword-format-breadth-review.md).

## Scope

Two formats behind the existing `Board` hub (D2), so all five verbs gain them
at once:

- `.puz` — **inbound only**: binary AcrossLite → `Board`, via pinned `pypuz`
  behind an optional `xword[puz]` extra (lazy-import `[raster]` pattern). No
  writer exists: `--to puz` fails naming the kotwords offload; `.jpz` stays out.
- `.xd` — **interchange**: v3.0 text format parsed *and* emitted by an
  in-repo stdlib module (`formats/xd.py`), canonical emit per D6.

Explicitly out of scope: engine changes (none — this is pure downstream),
`.jpz`, PDF/binary *writes*, Schrödinger/quantum rebus conventions,
bar-aware anything, Textual.

## Architecture (real seams)

- **Bytes-aware input** — `cli.py` `_read_input` / `_read_stdin` /
  `_read_diff_inputs` currently return `str` (utf-8 decode). They become
  bytes-first: read `bytes`; a new `detect_bytes()` checks the
  `ACROSS&DOWN\0` magic **before decode**; non-puz bytes decode utf-8 into the
  existing text ladder. A non-puz payload that also fails utf-8 decoding is a
  clean "unrecognised input" error, never a traceback.
- **Detection** — `detect.py`: `FORMATS` grows to
  `(native, ipuz, exolve, xd, puz)`; add XD markers (leading
  `<ACROSS PUZZLE>` line or case-insensitive `## metadata|grid|clues`
  headers) checked before Exolve; the implicit-header legacy form is a
  **last-resort probe at the dispatcher** (`formats.parse_board` retries via
  `xd.parse` when marker detection fails), keeping `detect()` pure-marker.
  The no-match error enumerates all five tried formats.
- **Parser registry** — `formats/__init__.py`: `_PARSERS` gains `PUZ`;
  `parse_board(data, fmt)` widens to accept `str | bytes` (bytes ⇒ puz path).
  `_SERIALIZERS` deliberately does **not** gain puz; serializing to `puz`
  raises the remedy XwordError (kotwords handoff).
- **`formats/puz.py`** — wraps pinned pypuz exactly like
  `render/raster.py::_cairosvg()`: lazy import inside a function, ImportError
  mapped to the single missing-extra message (`pip install 'xword[puz]'`);
  no separately mapped OSError form (S8 found the wider package eagerly brings
  lxml/Unidecode, but the locked CLI contract remains one error). Maps
  width×height/solution/blocks/circles/rebus/title/author/clues onto `Board` per
  §9.1; source fields without a
  Board home (copyright etc.) land on `Board.parse_warnings`.
- **`formats/xd.py`** — parser per §9.2 grid charset (`#`/`_` block, `.`
  unfilled, lowercase specials requiring a `Special:` header else parse
  error, `Rebus:` translation), clue syntax (` ~ ` split, `\` join, markup
  strip + aggregate warning, `^Key:` drops), fail-stricts (non-A/D groups,
  uniclues); serializer emits the canonical form (explicit `##` headers,
  Title→Author→sorted keys, circle-then-shaded Special header,
  first-appearance ordinary-rebus digits `1`–`9` (lowercase keys for Special
  rebuses, as required by v3.0) in a sorted `Rebus:` header, Across then Down
  number-sorted, no Notes). Byte-stable and idempotent (`dump == redump`).
- **Parse-drop channel** — `Board` gains an optional `parse_warnings:
  list[str]` (default empty; native/ipuz/exolve never populate it). Only
  `convert` prints these lines (stderr, `-q`-silenceable) — the D7 warning
  policy stays a data-plane concern; `view`/`stats`/`diff` stay silent.
  `convert.metadata_drop_warnings` composes them ahead of its own target-side
  lines.
- **CLI** — `DataFormat` enum gains `xd` and `puz`; help notes that `.puz` is
  read-only. No verb signature changes otherwise.

## Work items

1. [x] **S8 spike (gates everything)** — probe pinned pypuz's read leg on a
   self-made sample set (plain, circled, rectangular, rebus); prototype the
   Board mapping; record the pin version and gotchas in
   [`../xword-spikes.md`](../xword-spikes.md). Best-effort STOP condition
   (spec §9.1): if the read leg fights the model, document the gap and stop —
   that closes the `.puz` half as scoped-out, leaving `.xd` unaffected.
2. [x] **T1 — bytes plumbing + detection** — bytes-first reads, magic slot,
   XD markers, five-format error message; unit coverage in `test_detect.py`.
3. [x] **T2 — `.puz` read** — pyproject `puz` extra (exact pin from S8),
   `formats/puz.py`, registry wiring, CLI enum/read plumbing;
   `TestPuz` in `test_formats.py` over S8 fixtures; missing-extra CLI error
   test; `--to puz` remedy test.
4. [x] **T3 — `.xd` read** — `formats/xd.py` parser + `parse_warnings`
   channel + last-resort detection; charset/clue/fail-strict units in
   `TestXd`; drop-warning assertions through `convert`.
5. [x] **T4 — `.xd` write** — canonical serializer, byte-goldens
   (`tests/golden/*.xd`), idempotence assert, `.xd → native → .xd`
   puzzle-lossless round-trip fixture, bars-fail-strict-toward-xd case.
6. [x] **T5 — composition & regression** — cross-format compositions
   (`.puz → native → ipuz`, `.xd ↔ ipuz/exolve`), full
   `make test-xword`, `make xword-parity` (expect unchanged baseline),
   `make test` (engine untouched; suite must stay green).
7. [x] **T6 — bookkeeping in the same change** — move the
   [`../xword-status.md`](../xword-status.md) Later-work row to done, flip
   this plan's Status line, tick the checklist; no engine goldens change.

T2–T4 can land as separate commits after T1; T1 alone ships nothing user-visible
(the magic slot errors until T2 exists).

## Verification

- New: `pytest` units per tranche above (target ≥ 25 new cases across
  detect/formats/convert/cli), two `.xd` byte-goldens, one round-trip fixture.
- Regression: `make test-xword` fully green (raster skips unchanged);
  `make xword-parity` baseline unchanged; `make test` green (no Prolog delta).

## Acceptance

- `xword-dl`-style `.puz` files view, convert, render, diff — read-only;
  `--to puz` fails with the kotwords remedy named.
- `.xd` output is byte-reproducible across runs and machines (D6), idempotent,
  and round-trips puzzle-losslessly through native minus warned drops.
- Bars fail-strict toward `.xd`, naming ipuz/Exolve as carriers; `.puz` has no
  target-side fidelity path because every write request takes the read-only
  kotwords offload. Every drop warns individually on stderr with stdout untouched.
- Detection never mis-files JSON/Exolve/plain-text as `.xd`; `--from` always wins.
- Base install (no extras) keeps working: raster skips unchanged, pypuz absent
  yields the one distinct missing-extra error.

## Risks

| Risk | Mitigation |
|---|---|
| pypuz API drift or read-leg gaps | exact version pin; S8 gate before any code lands; STOP condition documented |
| implicit-header `.xd` false positives on arbitrary text | last-resort ordering after all markers; strict section grammar; explicit negative tests |
| rebus token assignment ambiguity | first-appearance top-left scan is total and deterministic; ordinary rebuses use digits `1`–`9` then fail strict, Special rebuses use the first collision-free lowercase key; sorted `Rebus:` header pins emit |
| lowercase specials without `Special:` header | hard parse error (spec §9.2), not a guess |

## Post-implementation mapping decisions (2026-08-23)

- XD `Special: shaded` is binary and carries no hue, so read normalises it to
  Board's canonical `color: "gray"`; a different Board hue fails strict on
  write rather than being silently recoloured.
- Upstream v3 requires a lowercase grid key when one cell is both Special and
  rebus. Canonical emit therefore allocates the first collision-free lowercase
  key for that case while retaining first-appearance digits for ordinary rebuses.
