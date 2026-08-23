# `xword print` delivery plan

**Status:** COMPLETE (2026-08-23). Implements xword-spec **D15**, §6.6, and
AC-PRINT-1–10. Backend and delivery evidence:
[`../research/xword-print-design-2026.md`](../research/xword-print-design-2026.md).

## Outcome

Ship a Linux x86-64-only `xword print` command that composes a deterministic,
physical-page PDF worksheet and optional answer key through exact-pinned
`weasyprint==69.0`. Preserve `render --to pdf` byte-for-byte and keep the base
install free of print dependencies.

The first implementation supports:

- A4/Letter, portrait/landscape, symmetric `8`–`25` mm margins;
- ordered `worksheet` and `answer-key` sections;
- the classic monochrome theme and exact bundled DejaVu Sans;
- two-column portrait and three-column landscape clue flow; and
- native/ipuz/Exolve/`.xd`/read-only `.puz` inputs through the existing Board.

Out of scope: macOS, Windows, non-x86-64 Linux, additional distro
certification, G2, printer discovery/spooling, user CSS, additional themes,
grid/clues/review templates, tagged/archival/press PDF, and changes to the
Prolog engine or current render path.

## Architecture

`xword.printing` is one deep module. Its interface is only `PrintSpec`, its
three enums, and `print_pdf(Board, PrintSpec) -> bytes`. The CLI and most tests
use that same seam.

```text
input bytes -> existing parse_board -> Board
                                   + PrintSpec
                                        |
                                        v
             xword.printing (semantic projection, grid policy,
             trusted document, font, pagination, backend, metadata)
                                        |
                                        v
                                   PDF bytes -> CLI write
```

Implementation may use private `_document` and `_backend` files inside the
package for locality, but they do not become caller-facing interfaces. There is
one PDF backend, so no adapter/port abstraction is added. WeasyPrint owns text
shaping, columns, physical pages, font subsetting, and PDF creation; no private
box-tree interface is used.

The print document calls existing `board_geometry()` and embeds existing
`grid_svg()` inline. Print-owned CSS overrides screen colours/font and adds
per-cell shade selectors without changing renderer defaults or goldens. The
worksheet projection clears non-prefilled letters before that call; the answer
key validates and retains all letters. Title/author are read directly from
Board because `BoardGeom` intentionally carries title only.

## Delivery tranches

### T0 — lock specification and plan

- [x] Record D15 and the complete command/template/platform contract in
  [`../xword-spec.md`](../xword-spec.md) §6.6.
- [x] Resolve all twelve G1 product decisions, including exact defaults,
  legibility floors, text baseline, `[print]` packaging, and upgrade policy.
- [x] Link this plan and move the tracker to “specification/plan complete;
  implementation not started.”

Commit: documentation only; no production dependency or command yet.

### T1 — dependency, platform, and font foundation — complete

Files:

- `xword/pyproject.toml`, `xword/uv.lock`;
- `xword/src/xword/printing/__init__.py`;
- `xword/src/xword/printing/_backend.py`;
- `xword/src/xword/printing/assets/DejaVuSans.ttf` and `FONT-LICENSE.txt`;
- focused `xword/tests/test_print.py` cases.

Work:

1. Add `[project.optional-dependencies].print = ["weasyprint==69.0"]`; add
   exact `pypdf==6.16.1` to the development inspection path only; regenerate
   and review the lock. Do not alter `[raster]`.
2. Add `Paper`, `Orientation`, `PrintSection`, frozen `PrintSpec`, and all
   default/range/duplicate validation from §6.6.1.
3. Package the exact probed DejaVu Sans 2.37 bytes and licence; assert the
   SHA-256 at test time and before backend use so a packaging error cannot
   silently fall back to a host font.
4. Implement the Linux x86-64 gate and lazy `_weasyprint()` import. Map
   `ImportError` to the `xword[print]` install hint; map native-library
   `OSError` to Pango/HarfBuzz/Fontconfig package guidance and the pinned
   upstream install page.
5. Implement the data-only resource fetcher. It accepts the one expected font
   data resource and rejects every other scheme/resource.

Gate: base-environment imports/tests prove `weasyprint` is absent from
`sys.modules`; font digest/licence/package-resource tests pass; simulated
missing-extra/native-library/unsupported-platform messages match the spec.

### T2 — semantic document and G3 visual gate — complete

Files:

- `xword/src/xword/printing/_document.py`;
- `xword/src/xword/printing/__init__.py` (`print_pdf` implementation);
- self-made fixtures under `xword/tests/fixtures/print/`;
- deterministic source golden and a small reviewed raster set under
  `xword/tests/golden/print/`.

Work:

1. Project Board into worksheet/answer-key content without adding a public
   page model. Validate solved-state, supported Unicode/bidi/font cmap,
   section order, and grid/rebus physical-fit rules before backend output.
2. Generate trusted semantic HTML/CSS with title/byline policy, section page
   breaks, A4/Letter/orientation/margins, grid-plus-clues versus grid-only
   fallback, two-/three-column clue flow, keep-together anchors, long-token
   wrapping, and final-page balancing.
3. Embed `grid_svg()` inline. Apply print-only CSS for bundled typography,
   monochrome colours, bars/circles, and Board shade presence; assert existing
   master SVG and HTML goldens are unchanged.
4. Render through WeasyPrint using the confined fetcher and deterministic
   metadata. Return complete PDF bytes; never write inside the module.
5. Run the G3 matrix before CLI wiring: 15/17/21 and rectangular grids;
   blank/partial/solved/prefilled; missing, numerous, multiline, overlong, and
   unbreakable-token clues; title-less/titled/authored; circles/bars/rebus/
   shading; every supported text block; both papers and orientations; each
   template/combined document. Inspect structural output and every retained
   raster baseline. If a normative legibility/fidelity rule cannot be met,
   amend the spec deliberately; do not hide it with fixture-specific CSS.

Gate: AC-PRINT-2–7 and AC-PRINT-9 pass through the module interface. The source
golden is byte-identical, every clue anchor occurs once/in order, ordinary clue
items do not split, page boxes/resources/metadata match, and reviewed rasters
show no clipping or illegible grid/text. The bounded explicit planner remains
unused unless a new failure meets the original G1 branch condition; G2 is not
part of this plan.

### T3 — CLI integration — complete

Files:

- `xword/src/xword/cli.py`;
- CLI/subprocess cases in `xword/tests/test_cli.py` and `test_print.py`.

Work:

1. Add command and enums exactly as §6.6.1; reuse `_read_input`, format
   detection, and Board parsing.
2. Reject binary-to-TTY and unsupported platforms before importing the backend.
3. Generate bytes fully before stdout/`--out`; map domain errors through the
   existing `main()` path. Do not add `--to`, `--blank`, `--theme`, CSS/backend
   options, or printer controls.
4. Cover file/stdin, every option/default, repeat-section ordering and errors,
   redirected stdout, `--out`, missing/partial answer key, parse/backend failure
   before output creation, help, and the distinct optional dependency errors.

Gate: AC-PRINT-1 and AC-PRINT-8 pass in base and print-extra environments;
base command help/version startup and every existing verb remain unchanged.

### T4 — clean-environment matrix, regression, and handoff — complete

1. Promote the ignored G1 Noble recipe into a maintainable test/CI recipe that
   installs the Ubuntu 24.04 LTS native prerequisites, then runs with network
   disabled during rendering. Do not commit the downloaded rootfs or generated
   PDFs.
2. Run the canonical matrix twice in-process and in two fresh processes;
   compare page count, semantic layout signature, same-stack PDF SHA-256, page
   boxes, text order, fonts, vector/image resources, and metadata.
3. Measure cold backend import, base CLI startup, render/write duration, PDF
   size, and native install burden against the G1 baseline. Record material
   regressions in the plan/status rather than silently accepting them.
4. Run base `make test-xword`, print-enabled
   `uv run --directory xword --extra print pytest`, `make xword-parity`,
   `make test`, `git diff --check`, and a final diff review.
5. Update README usage/dependencies only when the command exists; mark Phase 4,
   this plan, and `xword-status.md` complete in the same implementation change.

Gate: AC-PRINT-1–10 all pass. Only then is Linux x86-64 `xword print`
implemented. macOS/Windows/other-architecture work remains a separately
commissioned compatibility tranche with its own clean-environment matrix.

## Completion record (2026-08-23)

All four implementation tranches and AC-PRINT-1–10 passed. The maintained
[`verify-print-noble.sh`](../../xword/scripts/verify-print-noble.sh) recipe uses
the preserved SHA-verified Ubuntu 24.04 rootfs, warms exact-pinned Python
dependencies separately, then disables networking for two complete print/CLI
matrix runs and two fresh CLI compositions. Both fresh PDFs and their pypdf
structural signatures compare byte-for-byte. The clean result was 92 passed
with one expected skip for the unrelated, uninstalled CairoSVG raster extra on
each run.

Final regression results were 311 passed for both `make test-xword` and the
explicit print-enabled pytest command; the isolated base environment passed
263 with 48 optional-extra skips; and the native battery passed all 562 plunit
instances plus goldens and CLI contracts. `make xword-parity` retained its
pre-existing best-effort result: Exolve byte-identical and ipuz different only
in JSON formatting (the harness therefore exits 1 by design when showing that
diff). The structural engine cross-check in the xword suite remains green.

Production measurements use five fresh imports/startups and five compositions
of the normative 15×15, 108-clue flow board:

| Measurement | Host | Ubuntu 24.04.4 bwrap | G1 comparison |
|---|---:|---:|---|
| cold backend import, mean (range) | 0.421 s (0.419–0.423) | 0.229 s (0.219–0.250) | unchanged from 0.429–0.445 s host / 0.208–0.239 s Noble |
| base CLI startup, mean (range) | 0.098 s (0.094–0.103) | 0.110 s (0.105–0.117) | better than the 0.16 s probe baseline |
| complete `print_pdf`, mean (range) | 0.797 s (0.713–1.112) | 1.021 s (0.975–1.178) | higher than G1's 0.412 s render + 0.061 s PDF-write means because production measures a 15×15 grid, validation, metadata, and both backend stages together |
| filesystem write, mean (range) | 0.000042 s (0.000036–0.000054) | 0.001725 s (0.000077–0.008272) | negligible; complete bytes are built before this step |
| output size | 15,675 bytes | 15,649 bytes | below G1's 19,565–21,201-byte range; native-stack byte differences remain expected |

The clean native prerequisite burden remains the measured 44 packages / 28.6
MB from G1 because the promoted recipe installs the same package set. Native
CSS columns passed; neither the bounded planner nor G2 was used. The three
reviewed production rasters show the answer-key circle/rebus, worksheet bars,
and worksheet shading without clipping or illegibility. No spec correction was
required. `render --to pdf`, its CairoSVG dependency, implementation, and
goldens were untouched.

## Test inventory

| Layer | Primary assertions |
|---|---|
| `PrintSpec` | enum/default equality, decimal margin range/precision, section order/duplicates, immutable/hashable values |
| Projection | prefilled policy, solved requirement, metadata omission, clue/enum ordering, decoration/shade/rebus preservation, Unicode rejection |
| Trusted source | one byte-golden per orientation/section shape; no file/network URL; exact data font and deterministic ids/anchors |
| PDF structure | magic, MediaBoxes, page/order signature, CID subset/font file, vector paths/no grid image, selectable corpus, deterministic Info/trailer |
| Pagination | two/three columns, every marker once/in order, heading keep-with-next, ordinary item atomicity, oversized-item continuation, no out-of-box word |
| Visual | grid+clues, grid-only fallback, answer key, continuation page, rectangular/decorated/rebus/shaded/text-corpus snapshots |
| CLI | defaults/options, streams/out, TTY/platform gates, lazy extra/native errors, failure-before-write, help |
| Regression | existing render goldens and optional-extra behavior unchanged; xword/parity/engine suites green |

Tests should prefer `print_pdf()` outcomes over private implementation state.
The deterministic-source golden and fetcher units are the two intentional
internal-seam checks because they directly police backend security and source
nondeterminism.

## Risks and stop conditions

| Risk | Mitigation / stop |
|---|---|
| CSS multi-column behavior regresses under the exact pin | Keep pin exact and full signature matrix. If ordinary flow/font/PDF still pass but columns fail, permit the one bounded explicit planner from G1; otherwise amend/fail the tranche. |
| Native library variation changes PDF bytes | Guarantee bytes only for the identical stack; assert semantic/page/resource contracts across the supported reference stack. |
| Font asset omitted or silently substituted | Package-resource + digest assertion, data-only fetcher, embedded subset/corpus inspection, no host-family fallback. |
| Very large/rectangular/rebus grid breaches legibility | Deterministic grid-only fallback then fail at §6.6 floors with paper/orientation remedy; never auto-shrink below them. |
| WeasyPrint/native install burden grows | Lazy extra, clean Noble measurement, exact pin, deliberate upgrade rerun; base install/startup stays independent. |
| Unsupported platforms appear to work accidentally | Enforced Linux x86-64 gate until a separate platform matrix and spec amendment land. |

## Commit sequence

1. `docs(xword): specify page-oriented print`
2. `build(xword): add pinned print backend and font`
3. `feat(xword): compose deterministic print PDFs`
4. `feat(xword): add print command`
5. `docs(xword): complete print delivery`

Each implementation commit must leave its focused tests green. T2 may remain
one commit even if its private files are internally split: callers still see
one deep module interface.
