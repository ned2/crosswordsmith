# `xword print` design research — page-oriented crossword PDF

**Status:** research and adversarial architecture review, with **G1 passed** on
2026-08-23 for an initial Linux x86-64 support guarantee. The exact-pinned
backend, font, PDF structure, and CSS-column matrix passed on the development
host and in a clean Ubuntu 24.04 LTS environment. macOS, Windows, and other
architectures are explicitly outside the initial guarantee and may be enabled
after separate verification. This is an evidence base for a future
specification and delivery plan, not an approved implementation plan. It covers
PDF composition only: `xword print` would create a print-ready PDF file or byte
stream; it would **not** discover printers, open a print dialog, or spool a job.

**Method:** local source/spec/history inspection; independent UX, pagination,
and backend reviews; official product documentation; upstream library
documentation and versioned source; and a pinned host plus clean-environment
backend probe. All web sources were accessed 2026-08-23.

**Evidence levels:** **P1** = primary specification/source, implementation
inspection, or local probe; **P2** = owner documentation; **I** = inference from
cited evidence; **R** = recommendation to be decided in the future spec.

## Executive verdict

1. **A separate `xword print` command remains the cleanest surface (R).** The
   existing `render` command creates a tightly bounded visual artefact in SVG,
   HTML, PNG, or PDF. Print composition instead owns physical paper, margins,
   document sections, typography, clue flow, and pagination. Mature crossword
   tools also distinguish image/SVG export from printing or PDF composition.

2. **The original per-page SVG design is feasible, but should not yet be
   ratified (P1/I).** This pipeline works:

   ```text
   Board + PrintSpec
       -> PrintDocument(Page, Page, ...)
       -> one physical-size SVG per page
       -> CairoSVG per page
       -> pypdf assembly
       -> PDF bytes
   ```

   Pinned probes preserved vector content, exact A4/Letter page boxes, page
   order, selectable text, and same-environment byte determinism. The catch is
   architectural, not PDF conversion: it makes crosswordsmith own wrapping,
   font metrics, pagination, headers, and continuation rules, while CairoSVG's
   official documentation calls its font support weak and says it cannot load
   bundled fonts through `@font-face`.

3. **WeasyPrint 69.0 passes G1 for Linux x86-64 (P1/R).** Eight A4/Letter,
   portrait/landscape, two-/three-column cases retained exact page boxes, vector
   grids, selectable bundled-font text, complete unsplit clue flow,
   deterministic metadata, and byte-identical PDFs in-process and across fresh
   processes. A clean Ubuntu 24.04 LTS x86-64 run reproduced every page count
   and semantic layout signature from the Ubuntu development host. The initial
   support guarantee is Linux x86-64 with the documented native libraries;
   macOS, Windows, and other architectures remain later enablement work. The
   CSS-column failure branch and G2 were not needed.

4. **Do not freeze `PrintDocument(Page...)` as a public model in the
   specification (R).** That model is natural only if crosswordsmith owns pagination. The
   stable external seam can be smaller:

   ```python
   print_pdf(board: Board, spec: PrintSpec) -> bytes
   ```

   `PrintSpec` contains product policy, never CairoSVG/WeasyPrint knobs. A
   semantic `PrintContent`, paginated `PrintPlan`, or backend document can remain
   internal until two implementations or a caller actually justify exposing a
   seam.

5. **A polished first release should be template-led, not flag-matrix-led (R).**
   Start with a blank solver worksheet and an explicit answer key; support A4
   and Letter, deliberate orientation and margins, title/byline, deterministic
   clue continuation, and a monochrome print theme. Defer arbitrary CSS and
   aggressive “fit everything on one page” scaling.

## 1. Evidence: what exists locally

### Current rendering path

The implemented path is:

```text
Board -> BoardGeom -> one tightly sized master SVG -> CairoSVG -> one-page PDF
```

- [`render`](../../xword/src/xword/cli.py) accepts `svg|html|png|pdf`; its PDF is
  a conversion of the same master SVG, not a paper template. **P1**
- [`master_svg()`](../../xword/src/xword/render/svg.py) puts title, grid, and two
  clue columns on one SVG viewport whose height grows with content. It uses
  fixed character-count wrapping and fixed pixel constants. **P1**
- [`grid_svg()`](../../xword/src/xword/render/svg.py) already provides a reusable
  vector grid-only artefact. **P1**
- [`raster.to_pdf()`](../../xword/src/xword/render/raster.py) lazily calls one
  `cairosvg.svg2pdf()` conversion and retains the existing missing-extra versus
  missing-system-Cairo error split. **P1**
- The current render contract deliberately goldens SVG/HTML but only checks
  PDF/PNG structure, because installed host fonts can change output across
  machines ([spec testing policy](../xword-spec.md#11-testing)). **P1**

### Model gaps that matter to print

- `Board.meta` can carry `title` and `author`, but `BoardGeom` carries only the
  title. A print header cannot be built faithfully from the present geometry
  alone. **P1**
- `ClueEntry` collapses clue and enumeration into one display string. A page
  composer needs structured number, direction, clue, and enumeration so it can
  lay out, continue, test, and later support review forms without parsing its
  own display text. **P1/I**
- `Cell` records `prefilled` and source style, but `GeomCell` omits both. It does
  retain circles, bars, numbers, and rebus text. A print fidelity policy is
  therefore required before reusing `BoardGeom` wholesale. **P1**
- The `Board` contract has no common copyright/publisher/preamble model. A first
  release can promise title/byline, but must not silently imply that other
  source metadata will appear. **P1/I**
- The breadth tracker correctly labels print/PDF breadth as **unspecified**;
  the earlier proposal mentions paper size, margins, grid/clue splits, a
  blank-plus-solution document, and CSS, but supplies no layout or fidelity
  contract ([tracker](../xword-status.md),
  [proposal](../plans/xword-breadth-expansion.md)). **P1**

**Inference:** print should reuse grid semantics and drawing, but it needs its
own semantic projection. Extending the current screen-oriented `BoardGeom` with
paper policy would make that module shallower and couple existing render
goldens to print work.

## 2. Evidence: established crossword print patterns

### Product surface

- Exet offers “Print or download PDF” separately from “Download grid image SVG,”
  with solved and unsolved forms of each
  ([official README](https://github.com/viresh-ratnakar/exet#downloading-exolve-or-puz-or-ipuz-files)).
  **P2**
- Exolve exposes a print panel with page size, margins, orientation, columns,
  font size, grid-only, clues-only, and ink-saving choices
  ([official printing documentation](https://github.com/viresh-ratnakar/exolve#printing)).
  **P2**
- CrossFire distinguishes PNG image export from paper-scaled Print commands and
  includes a named NYT-submission form
  ([official guide](https://beekeeperlabs.com/crossfire/docs/index.html#export-and-print)).
  **P2**

**Inference:** `render --to pdf` and `print` are not duplicates. One exports a
visual surface; the other composes a physical document. The help text must say
that `print` writes PDF rather than sending anything to a printer.

### Document forms

- Crossword Compiler distinguishes puzzle, solution, numbered solution, clues,
  and clues-with-answers, and can put selected forms on separate pages
  ([official printing help](https://crossword-compiler.com/en/help/html/printingthepuzzle.htm)).
  **P2**
- Exolve provides whole-puzzle, grid-only, and clues-only layouts; clues-only is
  not implemented as a simple hide-grid toggle—it changes column behavior
  ([official printing documentation](https://github.com/viresh-ratnakar/exolve#printing)).
  **P2**

**Inference:** “solution” is ambiguous. A solved grid answer key is not the same
document as clues-with-answers. Likewise, grid-only and clues-only are named
templates with their own layout, not Boolean visibility switches.

### Page and flow behavior

- Exolve uses newspaper-like two- or three-column layouts, balances clue
  columns, searches for a largest one-page font in `Auto` mode, and documents
  spill failures at large manual sizes
  ([official printing documentation](https://github.com/viresh-ratnakar/exolve#printing)).
  **P2**
- Crossword Compiler can print a solution separately and warns before shrinking
  oversized grids to fit paper
  ([official printing help](https://crossword-compiler.com/en/help/html/printingthepuzzle.htm)).
  **P2**
- CSS Paged Media treats page size, orientation, margins, page areas, and margin
  boxes as document-level concepts
  ([W3C CSS Paged Media Level 3](https://www.w3.org/TR/css-page-3/)). **P1**

**Inference:** automatic one-page fit is a real layout algorithm with legibility
trade-offs, not a cheap scale flag. A safe first version should paginate clues
once minimum cell and clue-font sizes are reached.

### Typography and print styling

- Exolve offers an ink-saver treatment rather than blindly reusing screen block
  fills. Crossword Compiler exposes grid and clue typography plus physical
  square sizing. **P2** (same official printing sources above)
- The current `xword` SVG uses blue clue/cell numbers and a host font stack.
  Those are screen choices, not an established print theme. **P1**

**Inference:** typography and monochrome decoration are structural print policy.
Prefer a named, controlled theme. Arbitrary CSS can alter metrics, break
pagination, reference external resources, and destroy determinism.

## 3. Backend evidence and decision gate

### Option A — paged HTML/CSS through WeasyPrint (recommended first spike)

WeasyPrint describes its layout engine as designed for pagination and writes a
multi-page PDF directly
([official overview](https://doc.courtbouillon.org/weasyprint/stable/),
[individual-page interface](https://doc.courtbouillon.org/weasyprint/stable/first_steps.html#rendering-individual-pages)).
It provides:

- physical page size/orientation/margins through `@page`
  ([official example](https://doc.courtbouillon.org/weasyprint/stable/common_use_cases.html#adjust-document-dimensions));
- page selectors, margin boxes, counters, running content, and page breaks
  ([supported paged-media features](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#css-paged-media-module-level-3));
- `@font-face` with automatic embedding/subsetting, backed by Pango/Fontconfig
  ([font support](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#fonts)); and
- vector SVG images in the PDF, allowing reuse of `grid_svg()`
  ([HTML image support](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#html)).

The gate is not optional: WeasyPrint documents only simple multi-column support,
says constrained heights and explicit column breaks have limitations, and says
column pagination/overflow are not seriously tested
([multi-column support](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#css-multi-column-layout-module)).
Its page break-avoidance guarantees do not extend uniformly to columns
([fragmentation support](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#css-fragmentation-module-level-3-4)).

It is also a larger optional native stack: current documentation lists Pango,
Fontconfig-related libraries, CFFI, fontTools, Pillow, and several HTML/CSS
packages
([installation requirements](https://doc.courtbouillon.org/weasyprint/stable/first_steps.html#installation)).
WeasyPrint deliberately versions like a browser and warns that a major upgrade
can change rendering, so the chosen version and bundled font must be exact-pinned
and upgrades visually reviewed
([versioning policy](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#versioning)).

### Option B — one SVG per page, CairoSVG, then pypdf (proven fallback)

CairoSVG's public interface converts one SVG tree into one finite surface; it
does not expose multi-page composition
([2.9.0 surface source](https://github.com/Kozea/CairoSVG/blob/2.9.0/cairosvg/surface.py#L72-L132)).
Raw Cairo has multi-page PDF calls, but reaching through CairoSVG internals or
redrawing directly to Cairo would abandon the existing stable renderer seam
([Cairo PDF surface documentation](https://www.cairographics.org/manual/cairo-PDF-Surfaces.html)).

The per-page route is nevertheless technically sound:

- CairoSVG supports physical units and vector PDF output
  ([official documentation](https://cairosvg.org/documentation/),
  [SVG support](https://cairosvg.org/svg_support/#units)).
- A pinned `cairosvg==2.9.0` probe produced exact page boxes: A4
  `595.275591 x 841.889764 pt`, Letter `612 x 792 pt`. **P1**
- pypdf's documented `PdfWriter.append()`/`write()` path clones page object
  graphs rather than rendering them
  ([official merge documentation](https://pypdf.readthedocs.io/en/latest/user/merging-pdfs.html),
  [6.16.1 writer source](https://github.com/py-pdf/pypdf/blob/6.16.1/pypdf/_writer.py#L478-L533)).
  A pinned `pypdf==6.16.1` probe retained page order, heterogeneous page boxes,
  vector paths, and selectable text. **P1**
- Separate-process probe runs were byte-identical and added no dates or file ID.
  pypdf's fresh-writer metadata is a static producer; its optional identifier
  generator should not be called
  ([6.16.1 writer source](https://github.com/py-pdf/pypdf/blob/6.16.1/pypdf/_writer.py#L235-L252)).
  **P1**

The blocker is font policy. CairoSVG says its text/font support is poor, uses
installed system fonts, lacks advanced shaping, does not support RTL/vertical
scripts, and cannot reference a bundled font using `@font-face`
([official font documentation](https://cairosvg.org/documentation/#text-and-fonts)).
Consequently, fixed character-count wrapping is not acceptable for polished
print. This option needs accurate metrics plus one of: a supported font
provisioning story, text-to-path conversion, or an explicitly host-dependent
output contract.

### Decision rule

The font acceptance criterion is the first fork. If v1 explicitly accepts the
current host-font policy—same-environment determinism with cross-machine visual
variation—CairoSVG plus pypdf is the smallest proven extension of today's
stack. If polished, reproducible typography with a bundled font is required,
CairoSVG is not yet viable without a new platform-specific font-registration or
text-to-path layer; that is why this review recommends the WeasyPrint gate
first.

Use **WeasyPrint** if the real fixture matrix proves stable clue pagination,
keep-together behavior, embedded fonts, vector grid content, and acceptable
installation on supported platforms. If general page flow passes but CSS
columns fail, test a small domain planner that assigns clue groups to explicit
page/column containers while WeasyPrint retains shaping and PDF output. Do not
depend on WeasyPrint's private box tree; upstream reserves internals from its
compatibility promise
([interface stability policy](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#api-stability)).

Choose **per-page SVG + CairoSVG + pypdf** only if WeasyPrint's flow or install
gate fails and a fallback spike proves bounded pagination and the font policy.
ReportLab is a further fallback with page templates, frames, paragraphs, and
registered TrueType fonts, but it would introduce a second drawing/style model
instead of reusing the existing SVG
([official user guide](https://docs.reportlab.com/reportlab/userguide/)).

## 4. Recommended module and command shape

### The deep module

The print module should hide parsing-independent document policy, section
composition, page geometry, clue flow, typography, backend setup, metadata, and
error mapping behind a small interface:

```python
@dataclass(frozen=True)
class PrintSpec:
    paper: Paper
    orientation: Orientation
    sections: tuple[PrintSection, ...]
    margin: PhysicalLength
    theme: PrintTheme = PrintTheme.classic

def print_pdf(board: Board, spec: PrintSpec) -> bytes: ...
```

This is illustrative, not a frozen interface. Values should be enums/value
objects, not strings or backend options. Page `dpi`, pixel output size, CSS,
Pango configuration, PDF writer flags, and dependency imports are
implementation details.

The implementation can have internal stages:

```text
Board -> PrintContent (structured metadata, cells, clues)
Board + PrintSpec -> trusted semantic document
trusted document -> pinned backend -> PDF bytes
```

Only add an application-owned `PrintDocument(Page...)` if the selected layout
strategy actually computes pages. With WeasyPrint-owned pagination, such a
public model would be fictional indirection. With hand SVG, it becomes a useful
result carrying physical page boxes and placed fragments, and is the right
place for bounds invariants.

### CLI surface

Recommended semantics:

- `xword print` writes one print-ready PDF; it never spools.
- It has no `--to`: PDF is the command's output type.
- It keeps `--from`, stdin/file input, stdout/`--out`, binary-to-TTY refusal,
  lazy optional-dependency errors, and write-only-after-success conventions.
- The default form is a blank solver worksheet. An answer key is explicit.
- Ordered document forms use **section** or **template** terminology, not
  “sheet”: a clue-heavy worksheet can span multiple physical pages.
- Arbitrary `--css`, CairoSVG scale/dpi, grid-only/clues-only Booleans, and a
  combinatorial solved/blank flag matrix stay out of v1.

Illustrative, unresolved syntax:

```console
xword print puzzle.ipuz --paper a4 --out puzzle.pdf
xword print puzzle.ipuz --section worksheet --section answer-key --out pack.pdf
```

`worksheet`, `answer-key`, `grid`, `clues`, and any future `review` form are
named templates with complete semantics. Repetition order, duplicate handling,
and defaults must be specified before implementation.

## 5. Hidden requirements and interface traps

| Concern | Required contract before implementation |
|---|---|
| Blank worksheet | Decide whether `prefilled` letters remain. Current `--blank` removes every letter, which may be wrong for a solver handout. |
| Answer key | Decide whether a partial board fails, prints its current state, or visibly marks unknown cells. Do not call a partial grid a solution silently. |
| Clue structure | Keep number, direction, clue, and enumeration separate; preserve clue order and render each exactly once. |
| Missing clues | Follow “invent nothing”: choose a defined number/enumeration presentation or fail a template that requires clue text. |
| Metadata | Include title and author/byline when present; define title-less behavior. Copyright/preamble are out unless the Board contract is extended separately. |
| Decorations | Define print mappings for bars, circles, rebus, prefilled cells, and source shading/style. Preserve structural distinctions in monochrome. |
| Colors | Do not inherit the blue screen palette accidentally. Define black/white/gray and an optional controlled ink-saver theme. |
| Grid sizing | Set minimum physical cell size and number/letter sizes. Scale down only to those limits; then change layout, paginate, or fail clearly. |
| Rectangular/large grids | Test portrait and landscape; do not assume the native square constraint because ipuz/Exolve/`.xd` can feed rectangular boards. |
| Clue pagination | Define reading order, Across-to-Down transition, column balancing, repeated headings, clue-item keep-together, overlong-token handling, and continuation pages. |
| Fonts/scripts | Pick the supported script/glyph corpus. Both CairoSVG and WeasyPrint document bidi/RTL limits; a bundled license-cleared font does not by itself add bidi layout. |
| Accessibility | Decide whether selectable text is sufficient for v1. Tagged PDF/PDF-UA is a separate feature and should not be implied. |
| PDF metadata | Title/author may be copied deterministically. Do not add current timestamps or generated IDs. |
| Security | Generate trusted HTML/SVG/CSS only; disable network and arbitrary file fetching. A future user-CSS hook requires a separate threat and determinism design. |
| Terminology | “Print” means compose PDF; “section” may span pages; “answer key” means solved grid, not clues-with-answers. |

## 6. Determinism and compatibility contract

### Recommend guaranteeing

- deterministic section order, clue order, page-size policy, and pagination
  under the exact supported dependency/font environment;
- byte-stable generated semantic source (HTML/CSS/inline SVG or page SVGs);
- exact A4/Letter media boxes and content inside the printable rectangle;
- no timestamps, random identifiers, external references, or locale-derived
  paper defaults;
- stable PDF page count and layout signature for the fixture matrix; and
- no change to existing `render --to svg|html|png|pdf` output or its goldens.

### Do not guarantee initially

- cross-platform PDF byte identity: Cairo/FreeType/Pango/native versions and
  font selection can alter bytes or line breaks;
- arbitrary CSS with stable pagination;
- automatic one-page fit for every puzzle;
- professional press features (bleed, crop marks, CMYK/output intents,
  PDF/X), PDF/A, or PDF/UA; or
- direct printer output.

WeasyPrint explicitly warns that library versions can change rendering and that
system details can leak into results
([versioning](https://doc.courtbouillon.org/weasyprint/stable/api_reference.html#versioning),
[system-information notes](https://doc.courtbouillon.org/weasyprint/stable/first_steps.html#system-information-leaks)).
The contract should therefore name a pinned, supported environment rather than
overstate global byte determinism.

## 7. Gating spikes

### G1 — backend and font gate (must precede the implementation plan)

Build one ephemeral A4/Letter worksheet in an exact-pinned WeasyPrint release,
using existing inline `grid_svg()`, title/byline, a bundled license-cleared font,
and enough clues to force multiple pages.

Pass only if all of these hold:

1. A4/Letter portrait and landscape media boxes are exact within `0.001 pt`.
2. The grid remains vector; clue text remains selectable; the bundled font is
   embedded/subset and covers the chosen glyph corpus.
3. Two- and three-column long-clue fixtures keep every heading/clue once and in
   order, with no clipping or unacceptable splits.
4. Page count and a semantic layout signature repeat in-process, across fresh
   processes, and in the supported CI/container image.
5. Title/author metadata contains no generated date/ID; external network and
   file fetches are disabled.
6. Lazy import, missing dependency/system library errors, startup time, and
   output size are acceptable on the supported platform matrix.

If columns fail but page flow/font embedding pass, test one bounded explicit
page/column planner. If WeasyPrint still fails, record the gap and run G2.

#### G1 result — PASS (2026-08-23)

**Binary verdict:** **PASS for Linux x86-64.** The pinned WeasyPrint result,
including native CSS columns, passed all six criteria on the development host
and in a clean Ubuntu 24.04 LTS x86-64 environment. This verdict does not imply
support for macOS, Windows, Linux on other architectures, or a global
byte-for-byte guarantee. Those platforms require separate verification and
enablement. G2 was not run.

**Pinned recipe and inputs.** The probe was ephemeral under
`scratch/xword-print-g1/` and is intentionally not committed. It loaded the
self-made `sample.ipuz.json` through the existing `Board` parser, took
`Probe Sample` / `S4 Spike` from `Board.meta`, projected a blank geometry, and
embedded existing `grid_svg()` inline. It created 54 synthetic Across and 54
synthetic Down clues with unique start/end anchors and a Latin-script corpus:
`Café naïve façade coöperate — “curly” ‘quotes’ € £ ¥ © ® ™ ✓ № ± × ÷`.
Template constants were a 12 mm margin, 9.5 pt clues, a 58 mm blank grid, and
two or three columns; they are measurements, not proposed product defaults.

The backend was the current release, exact-pinned as `weasyprint==69.0`
([PyPI release](https://pypi.org/project/weasyprint/69.0/),
[upstream release](https://github.com/Kozea/WeasyPrint/releases/tag/v69.0));
the Python inspector was `pypdf==6.16.1`, and structural/raster inspection used
Poppler 26.01.0. `uv --with` supplied both Python pins without editing
`pyproject.toml` or `uv.lock`:

```sh
cp /usr/share/fonts/truetype/dejavu/DejaVuSans.ttf \
  scratch/xword-print-g1/
cp /usr/share/doc/fonts-dejavu-core/copyright \
  scratch/xword-print-g1/FONT-LICENSE.txt
uv run --directory xword \
  --with 'weasyprint==69.0' --with 'pypdf==6.16.1' -- \
  python ../scratch/xword-print-g1/probe.py \
  --output-dir ../scratch/xword-print-g1/run-1 \
  --manifest ../scratch/xword-print-g1/run-1.json
# Repeat to run-2 with --compare ../scratch/xword-print-g1/run-1.json.
```

The bundled resource was Ubuntu `fonts-dejavu-core` 2.37-8build1's
`DejaVuSans.ttf`, SHA-256
`b4c632e3cdf9acc7f28758fb5a323c8524d7fc6660d46904d9b6cbe2809c419c`.
The font's permission grant allows reproduction and distribution; DejaVu
changes are public domain
([upstream DejaVu license](https://dejavu-fonts.github.io/License.html)). The
probe copied the file beside the script, encoded those exact bytes as a `data:`
`@font-face`, and allowed only `data:` through WeasyPrint's `URLFetcher`.
Explicit `file:///etc/passwd` and `https://example.invalid/g1` fetches failed as
disallowed protocols. This exercises a bundled resource, not host-family
lookup, while preventing network and arbitrary file access at the backend
boundary ([69.0 fetcher API](https://doc.courtbouillon.org/weasyprint/v69.0/api_reference.html#weasyprint.urls.URLFetcher)).

**Supported-platform boundary.** The initial `xword print` support guarantee is
**Linux x86-64**, provided WeasyPrint's documented native Pango, Fontconfig, and
HarfBuzz requirements are installed. Ubuntu 24.04 LTS is the clean reference
environment. macOS, Windows, other architectures, and broader distro
certification are deferred; they are neither verified nor implied by this G1
pass.

**Environment.** The exercised host was x86-64 Ubuntu 26.04 LTS, Linux
7.0.0-30, Python 3.14.7 selected by `uv` 0.12.5, Pango 1.57.0,
Fontconfig 2.17.1, and HarfBuzz 12.3.2. The resolved Python stack was pydyf
0.12.1, cffi 2.0.0, tinyhtml5 2.1.0, tinycss2 1.5.1, cssselect2 0.9.0,
Pyphen 0.18.1, Pillow 12.3.0, and fontTools 4.63.0. Upstream's universal wheel
still requires native Pango/Fontconfig/HarfBuzz; its official installation
paths differ across Linux, macOS, and Windows
([69.0 installation guide](https://doc.courtbouillon.org/weasyprint/v69.0/first_steps.html#installation)).

The clean repetition used Bubblewrap 0.11.1 with a SHA-256-verified official
[Ubuntu 24.04 LTS minimal amd64 rootfs](https://cloud-images.ubuntu.com/minimal/releases/noble/release/),
image digest
`d253df493b28c656a526f53b347a0a5c2e1e32ca76d4d576cc17fae50805860b`.
It ran Python 3.12.3, Pango 1.52.1, HarfBuzz 8.3.0, Fontconfig 2.15.0, and
Poppler 24.02.0. Installing the documented native stack added 44 packages and
28.6 MB to that minimal rootfs. The probe's render phase ran with a new network
namespace and `uv --offline`; dependency acquisition was a separate setup step.
No macOS or Windows run was performed, by the explicit support boundary above.

The ignored recovery recipe is:

```sh
bash scratch/xword-print-g1/run-noble-bwrap.sh
```

It exact-pins `weasyprint==69.0`, `pypdf==6.16.1`, `rich==15.0.0`, and
`cyclopts==4.20.0`, then runs the full matrix twice in independent fresh
processes, with two renders per case in each process.

| G1 criterion | Result | Evidence |
|---|---|---|
| 1. Exact A4/Letter boxes | **PASS** | Every page measured A4 `595.275591 × 841.889764 pt` or its landscape transpose, and Letter `612 × 792 pt` or its transpose: all within `0.001 pt`. |
| 2. Vector grid, selectable text, bundled font | **PASS** | All cases had 27 path operators, zero image XObjects/`pdfimages`, selectable Unicode text, and one Unicode CID TrueType subset `JWBOUT+G1-Bundled-DejaVu` with an embedded font file. Every declared corpus character extracted correctly. |
| 3. Complete ordered two-/three-column flow | **PASS** | All 108 clue start/end markers and both headings occurred exactly once and in visual order. Start/end anchors stayed on the same page and column; Poppler found no word outside any MediaBox. All 49 host rasterized pages plus a representative clean-Ubuntu raster were visually inspected with no clipping, orphan heading, illegible clue text, or unacceptable split. |
| 4. Repeatable page count/layout signature | **PASS** | Each case repeated twice per process and across two fresh processes on both the host and clean Ubuntu 24.04 environment. PDFs were byte-identical within each environment; all page counts and semantic layout signatures also matched between environments. Native-stack differences changed PDF bytes between environments, so no cross-environment byte claim is made. |
| 5. Deterministic metadata and confined resources | **PASS** | Info contained only deterministic Title `Probe Sample`, Author `S4 Spike`, and Producer `WeasyPrint 69.0`; no CreationDate, ModDate, trailer ID, URI, launch action, XMP, or metadata stream appeared. The data-only fetcher rejected file and HTTPS. |
| 6. Import/failure/performance/install burden | **PASS** | Host measurements were acceptable: backend import 0.429–0.445 s in fresh Python processes; base `xword --version` 0.16 s; render mean 0.412 s/case; PDF write mean 0.061 s; 19,593–21,201 bytes/PDF. A clean-cache pinned install took 1.17 s, 62 MB peak RSS, and 68 MB cache. Clean Ubuntu imports took 0.208–0.239 s, PDFs were 19,565–21,175 bytes, and the native stack added 44 packages/28.6 MB. Isolated Python produced `ModuleNotFoundError`; simulated missing native loading produced WeasyPrint's install links plus `OSError: cannot load library`. This is acceptable for the declared Linux x86-64 support boundary; macOS/Windows burden is deferred rather than claimed. |

**Host matrix measurements.** Each case was rendered twice per process. The
table shows the first PDF; the second in-process and fresh-process PDF was
byte-identical in all eight cases.

| Case | Pages | Bytes | PDF SHA-256 | Semantic layout SHA-256 |
|---|---:|---:|---|---|
| A4 portrait, 2 columns | 6 | 20,553 | `76b5054afeca0f6a96824b5f8b45704f9244ee290aac6ad876296ac1df342fbe` | `a3fb615fda97e26d1c13628673e2d3ded4ae7b58503b2474465d895f08ce00b8` |
| A4 portrait, 3 columns | 5 | 20,580 | `ec215035071e5ad9593542bb8c88924f31d3f9f78fa43ffc600ac50538d2f925` | `63f81df7cdfec9315ba6be0a2ba950f6e75c6a4f570b2f49eaacc549d66797fd` |
| A4 landscape, 2 columns | 7 | 20,309 | `22174d14e6753d53b7344307df81dc5c5d060d73612edecb8dbbb308a2547354` | `0f2bff8d9209f84c580a41adf1cfff84a9b892472a1f7d1f222aad7e48375e42` |
| A4 landscape, 3 columns | 6 | 19,862 | `55da46769ba956f11bc568bf551f2714900c0451616450d90d878156e74b3e9b` | `0bac88042ab92fd5965e1308d3207c466dea1fc68a0af691af6dfdcfce14693c` |
| Letter portrait, 2 columns | 6 | 20,569 | `231da4690a8bfa0cbd1dba4755019354c1db9571b9665bda12dbe9a5dc37829e` | `0e9f3758425e077b10b694d552fc4ace51c6301949858763917e43ae6915c538` |
| Letter portrait, 3 columns | 6 | 21,201 | `735ef0b189db099cdaf9c56c57d899a7ae6417fb069777b27af416fe98a02bfc` | `723d785a98f7ac0a5ce1819f1a92d044e905da3e9906348d4b4c10ba5f081861` |
| Letter landscape, 2 columns | 6 | 19,593 | `e604ab971f0654836b2381bf1a9bb4d0f1db4a689c11325db64306d01cc5b9b0` | `d5df36cb0760c528ffa20a5bfb0d507aa44c7492102fd4a1218ab6e27badb1a5` |
| Letter landscape, 3 columns | 7 | 21,061 | `eb0981f88115714b0f923be32bb331eff33289abece31349f8ada3391728e6b9` | `3455c46ea315e404a3cd9dfc128f179cbcfd001d7465aeae466b3dfd3bea52f1` |

**Clean Ubuntu 24.04 matrix measurements.** Page counts and semantic layout
signatures exactly match the host table. Each PDF was byte-identical across the
two in-process renders and two independent clean-environment processes.

| Case | Pages | Bytes | PDF SHA-256 |
|---|---:|---:|---|
| A4 portrait, 2 columns | 6 | 20,520 | `3eb7881015cedfcb34da9339f5f00b433a7af1e2de4983b225f3b17361580139` |
| A4 portrait, 3 columns | 5 | 20,553 | `d98acddcee1356c4c1b874cb29bf351842a4ea8e62b38c9d060908cf7ec2c725` |
| A4 landscape, 2 columns | 7 | 20,286 | `fb1e018377c45e4e830c0c450ad1977ef427419122bcd526e62fd75a8f370440` |
| A4 landscape, 3 columns | 6 | 19,835 | `07c8ea15ac685a1284409dc3e412c6383aab25c704d270dc2846647b0577477e` |
| Letter portrait, 2 columns | 6 | 20,541 | `144854e200bba4d3978603c326dd3b51bca701f207c4b42d320b3d655085d722` |
| Letter portrait, 3 columns | 6 | 21,175 | `2364d5a7e1907a175479944f14806a07b0ea27f986cac481e7aeb376b91ca79f` |
| Letter landscape, 2 columns | 6 | 19,565 | `cb9c69d87a0f51ebe2da3ca169774fb3ca7f9c914829ab28e65c452c9ba6f23f` |
| Letter landscape, 3 columns | 7 | 21,038 | `e807b4a67bb5b40cfbfef917cd2ee64fb0341f226083cda817cc3370a37b6939` |

**Findings and corrections.** Native CSS columns passed this bounded fixture,
including `break-inside` behavior, despite upstream's explicit warning that
column pagination/overflow is not seriously tested and its conflicting claim
that fragmentation breaks do not apply to columns
([69.0 multi-column and fragmentation support](https://doc.courtbouillon.org/weasyprint/v69.0/api_reference.html#css-multi-column-layout-module)).
The bounded explicit page/column planner was therefore **not needed**. This
overturns the earlier expectation that columns were likely to require the
planner, but does not justify a universal pagination claim before G3-style
product fixtures exist.

Two implementation gotchas surfaced. First, `grid_svg()` carries a host-family
attribute; the probe replaced it with the bundled family so blank-grid numbers
could not fall back to a host font. A future print projection must own that
typography override without changing `render --to pdf`. Second, WeasyPrint 69.0
empirically returned four-value page anchor rectangles while its public API
reference described `(x, y)` points; the probe used only the leading documented
coordinates
([69.0 Page anchors API](https://doc.courtbouillon.org/weasyprint/v69.0/api_reference.html#weasyprint.document.Page.anchors)).
Anchors are useful test evidence but should not become a product layout
interface.

**Recommendation:** proceed to a normative specification and delivery plan for
an initially Linux x86-64 `xword print`, using exact-pinned WeasyPrint 69.0 as
the backend candidate. Resolve the remaining product decisions there. Do not
run G2 unless later implementation evidence invalidates G1 or a supported font,
pagination, or PDF-structure requirement cannot be met. Treat macOS, Windows,
and other architectures as separate future verification/enablement work.

### G2 — deterministic page-SVG fallback gate

Using exact-pinned `cairosvg==2.9.0` and `pypdf==6.16.1` (or releases selected at
spike time):

1. Compose three distinct physical-size page SVGs, convert and assemble them,
   then assert page order, boxes, vector content, resources, and selectable text.
2. Prove a supported font provisioning/metrics route for the full glyph corpus;
   host-family guessing and character-count wrapping do not pass.
3. Prove the application paginator's bounds and ordering over long clues,
   overlong tokens, 15/17/21 grids, rectangular grids, and missing metadata.
4. Repeat full-pipeline byte and metadata checks in-process and in subprocesses;
   do not call pypdf's file-identifier generator.
5. Preserve the base install and current `[raster]` behavior; use a separate
   `[print]` extra for any additional pinned assembly/font dependencies.

### G3 — semantic template prototype

Whichever backend passes, render and inspect at least:

- 15x15, 17x17, and 21x21 blocked grids;
- a rectangular board;
- unusually short, numerous, multi-line, and very long clues;
- title-less and titled/authored boards;
- blank, partial, solved, and prefilled boards;
- bars, circles, shading/style, and rebus cells; and
- accents, curly punctuation, symbols, and every declared supported script.

This is a product/layout review, not only a technical test. The spike should
retain sample PDFs or page images long enough for human comparison, but the
eventual repository fixtures must be self-made or already license-cleared.

## 8. Verification shape for delivery

| Layer | Required checks |
|---|---|
| `PrintSpec` | defaults, validation, stable enum/value semantics, no backend options |
| Semantic projection | title/byline, structured clues, blank/prefill/answer-key letter policy, decoration fidelity |
| Deterministic source | byte-golden trusted HTML/CSS/inline SVG, or each physical page SVG |
| Layout | every clue exactly once/in order; no orphan heading; no forbidden clue split; no fragment outside printable bounds |
| PDF structure | magic, page count/order, exact media boxes, deterministic metadata, expected font resources, vector grid, selectable text |
| Visual regression | a small raster snapshot set for clipping, font size, grid legibility, circles/bars/rebus/shading, and continuation pages |
| Determinism | repeated process layout signature; same-environment byte comparison observed separately from the public contract |
| CLI | stdin/file, `--from`, stdout/`--out`, binary TTY guard before backend work, failure leaves output untouched, optional-extra errors |
| Regression | `make test-xword`, `make test`, and `make xword-parity`; current render goldens unchanged |

Tests should concentrate at the print module's interface. Backend-specific
checks belong behind internal seams and should not make the CLI aware of page
engines or PDF assemblers.

## 9. Remaining product decisions

These are genuine specification choices, not backend questions. The platform
portion of decision 12 is now bounded by the Linux-only support decision:

1. **Default paper:** require `--paper`, choose a fixed A4 default, or choose a
   fixed Letter default. Never infer from locale if deterministic output matters.
2. **Orientation:** fixed portrait default, explicit-only, or deterministic
   template/grid-driven `auto`.
3. **Margins:** one symmetric physical value in v1, or four-sided values; fixed
   safe default and allowed range.
4. **Document syntax:** repeated `--section`, named whole-document presets, or a
   simple `--answer-key` addition to the default worksheet.
5. **Template set:** whether `grid`, `clues`, and `review` ship in v1 or follow
   after `worksheet` and `answer-key` are stable.
6. **Prefilled and partial boards:** the exact letter policy for each template.
7. **Clue flow:** two versus three columns, balancing rules, and the
   Across-to-Down transition.
8. **Legibility limits:** minimum cell, number, clue, and header sizes for each
   paper/orientation.
9. **Theme:** exact monochrome decoration and whether ink-saver ships initially.
10. **Metadata:** title-less header behavior and whether copyright/preamble merit
    a separate Board-model uplift.
11. **Supported text:** glyph/script baseline and behavior for unsupported bidi
    or missing glyphs.
12. **Dependency packaging:** the support boundary is now Linux x86-64, with
    Ubuntu 24.04 LTS as the clean reference and documented native libraries
    required. The exact `[print]` extra and upgrade review policy remain open.
    macOS, Windows, other architectures, and broader distro certification are
    deferred enablement work.

## 10. Recommended next step

G1 is complete with a **PASS for Linux x86-64** verdict. Proceed next to the
normative specification and tranche plan before creating implementation
tickets. The specification must preserve the explicit platform boundary and
must not imply macOS, Windows, or other-architecture support. The likely polished
first cut remains:

- separate `xword print`, explicitly PDF composition rather than printer I/O;
- blank worksheet by default, optional explicit answer-key section;
- A4 and Letter with defined margins and orientation;
- title/byline, monochrome vector grid, structured deterministic clue flow, and
  continuation pages instead of unreadable auto-shrink;
- a named built-in theme and bundled font; and
- no arbitrary CSS, clues-with-answers review, press PDF standards, or universal
  one-page-fit claim in v1.

That shape deepens the tool: callers learn one small print interface while the
module owns page policy, layout, fidelity, dependency handling, and verification.
It also leaves `render` simple and backward-compatible.
