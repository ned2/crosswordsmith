# Clue stockpile design proposal (OD-8 working draft)

**Status:** research-and-design proposal, 2026-08-22. No part of this document
is ratified. The formal OD-8 decision pass may accept, amend, or reject it.
Implementation, specification, tracker, and golden changes are deliberately out
of scope.

This proposal implements the direction committed in
[`clue-stockpile-target-state.md`](./clue-stockpile-target-state.md). Its
external evidence is
[`clue-data-models-2026.md`](../research/clue-data-models-2026.md). It keeps the
boundary in [`cryptic-setter-research.md`](../cryptic-setter-research.md): the
stockpile stores and surfaces human-supplied clues; it neither writes nor judges
them, and the solver never sees stockpile metadata.

## Outcome at a glance

| Target-state open decision | Proposed resolution |
|---|---|
| **1. Answer-key normalization** | Key on uppercased **placed letters**: remove exactly space, hyphen, apostrophe, and period, then uppercase; preserve the display answer on every entry. |
| **2. File layout and versioning** | One UTF-8, sorted-key JSON file per collection/namespace; embedded namespace identity; required integer `schemaVersion: 1`; additive optional fields within v1. |
| **3. Surfacing precedence and output** | Explicit puzzle `meta.clue` is never overwritten. Otherwise promote the first stockpile candidate to `meta.clue`; always echo every ranked candidate in `meta.stockpile`. Personal namespace first, then reference namespaces in flag order; within each namespace `ready`, `rough`, other statuses lexically; then newest date and entry ID. |
| **4. CLI and reporting** | Repeatable `--stockpile FILE` on `arrange` and `fill`; explicit bad files are hard errors, zero matches are valid; structured counts live in `diagnostics.stockpile`, with a mirror only under `--verbose`. |
| **5. Add owner and bridges** | `xword stockpile add` owns the sole personal write operation. `xword stockpile import/export` owns canonical-JSON ↔ UTF-8 CSV/TSV and named hydration converters; engine verbs remain read-only. |
| **6. Status vocabulary** | Open, lowercase kebab-case strings. `ready` and `rough` are reserved and ranked; every other status is opaque user bookkeeping and sorts lexically after them. |

All six decisions are closed by this proposal; none needs escalation before the
ratification pass.

## 1. Boundary and terminology

A **collection** is one file and one namespace. A collection is either
`personal`, the single namespace to which tooling may add an entry, or
`reference`, a read-only BYO or hydrated input. “Read-only” describes the
toolchain contract, not filesystem permissions: a user may always edit any
plain file directly.

An **entry** is one independently attributable clue candidate. Two entries may
have the same answer and the same clue text. An **answer key** is only a lookup
key; the entry's `answer` remains the authoritative source/display spelling.

**Closes open decisions 1 and 2.**

## 2. Canonical collection schema

### 2.1 Worked canonical file

Object keys below are alphabetically sorted, as they would be on disk. Array
order is authoring history only and has no surfacing meaning.

```json
{
  "collection": {
    "kind": "personal",
    "name": "Ned's waiting clues",
    "namespace": "ned.personal"
  },
  "entries": {
    "DONT": [
      {
        "answer": "DON'T",
        "clue": "Refuse to begin party after note",
        "freshnessDate": "2026-08-22",
        "id": "p-20260822-581a6bf718af",
        "meta": {
          "device": "charade",
          "note": "Check the definition span"
        },
        "provenance": {
          "note": "Pocket notebook, p. 14",
          "source": "personal"
        },
        "status": "rough"
      }
    ],
    "OMEGAPOINT": [
      {
        "answer": "OMEGA POINT",
        "clue": "Ultimate destination of Greek character with argument",
        "freshnessDate": "2026-08-20",
        "id": "p-20260820-421f41cc9a21",
        "meta": {},
        "provenance": {
          "source": "personal"
        },
        "status": "ready"
      }
    ]
  },
  "schemaVersion": 1
}
```

### 2.2 Required and optional fields

| Location | Field | Contract |
|---|---|---|
| root | `schemaVersion` | Required integer, exactly `1` for this proposal. A standalone interchange file should identify its contract explicitly. |
| root | `collection` | Required object. Unknown future keys are additive and preserved. |
| root | `entries` | Required object keyed by normalized answer key. `{}` is valid. Keys are sorted on write. |
| collection | `namespace` | Required case-sensitive ASCII identifier matching `[a-z][a-z0-9]*(?:[._-][a-z0-9]+)*`. It is identity, not a display label. |
| collection | `name` | Required non-empty display string. |
| collection | `kind` | Required `personal` or `reference`. At most one loaded collection may be `personal`. |
| collection | `origin` | Optional object. A named public-corpus converter must populate it with source, retrieval, transform, and licence-check details (§8). |
| entry | `id` | Required non-empty string, unique across the whole collection. Together, `(namespace, id)` is stable entry identity and the final surfacing tiebreak. |
| entry | `answer` | Required non-empty source/display spelling. It must normalize to its containing `entries` key. |
| entry | `clue` | Required non-empty string. It is supplied by a human or source corpus, never generated or rated here. |
| entry | `status` | Required lowercase kebab-case string matching `[a-z][a-z0-9]*(?:-[a-z0-9]+)*`; semantics in §5. |
| entry | `freshnessDate` | Required real ISO 8601 calendar date, `YYYY-MM-DD`. It is the latest date on which the user or source asserts this exact clue record existed in its recorded form, not a filesystem or converter-run timestamp. For a personal entry this is normally its written/reviewed date; for a published clue it may be the puzzle publication date. It is provenance chronology, never a quality score. |
| entry | `provenance` | Required object with a non-empty string `source`; `note`, `recordId`, and `url` are conventional optional keys. Unknown keys survive own-format round-trips. |
| entry | `meta` | Optional object, default `{}`. It is opaque JSON-compatible annotation and survives own-format round-trips, directly following the existing per-word `meta` precedent. |

Every writer emits UTF-8 JSON with two-space indentation, recursively sorted
object keys, and one final newline. Arrays retain their existing order. A writer
must preserve unknown root, collection, provenance, entry, and `meta` keys.
Required-field removal or meaning changes require `schemaVersion: 2`; adding an
optional field does not.

This combines explicit versioning with additive-optional evolution rather than
treating them as alternatives: the explicit version identifies the standalone
format, while optional additions avoid unnecessary major-version churn.

### 2.3 Answer-key normalization

For an input display answer `A`:

1. Interpret `A` as a Unicode string.
2. Remove every occurrence of exactly these four code points: ASCII space
   (`U+0020`), hyphen-minus (`-`), apostrophe (`'`), and period (`.`).
3. Apply Unicode uppercase mapping to the remaining string.
4. Reject the entry if the result is empty.

There is deliberately **no accent folding, punctuation squeezing beyond those
four separators, or transliteration**. The mapping mirrors
`answer_letters/2`, which removes exactly the four enumeration separators; the
added case fold makes the collection lookup insensitive to authoring case.
Thus:

| Display answer | `answerKey` |
|---|---|
| `OMEGA POINT` | `OMEGAPOINT` |
| `DON'T` | `DONT` |
| `DR.NO` | `DRNO` |
| `well-being` | `WELLBEING` |
| `CAFÉ` | `CAFÉ` (not `CAFE`) |

The placed-letter key intentionally co-locates `DON'T` and `DONT`, or `DR.NO`
and `DR NO`. Keeping `answer` on each entry retains the punctuation and
enumeration evidence that the key discards. This is preferable to a display
key: a layout and a corpus often spell the same light with different separators,
and the engine already treats those variants as the same grid footprint.

### 2.4 Degenerate forms

- `"entries": {}` is a valid empty collection and is a no-op when loaded.
- An answer key with `[]` is invalid; omit it instead.
- An empty clue, empty status, missing provenance source, impossible date,
  empty normalized answer, key/answer mismatch, or duplicate entry ID is
  invalid.
- Unknown schema versions are errors, not “best effort” guesses.
- Two entries with identical clue text are valid when their IDs differ.

These rules make an empty collection harmless without letting structurally
meaningless records leak into surfacing.

## 3. Namespace and import semantics

**Closes open decision 2 and the namespace part of decision 3.**

One collection per file makes refresh and ownership physical as well as
logical. The namespace is embedded, so renaming a file does not silently change
identity. Loading two files with the same namespace is a hard error. Loading
more than one `personal` collection is also a hard error; the user must choose
which personal namespace participates in that invocation.

Reference collection files are never changed by `arrange`, `fill`, surfacing,
or `xword stockpile add`. A hydration converter creates a new reference file or
atomically replaces the converter's explicitly named output; it never merges
into a personal file. Refresh is therefore “re-run converter from the user's
download,” not “append whatever is new.” Stable source-derived IDs keep refresh
diffs intelligible.

Canonical loading does **not** deduplicate clue text. Entry identity and
provenance are more important than an inferred notion of sameness:

- identical text with different source records remains two candidates;
- identical text in personal and imported namespaces remains two attributable
  candidates;
- an identical `(namespace, id)` is a schema error, because identity is
  ambiguous;
- converters report exact duplicate-text groups but do not collapse them.

That posture avoids turning punctuation/case similarity into hidden data loss
and keeps deduplication, if wanted, a direct file edit.

## 4. Deterministic surfacing

**Closes open decision 3.**

### 4.1 Total candidate order

For each placed word, normalize its display answer and gather matching entries
from every loaded collection. Sort candidates by this total tuple, ascending
except where stated:

1. collection kind: `personal` before `reference`;
2. collection ordinal: among collections of the same kind, the order of the
   repeated `--stockpile` flags;
3. status class: `ready`, then `rough`, then all other status strings;
4. for an extension status, status string in Unicode code-point order;
5. `freshnessDate`, **descending** (newest first);
6. entry `id`, in Unicode code-point order.

Namespace uniqueness plus collection-wide ID uniqueness makes the tuple total.
The file's object and array order never participates. Personal-before-reference
is intentionally stronger than status: a personal `rough` entry precedes an
imported `ready` entry. Status vocabularies are local bookkeeping, whereas the
personal namespace is the user's explicit authority. Users can reverse the
priority of two reference collections by reversing the two flags; identical
files and flags always yield identical output.

### 4.2 Emitted layout shape

The full ranked list is echoed under the placed word's `meta.stockpile`:

```json
"meta": {
  "clue": "Refuse to begin party after note",
  "stockpile": {
    "answerKey": "DONT",
    "candidates": [
      {
        "answer": "DON'T",
        "clue": "Refuse to begin party after note",
        "freshnessDate": "2026-08-22",
        "id": "p-20260822-581a6bf718af",
        "meta": {
          "device": "charade",
          "note": "Check the definition span"
        },
        "namespace": "ned.personal",
        "provenance": {
          "source": "personal"
        },
        "status": "rough"
      }
    ],
    "selection": {
      "id": "p-20260822-581a6bf718af",
      "namespace": "ned.personal",
      "promotedToClue": true
    }
  }
}
```

Each candidate is the canonical entry plus `namespace`. Collection name,
licence, and retrieval metadata stay in the collection file rather than being
repeated once per placed word.

The first ranked candidate is `selection`. If the input word's `meta` **does
not contain** a `clue` key, its text is also promoted to `meta.clue`, allowing
the existing ipuz/Exolve exporters to work unchanged. If the key already exists
-- even with an empty or unusual value -- it is preserved exactly and
`promotedToClue` is `false`. Explicit per-puzzle metadata therefore always
wins, but accumulated candidates remain visible.

When no candidate matches, `meta` is unchanged and no `meta.stockpile` key is
added. If join is enabled and input metadata already contains a `stockpile`
key, the operation fails as a reserved-key collision rather than overwriting
opaque user data. The ratified spec should reserve `meta.stockpile` only when
the feature is enabled.

### 4.3 Solver isolation

Collections are validated as an input preflight, held beside the word list,
and joined only when a successful layout is emitted. Placement, fill domains,
clue numbering, and answer uniqueness receive neither candidates nor ranks.
A future acceptance test should prove that stripping `--stockpile` changes no
grid, word order, cells, number, or direction; only `meta` and the stockpile
diagnostic may differ (INV-1 / AC-X-1).

## 5. Status semantics

**Closes open decision 6.**

`status` is an open tag, not an enum. Two spellings are reserved:

- `rough`: user/source bookkeeping for unfinished or unreviewed material;
- `ready`: user/source bookkeeping for material they regard as ready to use.

The tool does not assign, infer, promote, or reject either status. In
particular, a published clue importer should use a neutral extension such as
`reference`, not infer `ready`. Extension tags have no built-in lifecycle or
quality semantics; they sort lexically after the two reserved tags so output is
still total. Changing a status is a direct file edit.

Freezing the enum would force importers to mislabel heterogeneous source data.
An unranked bag of arbitrary tags, on the other hand, would leave surfacing
underspecified. Reserved ranks plus an opaque extension tail give both
interoperability and determinism.

## 6. Read/join CLI and failures

**Closes open decision 4.**

The proposed phase-B surface is a repeatable option on the two canonical-layout
producers:

```text
crosswordsmith arrange ... --stockpile personal.json \
  --stockpile georgeho.json

crosswordsmith fill ... --stockpile personal.json \
  --stockpile georgeho.json
```

The option is off by default, so existing output and goldens remain unchanged.
`lint` does not produce a layout and gets no flag. `export` does not get a
second, lossy stockpile join path in v1; it consumes the `meta.clue` already in
a hydrated canonical layout. Browser/WASM exposure is a later phase decision,
not implicit in this schema pass.

An explicitly named missing, unreadable, malformed, wrong-version, duplicate-
namespace, duplicate-personal, or reserved-key-collision input is a clean hard
error with non-zero exit and no output. An empty collection, no matching
answers, duplicate clue text, or conflicting statuses are valid data, not
errors. They are surfaced/reported, not “resolved.”

Whenever at least one `--stockpile` flag is present, the canonical layout gets
a sibling diagnostic (alongside `diagnostics.arrange`, if any):

```json
"diagnostics": {
  "stockpile": {
    "candidateCount": 5,
    "collectionCount": 2,
    "duplicateTextGroupCount": 1,
    "explicitClueCount": 1,
    "matchedWordCount": 2,
    "promotedClueCount": 1,
    "unmatchedWordCount": 7
  }
}
```

Duplicate text means exact code-point equality of `clue` among candidates for
one answer key; it is only an informational count. `--verbose` may mirror this
one-line summary on stderr. Without `--verbose`, a successful join is silent on
stderr; the structured diagnostic is authoritative. Hard input failures name
the file, namespace when known, and offending field/path.

## 7. The sole personal write operation

**Closes open decision 5.**

The Python companion owns collection manipulation because it already owns
format interchange and avoids adding JSON-rewrite/import machinery to the
four-verb Prolog engine. The proposed operation is:

```text
xword stockpile add personal.json \
  --answer "DON'T" \
  --clue "Refuse to begin party after note" \
  --status rough \
  --freshness-date 2026-08-22 \
  --provenance-source personal \
  --provenance-note "Pocket notebook, p. 14" \
  --meta-json '{"device":"charade"}'
```

All target-state-required data is supplied at add time. `--meta-json` is
optional and must decode to an object. `--id ID` is an optional migration/test
escape hatch; otherwise the tool derives
`p-YYYYMMDD-<12 lowercase SHA-256 hex>` from the sorted canonical entry content
before the `id` field is added.
If that ID already exists, it adds the smallest free numeric suffix (`-2`,
`-3`, ...). This is deterministic from the file plus arguments and permits a
deliberate exact duplicate. The command prints the resulting
`namespace/id` on stdout.

The command validates that the file is schema v1 and `kind: personal`, computes
the answer key, appends one entry to that key's array, and atomically rewrites
the JSON in canonical sorted-key form. “Append” is a **logical write-surface
guarantee**, not a promise of byte-appending to invalid JSON after its closing
brace: no existing entry changes, but object keys may move to retain canonical
sorting. Unknown fields and existing array order are preserved.

There is no edit, delete, status, promote, deduplicate, merge, or curate verb.
Those operations remain ordinary text edits, followed by validation on the next
read. The add command refuses `reference` files. Import converters may create or
replace a separately named reference output, but may never target a personal
collection.

## 8. Import, export, and hydration bridges

**Closes the bridge part of open decision 5 and enforces INV-4.**

### 8.1 Normative row interchange

The common spreadsheet bridge is UTF-8 RFC 4180 CSV or the same logical rows as
UTF-8 TSV. The first row is exactly:

```text
namespace,id,answer,clue,status,freshnessDate,provenanceJson,metaJson,extraJson
```

For TSV the commas above are tabs. `provenanceJson`, `metaJson`, and
`extraJson` are compact, sorted-key JSON objects; `extraJson` carries any
unknown entry-level extension fields. This avoids losing source-specific data
while keeping answer/clue/status/date as normal spreadsheet columns. Newlines,
quotes, and delimiters use the format's standard quoting rules. Export orders
rows by answer key, then canonical surfacing order within the one namespace.

`xword stockpile export --to csv|tsv COLLECTION` writes rows only. `xword
stockpile import --from csv|tsv --name NAME --kind reference INPUT --out FILE`
requires all rows to share a valid namespace. `--namespace` may fill blank
`namespace` cells, but the canonical header is not variable and no column may
be absent. Source-specific spreadsheets with different columns go through an
explicit adapter into this row shape rather than heuristic header guessing.
The importer validates every row and writes one canonical collection. Import
into `kind: personal` is refused: personal accumulation uses only `add` or
direct editing.

Canonical JSON is the only guaranteed lossless collection interchange because
the row bridge intentionally omits collection-level `name`, `kind`, and
`origin`; those are supplied when importing. Entry content is lossless through
CSV/TSV.

### 8.2 Named source adapters

The first justified named hydration recipe is George Ho's cryptic-clue dataset
described in the research document. The user downloads a pinned CSV/SQLite
snapshot; nothing is fetched or bundled implicitly. The converter maps:

| George Ho field | Canonical field |
|---|---|
| `answer` | `answer`; normalize independently to the object key |
| `clue` | `clue` |
| `puzzle_date` | `freshnessDate`, as the source-observation/publication date, not an editorial review date |
| fixed literal | `status: "reference"` (not an inferred quality claim) |
| `rowid` | `provenance.recordId` only |
| `source`, `source_url`, `puzzle_name`, `clue_number` | `provenance` and/or opaque `meta` |

Rows missing a non-empty clue/answer or valid date are skipped only with an
explicit conversion report; no silent coercion or invented date. The generated
entry ID is `gh-` plus lowercase SHA-256 hex over a length-delimited canonical
tuple of `source`, `source_url`, `puzzle_name`, `puzzle_date`, `clue_number`,
`answer`, and `clue`. It does not use SQLite `rowid` as durable identity:
`rowid` remains useful source provenance, but no inspected source promises it
will survive a rebuilt snapshot. The content-derived ID is invariant to input
row order and makes a corrected source row appear honestly as remove-plus-add.
The generated collection's `origin` records source URL, retrieval date, input
checksum,
converter recipe/version, the ODbL-1.0 and DbCL-1.0 identifiers and URLs, and
the date on which those notices were checked. Distribution obligations remain
with the user/output; crosswordsmith ships neither the input nor derivative.
Using `puzzle_date` as `freshnessDate` is an explicit source-observation
mapping: it says when that published record is known to have existed, not when
an importer reviewed it and not that it is fresher or better than a personal
entry. The retrieval date remains separately recorded in `collection.origin`.

The live source is much larger than the target state's tens-of-thousands scale
posture. The adapter therefore accepts explicit source/date/query filters and
records their exact values in `collection.origin.transform`; it processes the
download as a stream and reports selected/skipped counts. The schema can
represent an unfiltered snapshot, but this proposal makes no performance claim
for loading all 660,000-plus rows. If the later implementation cannot meet the
committed scale with flat JSON, that triggers a new decision rather than an
unratified SQLite side door.

The generic CSV/TSV bridge also covers a user's Crossword Compiler CSV export
and an Anax-class answer/clue sheet without claiming a proprietary schema.
Puzzle extractors for Exolve, ipuz, and `.xd` can later map their one-clue-per-
light records through the same row model. They require a user-supplied
freshness date when the puzzle lacks one and record puzzle metadata as
provenance.

No named hydration recipe is proposed for the downloadable xd clue corpus,
raw Guardian scrapes, the private Anax workbook, or hosted MyCrossword data
until the data's reuse licence and/or public export contract is verified. The
MIT licence on a scraper, parser, or website codebase is not a licence for the
clues it downloads.

## 9. Nasty-case walkthroughs

### Multi-word and punctuation answers

`OMEGA POINT`, `DON'T`, and `DR.NO` live under `OMEGAPOINT`, `DONT`, and
`DRNO`. Their source spelling remains in each entry. A layout containing
`DONT` therefore finds a `DON'T` entry, but emits the layout's original answer
unchanged and echoes the entry's display answer in the candidate.

### Same answer in personal and imported namespaces

Suppose `ned.personal/DONT` is `rough` dated 2026-01-01 and
`corpus.georgeho/DONT` is `ready` dated 2026-08-01. The personal entry ranks
first because namespace precedence is evaluated before status. Both appear in
`candidates`, with their conflicting statuses untouched and attributable.

### Same clue imported twice

Two source rows containing the same answer and exact clue text but different
IDs remain two candidates. `duplicateTextGroupCount` increases by one. Neither
the loader nor importer chooses which provenance is “real.” Reusing the same ID
twice is instead a hard schema error.

### Explicit puzzle clue plus stockpile candidates

If input `meta.clue` is present, it remains the export clue. The ranked
stockpile candidates are echoed, and `selection.promotedToClue` is false. This
prevents an ambient corpus from overwriting a puzzle-specific editorial choice.

### Empty and degenerate collections

`{"collection": {...}, "entries": {}, "schemaVersion": 1}` loads, contributes
zero candidates, and participates in `collectionCount`. An empty per-answer
array, an answer such as `"...'"` whose key is empty, or an entry placed under
the wrong normalized key fails before solving. A run with only empty
collections succeeds with every placed word counted as unmatched.

## 10. Draft DP-n entry for ratification

> **DP-n (date TBD).** Resolve OD-8's ★ clue-stockpile row by adopting a
> namespaced, one-file-per-collection, explicitly versioned JSON format and an
> emit-only answer join. **Evidence:** the 2026 primary-source survey
> ([`research/clue-data-models-2026.md`](../research/clue-data-models-2026.md))
> finds two distinct patterns. Puzzle formats/editors (Exet/Exolve, ipuz,
> `.xd`, MyCrossword) attach one clue and optional annotation/type data to a
> placed light; they are useful bridges but not accumulating answer-keyed
> stores. Actual database/corpus systems (Crossword Compiler, George Ho, xd's
> clue release) use repeated answer/clue rows, dates and source attribution,
> with CSV/SQLite or bulk-file interchange; Crossword Compiler additionally
> exposes duplicate policies and custom columns. Anax's first-hand account
> confirms the personal “waiting clue” practice and rough-vs-usable distinction,
> but not a public workbook schema. **Resolution:** (1) normalize keys to
> uppercased placed letters by removing the engine's four separators, while
> retaining every entry's display answer; (2) make one sorted-key UTF-8 JSON
> file one embedded namespace, require `schemaVersion: 1`, distinguish one
> `personal` collection from read-only `reference` collections, and identify
> entries by stable namespace/ID; (3) require clue, open status, ISO freshness
> date, provenance, and optional opaque `meta`; reserve and rank `ready` then
> `rough`, with extension tags sorting lexically; (4) order candidates totally
> by personal/reference, repeated-flag collection order, status, newest date,
> and ID; preserve explicit puzzle `meta.clue`, otherwise promote the first
> candidate, and always echo ranked candidates under `meta.stockpile`; (5) add
> repeatable `--stockpile FILE` only to `arrange`/`fill`, fail on explicitly bad
> dependencies, and place authoritative counts in `diagnostics.stockpile`; (6)
> put the sole personal mutation at `xword stockpile add`, with every other
> personal mutation remaining direct file editing; and (7) make UTF-8 CSV/TSV
> the row bridge, with named BYO hydration recipes only after a recorded
> source-session licence check. The first proposed recipe is George Ho under
> its ODbL/DbCL notices; no third-party data is bundled. **Declined,
> explicitly:** display-form keys (miss cross-source separator variants); case-
> sensitive keys (fragile authoring distinction); accent/punctuation squeezing
> beyond engine placement (would create matches the engine itself does not);
> one multi-namespace file or one global database (weakens ownership and
> refresh isolation); implicit schema-only evolution (too ambiguous for a
> standalone interchange file); frozen `rough|ready` enum (forces imported
> data into false semantics); text-based silent dedupe (destroys provenance);
> stockpile overwrite of explicit `meta.clue` (ambient data beats editorial
> intent); stderr-only reporting (not machine-stable); engine-owned curation
> verbs or SQLite storage (violates add-only, hand-editable scope); bundling or
> auto-downloading corpora (INV-4). **Honesty pins:** Exet is the closest open
> cluing editor but is puzzle-scoped, not evidence for a reusable clue store;
> Anax's public article discloses Excel and readiness counts but no columns;
> the hosted MyCrossword authoring model is documented by its owner but its
> public GitHub repository is a solver component, not a verified backend
> schema; MIT licences on xd/Guardian tooling do not establish clue-data reuse
> rights; George Ho's ODbL/DbCL terms are open but impose notice/share-alike
> obligations and must travel in each generated collection; and the personal-
> first rule deliberately lets a personal `rough` clue outrank an imported
> `ready` clue. No clue status is generated or treated as a quality verdict.

## 11. Ratification and later-spec checklist

If DP-n adopts this proposal, the later formal spec/plan should turn the
following into acceptance criteria without changing their meaning silently:

- exact Unicode uppercase behavior and namespace/status regex validation;
- recursive unknown-field preservation during `add`;
- atomic rewrite and deterministic ID collision suffixing;
- total ordering probes, including personal rough vs imported ready;
- explicit-`meta.clue` preservation and `meta.stockpile` collision failure;
- duplicate-text preservation/counting and duplicate-ID rejection;
- empty valid collection vs every degenerate invalid form in §2.4;
- placement identity with and without stockpiles (INV-1/INV-2);
- structured diagnostic counts and quiet-success stderr contract;
- a source-session licence record for every named hydration recipe (INV-4).
