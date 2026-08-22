# Clue-data models in crossword tools and shared corpora (2026)

**Status:** research snapshot, 2026-08-22. **Purpose:** evidence base for the
clue-stockpile design proposed in
[`../plans/clue-stockpile-design.md`](../plans/clue-stockpile-design.md), under
the committed obligations and open decisions in
[`../plans/clue-stockpile-target-state.md`](../plans/clue-stockpile-target-state.md).
This document surveys storage and interchange only. It does not endorse clue
quality, clue generation, or automated judgement.

**Method:** candidate search -> official documentation -> source-code/schema
inspection -> live-format spot check -> licence check at the source. All web
sources were accessed **2026-08-22**. Counts are therefore snapshots, not
contracts.

**Verification legend:**

- **P1 — primary, implementation-verified:** source code, schema, live data
  endpoint, or normative format specification inspected this session.
- **P2 — primary, documentation-verified:** the tool or corpus owner's own
  documentation inspected this session, but the underlying implementation or
  data file was not independently inspected.
- **S — secondary:** a source other than the tool/data owner. No load-bearing
  conclusion below relies only on this level.
- **U — unverified / not published:** searched for but not found; recorded as a
  gap rather than promoted to a fact.

The compact “Pattern extracted” tables are syntheses of the directly cited
bullets immediately above them; they introduce no uncited source claims and
inherit those bullets' access date and verification level.

## Executive findings

1. **The closest mature model is Crossword Compiler's clue database, not a
   puzzle interchange format.** It has one-to-many word -> clue rows, clue text,
   explanation, date, citation, custom columns, configurable case/accent
   matching, CSV import/export, database merge, and explicit duplicate-update
   choices. Its native SQLite-backed format is application-owned and not
   hand-editable, so the field model is useful but the storage model is not.
   ([official database-manager help](https://www.crossword-compiler.com/en/help/html/databasemanager.htm),
   accessed 2026-08-22; **P2**;
   [official duplicate-handling help](https://crossword-compiler.com/en/help/html/addpuzzlecluestodatabase.htm),
   accessed 2026-08-22; **P2**)

2. **George Ho's `cryptics` corpus is the strongest named hydration source.**
   Its live table currently exposes 660,613 clue rows with answer, definition,
   clue number, puzzle date/name, source URL, and source; the live endpoint
   declares ODbL 1.0, while the project README additionally says individual
   database contents use the Database Contents License. It is provenance-rich
   but has no rough/ready status or per-entry curation-freshness field.
   ([live Datasette table](https://cryptics.georgeho.org/data), accessed
   2026-08-22; **P1**;
   [project README and licence split](https://github.com/eigenfoo/cryptics#license),
   accessed 2026-08-22; **P1**)

3. **Exet and MyCrossword validate useful per-clue fields but are puzzle-local,
   not stockpiles.** Exet stores a clue, annotation, solution, and draft marker
   on a light; MyCrossword documents solution, clue, explanation, private notes,
   a completion flag, and 25 device tags on a puzzle clue. Neither inspected
   source documents a reusable answer-keyed, multi-candidate collection.
   ([Exet README](https://github.com/viresh-ratnakar/exet/blob/master/README.md),
   accessed 2026-08-22; **P2**;
   [MyCrossword user guide](https://www.mycrossword.co.uk/crosswords/user-guide),
   accessed 2026-08-22; **P2**)

4. **`.xd` and ipuz are excellent bridges from finished puzzles, not stockpile
   schemas.** Both can carry answer plus clue and rich clue metadata; both put
   dates and provenance primarily at puzzle level. Aggregating many puzzles
   creates one-to-many answer history, but neither format defines collection
   identity, rough/ready status, duplicate policy, or deterministic candidate
   precedence. ([`.xd` v3 specification](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md),
   accessed 2026-08-22; **P1**;
   [ipuz v2.0.2 Clue specification](https://libipuz.org/ipuz-spec.html#Clue),
   accessed 2026-08-22; **P1**)

5. **Licence cleanliness must be decided per corpus, not inferred from an
   open-source converter.** The Guardian scraper and `xd` code repositories are
   MIT-licensed, but no explicit licence for their generated/downloadable clue
   content was found on the inspected release pages. Those data sources do not
   clear the target state's INV-4 hydration gate on this evidence alone.
   ([Guardian scraper repository](https://github.com/colinbarry/guardian-cryptic-crossword-scraper),
   accessed 2026-08-22; **P1**;
   [`xd` data release page](https://xd.saul.pw/data), accessed 2026-08-22;
   **P2**;
   [`xd` software licence](https://github.com/century-arcade/xd/blob/master/LICENSE),
   accessed 2026-08-22; **P1**)

---

## 1. Exet

### Actual clue model

- Exet is a puzzle-local editor. Each current light has a `clue`, a `solution`,
  and an `anno`; a new clue is initialized by prefixing the clue text with the
  literal `[DRAFT]`, and draft/ready is detected from that prefix rather than a
  separate status enum. ([`draftClue()` source](https://github.com/viresh-ratnakar/exet/blob/master/exet.js#L3820-L3836),
  accessed 2026-08-22; **P1**)
- The clue and annotation editors accept raw HTML. Annotations are intended for
  solution/wordplay explanations, and Exolve's `~{...}~` wrapper can mark the
  definition span inside the clue. ([official README, “Providing the clues”](https://github.com/viresh-ratnakar/exet/blob/master/README.md#providing-the-clues),
  accessed 2026-08-22; **P2**)
- The exported/save interchange is Exolve text. For each light, Exet serializes
  the label and clue, then optionally `[solution]`, then the annotation; the
  surrounding document has separate `exolve-across` and `exolve-down`
  sections. This is one clue per light, keyed by grid label/direction, not an
  answer -> many-candidates record. ([`getClues()` and `getExolve()` source](https://github.com/viresh-ratnakar/exet/blob/master/exet.js#L6344-L6516),
  accessed 2026-08-22; **P1**)
- Browser persistence is revision-oriented JSON: a puzzle-id object contains a
  `revs` array; each revision carries a timestamp, revision type/details, an
  Exolve snapshot, scratchpad, navigation state, fill preferences, and other
  puzzle settings. The timestamp is revision provenance, not per-clue
  freshness. ([`ExetRev` and `saveRev()` source](https://github.com/viresh-ratnakar/exet/blob/master/exet-storage.js#L13-L30),
  accessed 2026-08-22; **P1**;
  [`saveRev()` fields](https://github.com/viresh-ratnakar/exet/blob/master/exet-storage.js#L608-L675),
  accessed 2026-08-22; **P1**)
- Unchanged revisions are suppressed by comparing Exolve snapshots after
  removing their maker timestamp. Backup merges detect duplicate *revisions* by
  a hash of the revision JSON; neither mechanism deduplicates clue candidates
  by answer/text. ([revision comparison and merge source](https://github.com/viresh-ratnakar/exet/blob/master/exet-storage.js#L598-L675),
  accessed 2026-08-22; **P1**;
  [backup-merge hashing](https://github.com/viresh-ratnakar/exet/blob/master/exet-storage.js#L740-L873),
  accessed 2026-08-22; **P1**)

### Shared collections and research

- Exet opens complete puzzles in Exolve, `.puz`, and `.ipuz`; these imports are
  puzzle interchange, not clue-corpus ingestion. ([official README,
  construction walk-through](https://github.com/viresh-ratnakar/exet/blob/master/README.md#constructing-the-grid),
  accessed 2026-08-22; **P2**)
- The Research tab searches `cryptics.georgeho.org` for definitions previously
  used for an entry and phrases previously used as indicators. It launches a
  query derived from the current light/clue; no inspected documentation or
  source showed those results being imported into an Exet clue collection.
  ([official README, “Resources for clues”](https://github.com/viresh-ratnakar/exet/blob/master/README.md#resources-for-clues),
  accessed 2026-08-22; **P2**;
  [`researchTabNav()` source](https://github.com/viresh-ratnakar/exet/blob/master/exet.js#L2593-L2659),
  accessed 2026-08-22; **P1**)
- The README documents a per-puzzle scratchpad and preferred/excluded fill
  lists, but not per-answer research notes or multiple saved clue candidates.
  Treat “Exet has an answer-keyed clue bank” as **not verified**, not as an
  analogue to import. ([official README](https://github.com/viresh-ratnakar/exet/blob/master/README.md),
  accessed 2026-08-22; **P2/U for the absent stockpile capability**)

### Pattern extracted

| Dimension | Exet pattern |
|---|---|
| Key | Grid light (label/direction); solution travels with it |
| One vs many | One clue/annotation per light; revisions preserve historical snapshots, not candidate rows |
| Status | `[DRAFT]` marker embedded in clue text |
| Date | Revision timestamp only |
| Provenance | Puzzle/revision metadata; no per-candidate source field |
| Annotation | Rich HTML annotation + definition-span markup |
| Dedup/conflict | Suppress identical revisions; no clue-candidate policy |
| Shared import | Puzzle formats in; George Ho search out; no corpus import verified |

**Licence check:** Exet software is MIT-licensed, but it ships no reusable clue
corpus relevant to hydration. ([Exet `LICENSE`](https://github.com/viresh-ratnakar/exet/blob/master/LICENSE),
accessed 2026-08-22; **P1**)

---

## 2. George Ho's `cryptics` corpus

The candidate name `georgeho/crossword-clue-answers` did not resolve to a
public GitHub repository in this pass. The verified project is George Ho's
`eigenfoo/cryptics`, published as `cryptics.georgeho.org`. ([project
repository](https://github.com/eigenfoo/cryptics), accessed 2026-08-22;
**P1**; exact candidate repository name **U**)

### Published schema and representation

- The live `clues` table currently exposes 660,613 rows and these columns:
  `rowid`, `clue`, `answer`, `definition`, `clue_number`, `puzzle_date`,
  `puzzle_name`, `source_url`, `source`. `rowid` is the primary key; answer is a
  value, not the table key. ([live table](https://cryptics.georgeho.org/data),
  accessed 2026-08-22; **P1**)
- A live JSON spot check returned uppercase answer display strings, preserving
  spaces in a multi-word answer (`KNOCK ON THE HEAD`), alongside ISO-like
  puzzle dates such as `2019-08-08`. The implementation's common post-process
  only strips surrounding whitespace from `answer`; it does not declare a
  global punctuation/case normalization contract. ([live JSON endpoint](https://cryptics.georgeho.org/data/clues.json?_size=5),
  accessed 2026-08-22; **P1**;
  [`postprocess_data()` source](https://github.com/eigenfoo/cryptics/blob/main/cryptics/parse.py#L67-L85),
  accessed 2026-08-22; **P1**)
- The unpublished/internal schema is richer: `annotation`, `puzzle_url`,
  `is_reviewed`, and `datetime_reviewed` exist in the source schema. The
  datasheet says those four were dropped before publication as redundant,
  limited-value, or to respect scraped-blog copyright. They therefore cannot
  be assumed available to a public hydration converter. ([initial schema](https://github.com/eigenfoo/cryptics/blob/main/queries/initialize-db.sql),
  accessed 2026-08-22; **P1**;
  [official datasheet, composition](https://cryptics.georgeho.org/datasheet),
  accessed 2026-08-22; **P2**)

### Multiplicity, provenance, freshness, and dedup

- Each row is one published clue, so repeated `answer` values naturally model
  many known clues for an answer. There is no rough/ready field: all published
  rows are historical observations. `puzzle_date` is the publication date, not
  a curation-freshness or import timestamp. ([official datasheet](https://cryptics.georgeho.org/datasheet),
  accessed 2026-08-22; **P2**)
- Provenance is unusually strong for a flat corpus: each row retains source
  family, source URL, puzzle name, puzzle date, and clue number. That maps
  cleanly to an origin note but should not be collapsed into one string during
  import. ([live table schema](https://cryptics.georgeho.org/data), accessed
  2026-08-22; **P1**)
- The build's deduplication keeps the minimum rowid for rows equal across
  `source_url`, clue, answer, definition, clue number, puzzle date/name, and
  puzzle URL. Consequently, identical clue/answer text from different source
  URLs or puzzle contexts is intentionally retained. ([deduplication SQL](https://github.com/eigenfoo/cryptics/blob/main/queries/deduplicate.sql),
  accessed 2026-08-22; **P1**)
- The corpus is manually updated on no fixed schedule; corrections may overwrite
  or delete rows, and old versions are not maintained. **Design inference:**
  hydration therefore needs to treat a refreshed download as a replaceable
  imported namespace, not as an append-only personal log. ([official datasheet,
  maintenance](https://cryptics.georgeho.org/datasheet),
  accessed 2026-08-22; **P2**)

### Import surface and licence

- The publisher offers the data through Datasette as CSV, JSON, SQLite, and
  advanced query/download routes. The first-page CSV/JSON routes are limited or
  paginated. **Operational inference:** SQLite is the practical bulk source.
  ([official project
  page](https://cryptics.georgeho.org/), accessed 2026-08-22; **P2**;
  [live data page](https://cryptics.georgeho.org/data), accessed 2026-08-22;
  **P1**)
- The live database declares **Open Database License 1.0**. The project README
  states that rights in individual database contents use the **Database
  Contents License**, while the scraper/application code is MIT. This is an
  open, attribution/share-alike hydration candidate, but any recipe still needs
  to record the required notices and derivative-database obligations rather
  than summarize it merely as “MIT.” ([live licence declaration](https://cryptics.georgeho.org/data),
  accessed 2026-08-22; **P1**;
  [project licence statement](https://github.com/eigenfoo/cryptics#license),
  accessed 2026-08-22; **P1**)

### Pattern extracted

| Dimension | George Ho pattern |
|---|---|
| Key | Synthetic rowid; answer is a queryable value |
| One vs many | One historical clue per row; many rows may share answer |
| Status | None in publication; internal `is_reviewed` is not published |
| Date | Puzzle publication date; internal review datetime is not published |
| Provenance | Source, source URL, puzzle name/date, clue number |
| Annotation | Definition published; full annotation withheld |
| Dedup/conflict | Exact-context dedup; same text in different contexts survives |
| Shared import | CSV/JSON/SQLite published; SQLite is the bulk bridge |

---

## 3. Guardian clue harvesters and research datasets

The closest verified match to the prompt's “Guardian-past-clues corpus” is
`colinbarry/guardian-cryptic-crossword-scraper`.

- Its emitted CSV columns are exactly `CROSSWORD, NUMBER, DIRECTION, CLUE,
  LENGTH, SOLUTION`; every Guardian entry becomes one row. The answer is the
  upstream `entry.solution`, not a separately documented normalized key.
  ([emitter source](https://github.com/colinbarry/guardian-cryptic-crossword-scraper/blob/master/index.js#L24-L31),
  accessed 2026-08-22; **P1**;
  [CSV header source](https://github.com/colinbarry/guardian-cryptic-crossword-scraper/blob/master/index.js#L63-L70),
  accessed 2026-08-22; **P1**)
- The shape provides one-to-many answers only after grouping rows. Crossword id,
  clue number, and direction preserve some origin context, but there is no
  puzzle date, source URL, setter, status, annotation, or import timestamp, and
  no dedup/conflict step in the inspected 72-line program. ([complete source](https://github.com/colinbarry/guardian-cryptic-crossword-scraper/blob/master/index.js),
  accessed 2026-08-22; **P1**)
- The repository's MIT licence covers the scraper software. The repository does
  not state a licence for Guardian clue content generated by running it, so it
  does **not** pass an INV-4 corpus hydration check on current evidence.
  ([repository and licence](https://github.com/colinbarry/guardian-cryptic-crossword-scraper),
  accessed 2026-08-22; **P1**)

**Pattern extracted:** spreadsheet-simple rows import easily, but minimal
`answer, clue` harvesting discards exactly the provenance and licence context a
durable stockpile must retain.

---

## 4. Anax's Excel stock

- Anax's first-person article says his personal Excel document contained 71
  “waiting” clues in 2009; not all were ready to use, only about half were in a
  form he would use, and ideas could lose appeal after sitting for months.
  This directly supports multiple candidates, a user-supplied readiness state,
  and freshness as useful bookkeeping. ([Anax, “Actually Setting”](https://crypticcrosswords.net/crosswords/actually-setting/),
  accessed 2026-08-22; **P2**, first-person primary testimony)
- The same article distinguishes database clues used to seed a grid from clues
  written for the current puzzle, and says a displaced written clue can be
  added back to the database. That is the clearest workflow precedent for an
  accumulating stock. ([same first-person article](https://crypticcrosswords.net/crosswords/actually-setting/),
  accessed 2026-08-22; **P2**)
- **No downloadable sheet, column headings, sharing terms, or licence were found
  this session.** The source calls it “my Excel document,” not a community
  interchange sheet. Therefore “Anax's community Excel clue sheet” and any
  claimed column structure are **U** and must not be used as schema evidence.
  ([same source](https://crypticcrosswords.net/crosswords/actually-setting/),
  accessed 2026-08-22; **P2 for the personal-sheet claim, U for public/community
  availability and schema**)

**Pattern extracted:** the workflow is real; the spreadsheet schema is not
public evidence. Use ordinary row-shaped CSV/TSV for interoperability because
it is conventional and supported elsewhere, not because Anax's columns were
verified.

---

## 5. Crossword Compiler clue databases

### Actual model

- A clue database shows words, clues, and other fields. Adding a row asks for
  word and clue and optionally explanation, date stamp, and custom fields; “New
  clue, same word” explicitly creates another clue for the same word.
  ([official Database Manager help](https://www.crossword-compiler.com/en/help/html/databasemanager.htm),
  accessed 2026-08-22; **P2**)
- `Citation` is a default field. Custom columns can track publication,
  reference source, or other project-specific data. Filtering works on date,
  citation, and other fields. There is no documented built-in rough/ready enum,
  but a user can represent one as a custom column. ([official Database Manager
  help](https://www.crossword-compiler.com/en/help/html/databasemanager.htm),
  accessed 2026-08-22; **P2**)
- Word lookup normalization is configurable: the default groups case variants
  and treats accents as equivalent (`Cafe` and `café`); an alternate mode keeps
  accents distinct, while still uppercasing for the index. This is a mature
  example of making lookup normalization explicit, though it is more
  locale-flexible than crosswordsmith's engine needs. ([official Database
  Manager help](https://www.crossword-compiler.com/en/help/html/databasemanager.htm),
  accessed 2026-08-22; **P2**)
- Native files are technically SQLite tables but use a special application
  format and cannot be directly edited outside Crossword Compiler. Different
  database files/folders form separate collections, and a crossword remembers
  its default database. ([official clue-database overview](https://www.crossword-compiler.com/en/help/html/aboutcluedatabases.htm),
  accessed 2026-08-22; **P2**)

### Import, surfacing, and conflicts

- CSV import lets the user map columns, separator, and language; export lets
  the user select columns. Databases can merge other databases and bulk-add
  clues from puzzle files. This is the strongest verified “import/share known
  collections” surface in the survey, though it occurs inside a closed product.
  ([official Database Manager help](https://www.crossword-compiler.com/en/help/html/databasemanager.htm),
  accessed 2026-08-22; **P2**)
- When adding a puzzle's clues, a matching word+clue can: update only an older
  date, replace all matches' date/citation (optionally filtered by a field), or
  add a new copy. Duplicate comparison can optionally ignore citation. A cleanup
  operation can also delete duplicate or similar clues. This makes conflict
  policy explicit and user-controlled rather than pretending duplicates cannot
  occur. ([official Add Puzzle Clues help](https://crossword-compiler.com/en/help/html/addpuzzlecluestodatabase.htm),
  accessed 2026-08-22; **P2**;
  [official Database Manager help](https://www.crossword-compiler.com/en/help/html/databasemanager.htm),
  accessed 2026-08-22; **P2**)
- Database clues can be inserted into a filled crossword. The default shown in
  the clue editor can be most recently added, oldest, or random. The first two
  are deterministic if ties are resolved; random is evidence that a stockpile
  must state its own total ordering to satisfy INV-2. ([official clue-database
  overview](https://www.crossword-compiler.com/en/help/html/aboutcluedatabases.htm),
  accessed 2026-08-22; **P2**)

### Pattern extracted

| Dimension | Crossword Compiler pattern |
|---|---|
| Key | Normalized word index; case/accent policy configurable |
| One vs many | Multiple clue rows per word |
| Status | No built-in enum documented; custom column available |
| Date | Per-clue date stamp, used/updated by duplicate policy |
| Provenance | Default Citation + arbitrary custom columns |
| Annotation | Explanation + custom columns |
| Dedup/conflict | Update older / replace / add copy; citation-sensitive option; cleanup |
| Collection/import | Database files/folders; CSV map/import/export; merge; puzzle-file bulk add |

**Licence check:** this is a commercial application's documented data model,
not a public corpus. The vendor says an example American database is supplied,
but no open redistribution licence for that clue data was found in the
inspected documentation. It is a reference model, not a hydration source.
([official clue-database overview](https://www.crossword-compiler.com/en/help/html/aboutcluedatabases.htm),
accessed 2026-08-22; **P2/U for corpus licensing**)

---

## 6. MyCrossword

### Actual documented clue shape

- A puzzle clue has: device tags, `Solution`, `Clue`, `Explanation`, private
  `Notes`, and a “Mark as complete” checkbox. The completion flag is the closest
  surveyed analogue to ready/rough, but it is puzzle progress, not a quality
  judgement or corpus status. ([official user guide](https://www.mycrossword.co.uk/crosswords/user-guide),
  accessed 2026-08-22; **P2**)
- The current guide lists **25**, not “about 28,” device labels: `&Lit`,
  Alternation, Anagram, Charade, Container, Cryptic definition, DBE, Deletion,
  Hidden, Homophone, Lift & separate, Link, Middles, Movement, Multiple
  definitions, Partial anagram, Reversal, Reverse engineer, Sides, Spoonerism,
  Sub anagram, Substitution, Tails, Theme, and Tops. Tags are private except the
  special solver-facing handling of `Theme`. ([official guide, “Managing
  devices”](https://www.mycrossword.co.uk/crosswords/user-guide#managing-devices),
  accessed 2026-08-22; **P2**, count re-checked from the complete list)
- Enumeration derives from the display `Solution`; spaces and hyphens change
  the enumeration (`MOBILEPHONE` -> `MOBILE PHONE` changes `(11)` to `(6,5)`).
  This is a display-form field attached to a grid clue, not a normalized
  answer-key convention. ([official guide FAQ](https://www.mycrossword.co.uk/crosswords/user-guide#faqs),
  accessed 2026-08-22; **P2**)
- The sidebar exposes separate dictionary/related-word/pattern/anagram tools and
  abbreviation/indicator references. Abbreviations can be filtered to those
  listed in Chambers. The references are not documented as fields embedded in
  saved clue records. ([official guide, “Sidebar tools”](https://www.mycrossword.co.uk/crosswords/user-guide#sidebar-tools),
  accessed 2026-08-22; **P2**;
  [official toolkit](https://mycrossword.co.uk/toolkit), accessed 2026-08-22;
  **P2**)

### Collection/import and licence limits

- The inspected guide documents puzzle creation, preview, and publication, but
  no import of a shared answer->clues collection, no per-clue freshness date or
  provenance field, and no reusable answer-keyed candidate bank. After
  publication, clue edits enter a public change log, which is puzzle revision
  history rather than stockpile history. ([official user guide](https://www.mycrossword.co.uk/crosswords/user-guide),
  accessed 2026-08-22; **P2/U for absent collection functionality**)
- `t-blackwell/mycrossword` is an MIT-licensed React crossword **renderer** with
  a Guardian-shaped puzzle prop; it is not source for the hosted site's clue
  editor/database. The hosted guide's footer says “All rights reserved.” No
  reusable clue/reference corpus licence was found. ([component repository](https://github.com/t-blackwell/mycrossword),
  accessed 2026-08-22; **P1**;
  [hosted user guide](https://www.mycrossword.co.uk/crosswords/user-guide),
  accessed 2026-08-22; **P2**)

### Pattern extracted

| Dimension | MyCrossword pattern |
|---|---|
| Key | Puzzle clue/light, with display solution |
| One vs many | One current clue per puzzle entry |
| Status | Complete checkbox |
| Date/provenance | No per-clue stock fields documented; post-publication change log |
| Annotation | Explanation + private notes + 25 device tags |
| Dedup/conflict | No stockpile policy documented |
| Shared import | No clue-collection import documented |

---

## 7. `.xd` and the `xd` corpus

### Format model

- `.xd` v3 is a UTF-8, corpus-oriented, human-readable puzzle format with
  metadata, grid, clues, and optional notes sections. Standard puzzle metadata
  includes Title, Author, Editor, Copyright, and Date. ([normative `.xd` v3
  spec](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md),
  accessed 2026-08-22; **P1**)
- A clue line is `<group><number>. <clue> ~ <full answer>`; the full answer,
  including rebus expansion, makes each line independently useful. v3 can add
  arbitrary clue metadata on following lines such as `A1 ^Refs: A2 D4`.
  Minimal display markup is allowed in clue text. ([normative `.xd` Clues
  section](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md#clues-section-3),
  accessed 2026-08-22; **P1**)
- The primary object remains a puzzle. One clue line belongs to one numbered
  light; repeated answers become one-to-many only when a corpus aggregates many
  `.xd` files. Status, per-clue freshness, namespace precedence, and duplicate
  identity are not defined by the format. ([normative `.xd` spec](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md),
  accessed 2026-08-22; **P1/U for stockpile semantics**)

### Corpus/import surface and licence

- The official data page offers `xd-clues.zip` with over 6,000,000
  answer/clue usages grouped by publication-year, plus puzzle and metadata
  archives. It accepts `.puz`, `.ipuz`, `.xd`, and zip submissions and asks
  large contributors to coordinate import/organization. ([official data page](https://xd.saul.pw/data),
  accessed 2026-08-22; **P2**)
- The source pipeline imports raw puzzles, converts them to `.xd`, commits them
  to a corpus, and generates a SQLite analysis database. The public
  `puzzmo-com/xd-crossword-tools` bridge reads `.puz`, `.jpz`, UClick XML,
  Amuse JSON, Across Text, and PuzzleMe URLs and converts to `.xd`/JSON.
  ([official `xd` repository](https://github.com/century-arcade/xd), accessed
  2026-08-22; **P1**;
  [`xd-crossword-tools` README](https://github.com/puzzmo-com/xd-crossword-tools),
  accessed 2026-08-22; **P1**)
- The `xd` software repository is MIT-licensed. The official data-download page
  does not state a licence for the clue archives, and the corpus itself is not
  the software covered unambiguously by the repository's MIT notice. The clue
  archive therefore remains **licence-unverified for hydration** under INV-4.
  ([software `LICENSE`](https://github.com/century-arcade/xd/blob/master/LICENSE),
  accessed 2026-08-22; **P1**;
  [official data page](https://xd.saul.pw/data), accessed 2026-08-22;
  **P2/U for corpus licence**)

### Pattern extracted

| Dimension | `.xd` pattern |
|---|---|
| Key | Puzzle clue label; answer present inline |
| One vs many | Corpus aggregation across puzzle files |
| Status | None |
| Date | Puzzle-level Date |
| Provenance | Puzzle metadata + arbitrary clue metadata |
| Annotation | Clue markup, arbitrary `^Key:` lines, puzzle notes |
| Dedup/conflict | Outside the file-format contract |
| Shared import | Strong puzzle conversion/submission pipeline; released clue archive |

---

## 8. ipuz v2

- ipuz is a JSON puzzle interchange format with explicit `version` and `kind`
  fields. Its normative Clue value can be a string, a `[number, clue]` pair, or
  an object. The object can carry `number(s)`, label, cells, clue, hints, image,
  answer, enumeration, continued/references, type, explanation, tags,
  highlight, and location. ([ipuz v2.0.2 specification, Clue](https://libipuz.org/ipuz-spec.html#Clue),
  accessed 2026-08-22; **P1**)
- ipuz's `answer` is display/reveal data and does not change the grid. The spec
  demonstrates multi-word and punctuated display/enumeration forms such as `GO
  FOR IT` and `DR. NO`; spaces may be optional during entry, and solutions are
  case-sensitive although most applications use uppercase. This flexibility is
  intentionally too broad to serve as an implicit stockpile key-normalization
  rule. ([ipuz Enumeration and Clue sections](https://libipuz.org/ipuz-spec.html#Enumeration),
  accessed 2026-08-22; **P1**)
- Date, author, editor, publisher/publication, URL, unique id, origin,
  annotation, and notes are common **puzzle-level** fields. Per-clue source,
  freshness, rough/ready status, collection identity, deduplication, and
  precedence are not core fields. ([ipuz common fields](https://libipuz.org/ipuz-spec.html#Common-Puzzle-Fields),
  accessed 2026-08-22; **P1/U for stockpile semantics**)
- ipuz permits namespaced extension fields and defines volatility hints for
  preserving or removing unknown extensions after changes. That is a strong
  precedent for collision-safe extensibility, but an own-format stockpile can
  be simpler by keeping arbitrary entry metadata in a dedicated object.
  ([ipuz Extensions section](https://libipuz.org/ipuz-spec.html#Extensions),
  accessed 2026-08-22; **P1**)
- Puzzazz grants a perpetual, irrevocable, free licence to use the ipuz format
  for puzzle data and software; creators retain copyright in individual ipuz
  puzzle files. This clears a **format bridge**, not any imported clue corpus.
  ([ipuz licensing section](https://libipuz.org/ipuz-spec.html#Copyright-Trademarks-and-Licensing),
  accessed 2026-08-22; **P1**)

### Pattern extracted

| Dimension | ipuz pattern |
|---|---|
| Key | Puzzle clue number/cells; optional display answer |
| One vs many | One clue object per puzzle entry; no cross-puzzle collection model |
| Status/freshness | None per clue |
| Provenance | Rich puzzle-level common fields |
| Annotation | Type, explanation, tags, hints, extension fields |
| Dedup/conflict | Not defined |
| Shared import | Broad standard puzzle bridge; not a clue-corpus bridge by itself |

---

## 9. Crossword Nexus

- Crossword Nexus's official FAQ says its clue search chooses best fits using
  clues and word definitions in a large database; popular clue pages are
  generated from searches. This verifies a historical clue/definition lookup
  service, but not its storage schema. ([official FAQ](https://crosswordnexus.com/faq),
  accessed 2026-08-22; **P2**)
- Its online solver accepts PUZ, JPZ, XML, CFP, and partial ipuz, which is puzzle
  interchange rather than a known-clue collection import. ([official solver](https://crosswordnexus.com/solve/),
  accessed 2026-08-22; **P2**)
- No public clue-database schema, bulk export, corpus licence, or bring-your-own
  clue-collection import was found in the official pages or public
  `crosswordnexus` repositories inspected this session. Treat its internal
  model as **U** and do not reverse-engineer it into the stockpile design.
  ([Crossword Nexus GitHub organization](https://github.com/crosswordnexus),
  accessed 2026-08-22; **P1/U for the absent public contract**)

---

## 10. Cross-model conclusions

### 10.1 Stable patterns worth carrying forward

1. **One clue per row/object, grouped by normalized answer.** Crossword Compiler
   and corpus tables make multiplicity natural; puzzle formats show that clue
   text, display answer, annotation, and tags belong together.
2. **Keep provenance structured.** George Ho demonstrates why source, URL,
   puzzle, date, and clue number should survive separately; flattening them to
   one note makes later export and attribution weaker.
3. **Separate status from prose.** Exet's `[DRAFT]` prefix works in one editor
   but pollutes clue identity and deduplication. MyCrossword's completion
   checkbox and Crossword Compiler's custom columns favour a real field.
4. **Declare chronology semantics rather than conflating them.** A publication
   date, database-use date, revision timestamp, and “this personal clue was
   touched today” are different facts. The target-state minimum `date` needs
   one declared meaning. If it admits a publication date as the date on which
   a source record is known to have existed, that source-observation role must
   be explicit and remain distinguishable in provenance/meta from review or
   import time.
5. **Make duplicate policy explicit and preserve provenance-distinct
   occurrences.** George Ho collapses exact same-context rows but preserves
   cross-source repeats; Crossword Compiler offers update, replace, or add-copy.
   For a read-only import bridge, reporting and deterministic retention are
   safer than destructive merging.
6. **Use CSV/TSV as a bridge, not the canonical store.** Commercial and open
   tools already speak row-shaped CSV, but arbitrary metadata, namespace
   identity, and lossless round-trip need a structured own format.

### 10.2 Licence gate (INV-4), checked this session

This is an engineering hydration gate, not legal advice.

| Source | Corpus/data licence found at source? | Hydration recommendation |
|---|---|---|
| George Ho `cryptics` | ODbL 1.0 database + Database Contents License; code separately MIT ([source](https://github.com/eigenfoo/cryptics#license), accessed 2026-08-22; **P1**) | **Yes, conditional:** BYO download; converter and recipe must preserve notices/attribution and document share-alike obligations. Never bundle. |
| Guardian scraper output | No data licence stated; scraper code is MIT ([source](https://github.com/colinbarry/guardian-cryptic-crossword-scraper), accessed 2026-08-22; **P1/U**) | **No named hydration recipe yet:** code licence is not clue-content permission. |
| `xd-clues.zip` | No corpus licence stated on release page; tooling code is MIT ([data](https://xd.saul.pw/data), [code licence](https://github.com/century-arcade/xd/blob/master/LICENSE), accessed 2026-08-22; **P1/P2/U**) | **Blocked pending clarification:** format conversion is fine; corpus hydration is not cleared. |
| Anax Excel | No public file or terms found ([source](https://crypticcrosswords.net/crosswords/actually-setting/), accessed 2026-08-22; **P2/U**) | **No:** workflow precedent only. |
| Crossword Compiler example DB | No open corpus licence found in inspected vendor docs ([source](https://www.crossword-compiler.com/en/help/html/aboutcluedatabases.htm), accessed 2026-08-22; **P2/U**) | **No:** allow user-owned CSV export/import, never redistribute vendor data. |
| Exet / MyCrossword | Software/editor licences do not provide a clue corpus ([Exet](https://github.com/viresh-ratnakar/exet/blob/master/LICENSE), [MyCrossword component](https://github.com/t-blackwell/mycrossword), accessed 2026-08-22; **P1**) | Format/workflow bridges only. |
| ipuz | Format use is freely licensed; each puzzle file remains its creator's content ([source](https://libipuz.org/ipuz-spec.html#Copyright-Trademarks-and-Licensing), accessed 2026-08-22; **P1**) | Import user-owned/licensed puzzles; never infer corpus rights from the format. |

---

## 11. Comparison mapped to crosswordsmith's obligations

“Supports” means the external model has the concept, not that its exact
semantics should be copied.

| Model | Answer-key fit | Multiple clues | Status | Freshness/date | Provenance | Opaque annotation | Collection/import | Dedup/conflicts | Fit to target obligations |
|---|---|---:|---|---|---|---|---|---|---|
| **Exet** ([README](https://github.com/viresh-ratnakar/exet/blob/master/README.md), accessed 2026-08-22; **P1/P2**) | Weak: light-keyed | No candidate list | `[DRAFT]` in text | Revision-only | Puzzle-level | Strong clue annotation | Puzzle import; corpus search only | Revision dedup | Field/workflow precedent, not collection model |
| **George Ho** ([schema](https://cryptics.georgeho.org/data), accessed 2026-08-22; **P1**) | Good after grouping answer | Yes | None | Publication date | Excellent row-level | Definition only publicly | CSV/JSON/SQLite | Exact-context SQL dedup | Best hydration source and provenance template |
| **Guardian scraper** ([source](https://github.com/colinbarry/guardian-cryptic-crossword-scraper/blob/master/index.js), accessed 2026-08-22; **P1**) | Good after grouping solution | Yes | None | None | Crossword id/number/direction | None | CSV generator | None | Useful minimal CSV bridge; licence/provenance inadequate |
| **Anax Excel** ([article](https://crypticcrosswords.net/crosswords/actually-setting/), accessed 2026-08-22; **P2/U**) | Implied only | Yes in workflow | Ready vs sketch in prose | Age matters in prose | Unknown | Unknown | Personal spreadsheet only | Unknown | Validates user need; no verifiable schema |
| **Crossword Compiler** ([docs](https://www.crossword-compiler.com/en/help/html/databasemanager.htm), accessed 2026-08-22; **P2**) | Strong normalized word index | Yes | Custom field | Per-clue date | Citation/custom fields | Explanation/custom fields | DB identity; CSV/merge/bulk puzzle import | Rich explicit choices | Closest full reference model; storage/edit posture conflicts |
| **MyCrossword** ([guide](https://www.mycrossword.co.uk/crosswords/user-guide), accessed 2026-08-22; **P2**) | Weak: puzzle light/display solution | No candidate list | Complete boolean | Change log only | None per clue | Explanation, notes, 25 tags | No collection import documented | None documented | Strong optional-metadata precedent only |
| **`.xd`** ([spec](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md), accessed 2026-08-22; **P1**) | Good after corpus grouping | Yes across puzzles | None | Puzzle Date | Puzzle headers + arbitrary clue metadata | Strong | Many puzzle imports; clue archive | Outside spec | Best plain-text puzzle bridge; corpus licence unresolved |
| **ipuz** ([spec](https://libipuz.org/ipuz-spec.html#Clue), accessed 2026-08-22; **P1**) | Optional display answer, light-keyed | Across puzzles only | Type/tags, not status | Puzzle date | Rich puzzle fields | Strong clue object/extensions | Broad puzzle interchange | Outside spec | Best JSON puzzle bridge; not canonical stockpile |
| **Crossword Nexus** ([FAQ](https://crosswordnexus.com/faq), accessed 2026-08-22; **P2/U**) | Internal, undocumented | Evidently lookup corpus, schema unknown | Unknown | Unknown | Unknown | Unknown | Puzzle solver import only | Unknown | No usable public model |

### Obligation-by-obligation evidence verdict

| crosswordsmith obligation | Strongest external evidence | Design pressure |
|---|---|---|
| Normalized answer key | Crossword Compiler's explicit case/accent index policy; George Ho's display-answer rows | State one normalization contract; do not inherit display spelling implicitly. |
| Multiple clue candidates | Crossword Compiler rows; George Ho/`xd` corpus aggregation | Canonical entry array, never one `answer: clue` scalar. |
| `rough` / `ready`, extensible | Anax's sketches vs usable clues; MyCrossword complete flag; Exet draft marker | Store status as a field, user supplied; avoid embedding it in clue text. |
| Freshness | CC per-clue date; Anax's ideas aging; George Ho publication date contrast | Define `date` semantics precisely; if publication is the source-observation date, preserve that role rather than relabelling it as review time. |
| Provenance | George Ho row schema; CC Citation/custom fields; `.xd`/ipuz puzzle metadata | Structured provenance plus opaque extension area. |
| Collection identity / namespaces | CC database files/folders; replaceable George Ho download | One collection identity per canonical file is the simplest proven unit. |
| Deterministic surfacing | CC's oldest/newest/random menu demonstrates the choice; no format supplies a total rule | crosswordsmith must define a total cross- and within-namespace ordering itself. |
| Diffable, hand-editable storage | `.xd` human-readable text; CSV bridges; crosswordsmith sorted-key JSON precedent | Canonical sorted-key JSON; row-shaped TSV/CSV only at the boundary. |
| Lossless own round-trip + bulk bridges | ipuz rich clue object/extensions; CC CSV column mapping; `.xd` clue metadata | Preserve unknown entry metadata; publish explicit lossy bridge mappings. |
| Add-only personal write surface | No surveyed tool exactly matches; Anax accumulates, CC fully mutates | This is a deliberate crosswordsmith constraint, not borrowed convention. |
| Tens-of-thousands scale | CC SQLite; George Ho 660k rows; `xd` 6m usages | Flat JSON is plausible for the committed scale, but import converters must stream/profile rather than assume tiny files. |
| INV-4 hydration | George Ho explicit ODbL/DbCL; all other inspected corpus licences missing/unclear | Start with George Ho only; require a fresh recorded licence check per named recipe. |

## 12. Honesty pins for the design pass

- **Anax's columns are unknown.** The evidence supports an accumulating personal
  sheet with rough-vs-usable and age concerns, not a public community schema.
- **Open-source software is not open clue content.** MIT on a scraper/parser is
  not enough to clear downloaded newspaper clues for hydration.
- **George Ho's date is publication/source observation, not editorial
  freshness.** Import may map it to a broadly defined source-observation date,
  but must not silently reinterpret it as “last edited” or “last considered
  useful.”
- **Published corpora omit useful private fields.** George Ho's annotation and
  review fields are intentionally absent from the public table; converters must
  map only what the download actually contains.
- **Puzzles are not stockpiles.** Exet, MyCrossword, `.xd`, and ipuz demonstrate
  metadata shapes and bridges but do not settle namespace identity, duplicate
  identity, or precedence.
- **Crossword Compiler's random/default choices are not a determinism contract.**
  crosswordsmith must add a total tiebreak rather than stop at “newest ready.”
- **No surveyed system matches the add-only tooling surface.** Append-only
  personal writes plus direct-file curation remain a product decision grounded
  in crosswordsmith's diffable-CLI posture, not an external standard.
