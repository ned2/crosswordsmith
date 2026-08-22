# Clue stockpile — target state

Status: PRE-DECISION-PASS direction document. This is the input to the OD-8
decision pass for design-spec §8.5's ★ "clue stockpile keyed by answer" row;
it commits a *target state and its data-model obligations*, not yet a spec.
The eventual DP-n entry will resolve the open decisions listed at the foot;
phases land incrementally behind their own specs/plans.

Evidence base: [`../research/setter-tool-landscape-2026.md`](../research/setter-tool-landscape-2026.md)
(unserved across both verification passes) and
[`../cryptic-setter-research.md`](../cryptic-setter-research.md) #11
(Anax's shared answer→clues sheet; Crossword Compiler's SQLite clue DB).

---

## Problem

Cryptic setters accumulate candidate clues per answer over years — a personal
corpus that no surveyed tool serves in an open, scriptable way. crosswordsmith
is already the right container shape (answer-keyed layouts, opaque per-word
`meta`, emit-time join) but has no stockpile concept: clues are single-shot
`meta.clue` strings authored per puzzle, and there is nowhere to keep the ones
that didn't get used, the rough drafts, or the ones harvested from past grids.

## Target state

Three user capabilities, deliberately incremental:

1. **Bring your own collections.** A user can point the toolchain at one or
   more clue collections they already hold, in a documented, open, diffable
   file format. Collections are read-only *inputs* to the answer-keyed join;
   the engine never mutates a collection it does not own.

2. **Hydrate from notable public collections.** First-class, recipe-level
   import paths exist for well-known publicly shared corpora (community
   answer→clue sheets and their kin). Because third-party clue data carries
   heterogeneous licensing, hydration is **bring-your-own-download**: the
   format is documented, converters/checks are provided where a source is
   license-clean, and nothing third-party is ever bundled into the repo
   (INV-4 posture).

3. **A personal, namespaced, accumulating collection.** The user owns a
   collection that grows over time — and the toolchain's entire write surface
   for it is **append a new clue entry**. Nothing more sits on top: no
   curation commands, no status-lifecycle management, no retract/edit verbs.
   Accumulation beyond adding (fixing a typo, promoting rough → ready,
   removing a dud) happens by editing the collection file directly — it is
   deliberately plain, sorted-keys JSON so hand edits are exactly as natural
   as any verb. Their personal namespace stays **separate** from every
   imported collection: imports refresh without clobbering personal entries,
   and every surfaced clue remains attributable to the namespace it came
   from.

Cross-cutting: whatever subset is built, a placed word can surface its
accumulated clue candidates deterministically, and the whole corpus stays
plain files — git-diffable, scriptable, no server, no database.

## Data-model obligations (what any design must support)

These are the load-bearing requirements the eventual schema must satisfy;
they are committed here so incremental phases don't paint us into a corner.

- **Answer-keyed records**, keyed on a *normalized* answer form decided once
  (the engine distinguishes display form `DON'T` from placed letters `DONT`;
  the key convention must pick one and map deterministically).
- **Multiple clues per answer**, each carrying at minimum: clue text,
  status (`rough` | `ready`, extensible set), a freshness date, and
  provenance (source collection / origin note). Free-form annotation must
  survive round-trips (opaque-passthrough precedent, like word `meta`).
- **Collection identity as a first-class concept**: a collection is a unit
  with a name/namespace; the personal namespace is just a distinguished one.
  Query-time joins may span collections; writes target exactly one.
- **Deterministic surfacing**: when multiple candidates exist, selection is a
  stated, reproducible rule (e.g. ready > rough, then freshest date, then a
  total tiebreak) — INV-2 applies to anything the tool emits.
- **Diffable storage**: plain files in house JSON style (sorted keys),
  friendly to git review — consistent with everything else this toolchain
  emits.
- **Lossless own-format round-trip** and **bulk import/export bridges** to
  common external shapes (spreadsheet-style TSV/CSV rows of
  answer/clue/status/date being the obvious lingua franca for Anax-class
  sheets).
- **An add-only write surface for the personal namespace**: tooling appends
  new entries (with their status/date/provenance supplied at add time); it
  never rewrites, reorganizes, or curates existing ones. The schema still
  *represents* updates — any field may be changed by editing the file, which
  is the sanctioned path for everything beyond adding.
- **Scale posture**: personal collections are thousands of entries; hydrated
  public ones may reach tens of thousands. Sorted flat JSON suffices; if it
  ever doesn't, that's a new decision, not a schema guess today.

## Non-goals (restated so they survive contact with enthusiasm)

- No clue composition, surface-reading judgement, or quality scoring of prose
  — humans (or Exet) do the craft; we are the answer-keyed container
  (design principle 3).
- No bundled third-party clue corpora, ever, regardless of how convenient
  (INV-4; hydration stays bring-your-own-download).
- No server, sync, multi-user editing, or community sharing platform.
- No solver coupling: stockpiles ride the emit-time join only; placement and
  numbering never see them (INV-1 / AC-X-1).

## Incremental delivery sketch

Each phase is independently valuable and gated by its own spec amendment +
plan; none commits later ones.

- **A — Format & convention.** The collection schema, answer-key
  normalization rule, and docs; usable day one as a hand-maintained
  convention (old scope "A" from the OD-8 unpacking).
- **B — Read-only join.** Engine surfaces stockpile candidates at emit
  (`--stockpile` class flag(s), deterministic precedence rule, conflict/
  skip reporting); defaults off, goldens untouched when absent.
- **C — Add-path for the personal namespace.** An append-entry operation
  with namespace isolation guarantees (likely xword-side; engine CLI stays
  minimal — decision for the phase's own plan). No other write verbs: edits
  and removals are direct file edits, by design.
- **D — Hydration recipes.** Converters + verified recipes for named public
  sources, each added only with a clean-license check recorded.

## Open decisions carried into the OD-8 pass

1. Answer-key normalization (display form vs placed-letter form; case;
   separators).
2. Collection file layout: one file per collection (namespace = file)?
   Schema versioning via additive-optional fields vs an explicit
   `schemaVersion` (it is a standalone interchange file — may want the
   explicit field, unlike layout payloads).
3. Surfacing precedence across AND within namespaces (does personal beat
   imported? what does the emitted record look like — promoted `meta.clue`,
   a `meta.stockpile` echo, or both?).
4. CLI surface: flag names, missing/malformed-collection behavior, where
   counts/conflicts report (diagnostics sub-object vs verbose stderr).
5. Which verb surface owns the add-entry operation (xword vs engine), and
   the export/import bridges' exact formats.
6. Status vocabulary: freeze `rough|ready` or allow open tags?

None of these block phase A's direction; all must be closed by the DP entry
before code lands.
