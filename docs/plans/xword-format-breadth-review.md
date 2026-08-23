# xword format-breadth post-implementation review tracker

**Status:** CLOSED (2026-08-23). All 13 findings have an implemented or recorded
disposition; the full verification battery passed with the documented parity
baseline unchanged.

This tracker records the multi-agent review of the six-commit implementation
range `8fbd931...705001d` for
[`xword-format-breadth.md`](xword-format-breadth.md). It is the durable source of
truth for review follow-up; the completed implementation plan remains the source
for the original scope and acceptance contract.

The review was read-only. Three independent axes covered repository standards,
spec fidelity, and adversarial runtime behaviour. A second independent pass
validated material impact: 10 findings confirmed, two were partial, and XR-13
was rejected. The implementation order is P0 → P1 → P2; P3 items are
documentation/disposition work. The existing suite was green at review time,
so adopted fixes need the missing regression cases below rather than relying on
current coverage.

## Closeout rules

- Keep each item open until its **Close when** condition is met. A documented
  rejection with rationale may close a judgement call or contract conflict;
  runtime correctness findings require code plus regression coverage.
- Resolve contract conflicts in [`xword-spec.md`](../xword-spec.md) before or in
  the same commit as the corresponding implementation. Preserve D7's
  fail-strict-on-structure rule.
- Use self-made fixtures only. The gxd/xd-clues corpus remains outside the
  provenance boundary (D14/INV-4).
- Run the verification battery at the end, then set this document to `CLOSED`
  with the closing commits and final dispositions. No open checkbox may remain.

## Register

| ID | Axis | Validation | Priority | Summary | Status |
|---|---|---|---:|---|---|
| XR-01 | Runtime | Confirmed | P0 | `.xd` grid rows beginning `##` are parsed as headers | [x] Fixed |
| XR-02 | Spec | Confirmed | P2 | Uppercase rebus keys redefine ordinary A-Z cells | [x] Fixed |
| XR-03 | Runtime | Confirmed | P2 | Literal XD-style clue text is corrupted on round-trip | [x] Fixed |
| XR-04 | Runtime | Confirmed | P1 | Multiline title/author emits invalid `.xd` | [x] Fixed |
| XR-05 | Runtime | Confirmed | P1 | Malformed loadable `.puz` extensions leak raw exceptions | [x] Fixed |
| XR-06 | Spec | Confirmed | P2 | Dependency-stack `ImportError` mapping is incomplete | [x] Fixed |
| XR-07 | Spec | Confirmed | P2 | `.xd` writer has an undocumented nine-rebus ceiling | [x] Limit specified |
| XR-08 | Spec | Confirmed | P3 | Barred `--to puz` acceptance language conflicts with read-only policy | [x] Clarified |
| XR-09 | Runtime | Partial | P2 | Non-circle GEXT bits drop without warning | [x] Warning adopted |
| XR-10 | Standards | Confirmed | P2 | README overview still lists only three data formats | [x] Fixed |
| XR-11 | Spec | Confirmed | P3 | Canonical spec phase status is stale | [x] Fixed |
| XR-12 | Spec | Partial | P3 | T6 changed locked XD rules without a recorded conflict disposition | [x] Recorded |
| XR-13 | Standards | Rejected | P3 | Path byte-reading/error translation is duplicated | [x] No change |

## Runtime findings

### XR-01 — `##` grid-row/header collision

**Problem.** [`formats/xd.py`](../../xword/src/xword/formats/xd.py)'s
`_HEADER_RE` matches every line beginning `##`, and `_split_sections()` uses it
both to choose explicit mode and to change sections. A valid grid row such as
`##A` is therefore discarded as an unknown header. An implicit file containing
such a row is misclassified as explicit.

This is not hypothetical: the
[upstream v3 format example](https://github.com/century-arcade/xd/blob/master/doc/xd-format.md)
contains `##DRUB#CANASTAS`. The bundled 17-clue Board also emits rows beginning
with multiple blocks; its canonical `.xd` output cannot be parsed back because
those rows disappear.

**Close when:**

- header recognition distinguishes supported explicit headers from grid data;
- unknown explicit sections still skip their contents as required;
- explicit and implicit self-made files with rows beginning `##` parse; and
- `bundled_17` survives `Board -> xd -> Board` semantically.

Add focused section-splitting tests plus the `bundled_17` round-trip regression.

**Disposition (2026-08-23): fixed.** Explicit headers require whitespace after
`##`, so leading-block grid rows remain data. Explicit, implicit, unknown-section,
and `bundled_17` semantic round-trip regressions cover the boundary.

### XR-03 — literal clue markup is lossy

**Problem.** `_serialize_clues()` emits clue strings containing `{/.../}`,
`{*...*}`, `{_..._}`, or `{-...-}` unchanged, while `_parse_clues()` interprets
and strips them as XD markup. For example, an ipuz clue `Use {/literal/} syntax`
round-trips as `Use literal syntax`. Clues are structure in the §10 fidelity
table, so silent change is not permitted.

**Close when:** XD serialization either preserves such literal text losslessly
under a documented encoding or fails strict with an actionable ipuz/Exolve
remedy. Add one case for every supported markup delimiter and an idempotence
assertion.

**Disposition (2026-08-23): fixed.** XD has no literal-markup escape, so the
serializer fail-stricts with the ipuz/Exolve remedy. All four v3 delimiters are
covered; ordinary canonical idempotence remains covered separately.

### XR-04 — multiline metadata emits an invalid artifact

**Problem.** `_serialize_metadata()` interpolates title and author directly into
line-oriented `Key: value` records. A title such as `one\ntwo` serializes
successfully but fails on parse with `invalid .xd metadata line: 'two'`.

**Close when:** title/author containing `\n` or `\r` are either represented
losslessly according to a documented XD rule or fail strict before any output
is written. Add library and CLI `--out` tests; the latter must prove the
destination remains untouched on failure.

**Disposition (2026-08-23): fixed.** XD serialization fail-stricts on CR/LF in
title or author with the ipuz/Exolve remedy. Library coverage spans both fields
and separators; the CLI regression proves an existing `--out` file is untouched.

### XR-05 — post-load pypuz exceptions escape the domain boundary

**Problem.** [`formats/puz.py`](../../xword/src/xword/formats/puz.py) wraps only
`puz.load()`. Rebus/markup construction, rebus lookup, and clue numbering happen
outside that boundary. A loadable payload with a `GRBS` rebus table but no
matching `RTBL` raises raw `KeyError`; too few clues can raise raw `IndexError`.
The CLI catches only `XwordError`, so users see a traceback.

**Close when:** malformed input anywhere in the pypuz-to-Board mapping produces
one clean `invalid .puz input: ...` domain error without hiding xword's own
intentional `XwordError` messages. Add self-made malformed-extension and
clue-count fixtures or in-memory fixture builders, plus CLI no-traceback tests.

**Disposition (2026-08-23): fixed.** The adapter now wraps the complete pypuz
load-and-map boundary while passing intentional `XwordError`s through. In-memory
self-made mutations cover a missing rebus table and clue, plus CLI traceback
suppression.

### XR-09 — non-circle GEXT flags disappear silently

**Problem.** The `.puz` reader masks GEXT markup down to `Circled` and silently
drops `PreviouslyIncorrect`, `Incorrect`, and `Revealed`. These bits have no
Board home, but §9/§10 requires source-side extras to use the parse-warning
channel.

**Close when:** each present unsupported GEXT class produces a deterministic,
deduplicated parse warning ahead of target-side warnings; `-q` silences it.
Add mixed circle/unsupported-bit coverage so the circle still maps correctly.

**Disposition (2026-08-23): warning adopted.** Incorrect/revealed GEXT bits are
transient source annotations with no Board home, so they use the existing D7
parse-warning channel. Warnings aggregate deterministically by flag while circle
bits remain structural.

## Spec findings

### XR-02 — uppercase rebus keys override ordinary cells

**Problem.** `_parse_rebus()` accepts any one-character key, and `_parse_grid()`
consults the rebus map before recognizing uppercase letters. `Rebus: A=HEART`
therefore changes every ordinary grid `A` to `HEART`. Spec §9.2 reserves
uppercase A-Z for solution letters and describes digits/symbols as ordinary
rebus keys.

**Close when:** reserved grid characters are rejected as rebus keys with a
clear domain error, while digits/supported symbols and lowercase Special rebus
keys retain coverage. Include `A`, `#`, `_`, and `.` in the reserved-token test
matrix.

**Disposition (2026-08-23): fixed.** Uppercase solution letters plus
block/unfilled tokens `#`, `_`, and `.` are rejected during Rebus-header parse;
ordinary digit and lowercase Special mappings retain their round-trip tests.

### XR-06 — incomplete dependency-stack `ImportError` contract

**Problem.** D13 says an `ImportError` anywhere in the optional dependency stack
maps to the `xword[puz]` install hint. `_pypuz()` does so, but `puz.load()` is
caught by the generic invalid-input handler, so a load-time `ImportError` gets
the wrong error.

**Close when:** import failures from both adapter import and load-time dependency
use produce the single pinned install-hint form, while malformed bytes still
produce the invalid-input form. Test the branches independently without
requiring packages to be uninstalled.

**Disposition (2026-08-23): fixed.** `ImportError` from the full pypuz mapping
boundary now uses the optional-extra hint; independent adapter-import,
load-time-import, and malformed-input tests pin the three paths.

### XR-07 — ordinary rebus capacity is unspecified and partial

**Problem.** The §10 fidelity table marks `.xd` rebus support as lossless, while
the canonical writer fails on the tenth distinct ordinary rebus. The upstream
format permits digits, most symbols, and printable Unicode keys, but the local
emit contract says only "digits" and does not state a capacity limit or token
sequence.

**Close when:** make and record one explicit decision:

- define a deterministic collision-free token sequence that preserves every
  Board-representable rebus supported by XD; or
- document the structural capacity limit and fail-strict boundary, with tests
  immediately below, at, and above it.

The fidelity table, §9.2 canonical rules, implementation, and tests must agree.

**Disposition (2026-08-23): limit accepted and specified.** Canonical ordinary
rebuses remain the deterministic digits `1`–`9`; a tenth distinct expansion
fails strict toward ipuz/Exolve. The §9.2 rule and fidelity table now state the
limit, with below/at/above boundary tests.

### XR-08 — barred `--to puz` wording conflict

**Problem.** The implementation plan's acceptance list says bars fail strict
toward both new formats and name ipuz/Exolve. The read-only D13 boundary says
every `--to puz` request fails with the kotwords offload. The implementation
correctly takes the read-only branch before inspecting Board features.

**Close when:** amend the acceptance language to apply target-side bar fidelity
only to `.xd`, explicitly exempting `.puz` because it has no write path. Keep
the existing kotwords test and barred-to-XD test.

**Disposition (2026-08-23): clarified.** The acceptance text now scopes barred
target fidelity to XD and keeps every PUZ write on the kotwords read-only path.

### XR-11 — phase status is stale

**Problem.** [`xword-spec.md`](../xword-spec.md) still says only Phases 0-3A are
done even though [`xword-status.md`](../xword-status.md) marks Phase 3B format
breadth complete.

**Close when:** the spec header and phasing/status prose identify Phase 3B as
done and agree with the tracker.

**Disposition (2026-08-23): fixed.** The spec header and phasing prose now mark
Phases 0–3B done and agree with the status tracker.

### XR-12 — discovered XD rules lack an explicit disposition

**Problem.** Final commit `705001d` added gray normalization and lowercase keys
for Special rebuses to the normative contract while closing T6. The lowercase
rule agrees with upstream v3, but the handoff required genuine conflicts to be
flagged rather than silently rewriting locked decisions.

**Close when:** add a short dated decision note to the original plan or spike
findings recording both discoveries, the upstream basis, and why each mapping
is lossless. If either mapping is rejected on review, update spec, code, and
tests together instead.

**Disposition (2026-08-23): recorded.** The completed plan now explains gray
normalization for binary XD shading and the upstream lowercase-key requirement
for cells that combine Special styling with a rebus.

## Standards findings

### XR-10 — README overview is stale

**Problem.** [`README.md`](../../README.md)'s opening overview says the Python
companion handles native/ipuz/Exolve, while its later usage section correctly
lists `.xd` and read-only `.puz`. AGENTS.md designates README as the canonical
project overview.

**Close when:** the opening overview names all five data formats and clearly
marks `.puz` read-only without duplicating the detailed usage section.

**Disposition (2026-08-23): fixed.** The overview now names native, ipuz,
Exolve, XD, and read-only binary PUZ while leaving install/usage detail in the
existing companion section.

### XR-13 — duplicated path-byte reader

**Problem.** [`cli.py`](../../xword/src/xword/cli.py)'s `_read_input()` and the
nested reader in `_read_diff_inputs()` independently implement
`Path.read_bytes()` plus `OSError.strerror` normalization and `XwordError`
translation. This is a judgement-call Duplicated Code smell, not a documented
hard violation.

**Close when:** either extract one small reader that accepts the diagnostic
context and prove all existing CLI error text unchanged, or record a no-change
disposition explaining why the two command contexts should stay separate.

**Disposition (2026-08-23): rejected.** The two four-line branches intentionally
own different command diagnostics, no repository rule requires extraction, and
a shared helper would relocate rather than remove that distinction. No code
change or test churn is justified.

## Final verification

Run after all adopted fixes and documentation dispositions:

```sh
cd xword
uv run pytest
uv run --extra puz pytest
cd ..
make test-xword
make xword-parity
make test
git diff --check
```

`make xword-parity` retains its documented best-effort stop condition: Exolve
should remain byte-identical and the known ipuz JSON-formatting difference is
not follow-up scope. Review all new fixtures for self-made provenance before
closing this tracker.

### Closeout results (2026-08-23)

- Review baseline: `388569b`; P0 fix: `7bf0262`; P1 fixes: `0a45596`;
  remaining behavior/contracts/dispositions: `3eb9c77`.
- Base-install and `xword[puz]` test batteries passed; optional-only skips
  remained expected.
- Native battery: 562 passed, all goldens and CLI/stderr contracts passed.
- Parity: Exolve byte-identical; ipuz retained its documented formatting-only
  89-line diff.
- `git diff --check` passed. Malformed PUZ cases are in-memory mutations of the
  existing self-made S8 fixtures; no external corpus data was added.
