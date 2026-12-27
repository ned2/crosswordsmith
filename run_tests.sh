#!/usr/bin/env bash
#
# run_tests.sh - run the full crosswordsmith test suite.
#
# Three layers:
#   1. plunit unit/integration tests (tests/*.plt) via tests/run_tests.pl
#   2. golden-output regression: deterministic crosswordsmith CLI runs whose
#      stdout must match tests/golden/ byte-for-byte
#   3. CLI exit-code contract checks (e.g. AC-LINT-2: FAIL -> non-zero)
#
# Layers 2 and 3 run twice: on the crosswordsmith script, then on the saved
# state that `make cli` builds from it (bin/crosswordsmith).
#
#   ./run_tests.sh              # everything
#   ./run_tests.sh --cli FILE   # layers 2 and 3 only, on the command FILE
#
# Exits non-zero if any layer fails. Run from anywhere.

set -u
cd "$(dirname "$0")"

status=0
CLI=./crosswordsmith
cli_only=false
if [ "${1:-}" = --cli ]; then
    CLI="${2:?usage: run_tests.sh --cli FILE}"
    cli_only=true
fi

if ! $cli_only; then
    echo "=== plunit tests ==="
    if swipl -q tests/run_tests.pl; then
        echo "plunit: OK"
    else
        echo "plunit: FAILED"
        status=1
    fi
fi

# check_golden <name> <golden-file> -- <command...>: run the command, compare
# its stdout (stderr discarded) byte-for-byte against the golden file.
check_golden() {
    local name="$1" golden="$2"; shift 2
    local actual; actual="$(mktemp)"
    "$@" 2>/dev/null > "$actual"
    if diff -u "$golden" "$actual" >/dev/null; then
        echo "golden ($name): OK"
    else
        echo "golden ($name): FAILED (output differs from $golden)"
        diff -u "$golden" "$actual" | head -40
        status=1
    fi
    rm -f "$actual"
}

# check_exit <name> <expected-code> <command...>: run the command (stdout +
# stderr discarded) and assert its exit status. Covers the AC-LINT-2 exit-code
# contract (FAIL -> non-zero), which check_golden cannot (it discards the code).
check_exit() {
    local name="$1" want="$2"; shift 2
    "$@" >/dev/null 2>&1
    local got=$?
    if [ "$got" -eq "$want" ]; then
        echo "exit ($name): OK (exit $got)"
    else
        echo "exit ($name): FAILED (got exit $got, want $want)"
        status=1
    fi
}

# check_fail_report <name> <command...>: assert a clean fill-failure (exit 1,
# a `fill:`-framed stderr line, and NO raw internal throw). Distinguishes the
# clean report from an uncaught engine error, which check_exit (code only)
# cannot - both exit 1. The fill: match is unanchored because hooked seed
# errors render behind print_message's "ERROR: [Thread main] " prefix.
check_fail_report() {
    local name="$1"; shift
    local err; err="$("$@" 2>&1 >/dev/null)"; local got=$?
    if [ "$got" -eq 1 ] \
       && printf '%s' "$err" | grep -q 'fill:' \
       && ! printf '%s' "$err" | grep -qi 'Domain error\|unique_key_pairs'; then
        echo "fail-report ($name): OK"
    else
        echo "fail-report ($name): FAILED (exit $got)"; printf '%s\n' "$err" | head -3; status=1
    fi
}

echo
echo "=== golden output regression (the crosswordsmith CLI, end to end) ==="
check_golden "arrange fixed" \
    tests/golden/arrange_bundled_17_fixed.json \
    "$CLI" arrange --strict --size 17 --input fixtures/bundled_17_clues.pl
check_golden "arrange max" \
    tests/golden/arrange_toc_demo_max.json \
    "$CLI" arrange --strict --max-size 25 --input fixtures/toc_demo.pl
check_golden "arrange fragment" \
    tests/golden/arrange_bundled_17_fragment.json \
    "$CLI" arrange --strict --fragment fixtures/bundled_17_fragment.json --input fixtures/bundled_17_clues.pl
# The thin spelling of the same fragment against the SAME golden file:
# byte-identity between the two forms is AC-FRAG-4 itself.
check_golden "arrange fragment (thin form)" \
    tests/golden/arrange_bundled_17_fragment.json \
    "$CLI" arrange --strict --fragment fixtures/bundled_17_fragment_thin.json --size 17 --input fixtures/bundled_17_clues.pl
check_golden "arrange candidates" \
    tests/golden/arrange_bundled_17_candidates.json \
    "$CLI" arrange --strict --candidates 3 --size 17 --input fixtures/bundled_17_clues.pl
check_golden "lint toc" \
    tests/golden/lint_bundled_17_toc.json \
    "$CLI" lint --profile toc tests/golden/arrange_bundled_17_fixed.json
check_golden "export ipuz" \
    tests/golden/export_bundled_17.ipuz \
    "$CLI" export --to ipuz tests/golden/arrange_bundled_17_fixed.json
check_golden "export exolve" \
    tests/golden/export_bundled_17.exolve \
    "$CLI" export --to exolve tests/golden/arrange_bundled_17_fixed.json
# Titled+authored layout: byte-pins the title/author pass-through added in P1
# (ipuz title+author keys; Exolve exolve-title + exolve-setter).
check_golden "export ipuz (titled+authored)" \
    tests/golden/export_titled.ipuz \
    "$CLI" export --to ipuz fixtures/titled_layout.json
check_golden "export exolve (titled+authored)" \
    tests/golden/export_titled.exolve \
    "$CLI" export --to exolve fixtures/titled_layout.json
# Styled layout: byte-pins the closed-subset cell-styling pass-through added
# in P3 (ipuz object-form puzzle cells with StyleSpec; Exolve '@' decorators
# + exolve-colour directives).
check_golden "export ipuz (styled)" \
    tests/golden/export_styled.ipuz \
    "$CLI" export --to ipuz fixtures/styled_layout.json
check_golden "export exolve (styled)" \
    tests/golden/export_styled.exolve \
    "$CLI" export --to exolve fixtures/styled_layout.json
check_golden "fill 3x3" \
    tests/golden/fill_3.json \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt
# Seeded fill, canonical and thin seed spellings against the SAME golden file:
# byte-identity between the two forms is the fill analogue of AC-FRAG-4.
check_golden "fill seeded (canonical)" \
    tests/golden/fill_3_seeded.json \
    "$CLI" fill --grid fixtures/fill_grid_split3.json --seeds fixtures/fill_seed_cow_top.json --dict fixtures/dict_cow_pig.txt
check_golden "fill seeded (thin form)" \
    tests/golden/fill_3_seeded.json \
    "$CLI" fill --grid fixtures/fill_grid_split3.json --seeds fixtures/fill_seed_cow_top_thin.json --dict fixtures/dict_cow_pig.txt
# RNG-seeded fill (§8.4b, AC-FILL-10; --seed = PRNG, unrelated to --seeds
# above): byte-pins one alternative fill. Reproducibility is the golden
# passing at all; genuine perturbation is its committed divergence from
# fill_3.json (same grid + dict, no flag).
check_golden "fill --seed 7 (§8.4b RNG)" \
    tests/golden/fill_3_rng_seed7.json \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt --seed 7
# Scored fill (§8.4a, AC-FILL-5/-7): the default `score >= 1` prune excludes
# the fixture's score-0 entry; --min-score 50 flips the fill to the all-clean
# square; the --report-json sidecar is byte-pinned while stdout stays the
# canonical layout (compared against its own golden in the same run).
check_golden "fill scored (default prune)" \
    tests/golden/fill_scored.json \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/dict_scored_sample.txt
scored_report="$(mktemp)"
check_golden "fill scored --min-score 50" \
    tests/golden/fill_scored_min50.json \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/dict_scored_sample.txt --min-score 50 --report-json "$scored_report"
if diff -u tests/golden/fill_scored_min50_report.json "$scored_report" >/dev/null; then
    echo "golden (fill scored report json): OK"
else
    echo "golden (fill scored report json): FAILED (differs from tests/golden/fill_scored_min50_report.json)"
    diff -u tests/golden/fill_scored_min50_report.json "$scored_report" | head -10
    status=1
fi
rm -f "$scored_report"
# Scale golden (fill bench Phase 0): a 15x15 stock grid filled from full ENABLE.
# Locks byte-identity of a realistic-scale fill (~10.7M search inferences, a few
# seconds CLI). Stdout byte-compared; stderr (the --verbose summary path) discarded.
check_golden "fill 15 bench" \
    tests/golden/fill_15_bench.json \
    "$CLI" fill --grid fixtures/fill_grid_15a.json --dict fixtures/dict/enable1.txt
# Bundled-lexicon golden (DP-9): the README demo pairing, end to end — the
# shipped amer11 stock grid filled from the shipped CWL clean-floor derivative
# (~6s CLI; mean 78.1 / 0 below-clean when produced). Byte-pins the pairing so
# artifact drift or an engine change shows up as an explicit golden diff.
check_golden "fill cwl50 amer11 (bundled pairing)" \
    tests/golden/fill_cwl_amer11.json \
    "$CLI" fill --grid grids/amer11.json --dict dicts/cwl50.dict
# The grid generator on a shipped rubric with every default (§8.3a, AC-GRID-2).
check_golden "grids cryptic-15" \
    tests/golden/grids_cryptic_15.json \
    "$CLI" grids --rubric rubrics/cryptic-15.json
# american-15 is the slow rubric (~25s), so it runs once, not again on the
# saved state. It covers AC-GRID-8 for that rubric.
if ! $cli_only; then
    check_golden "grids american-15" \
        tests/golden/grids_american_15.json \
        "$CLI" grids --rubric rubrics/american-15.json
fi

echo
echo "=== CLI exit-code contract (AC-LINT-2) ==="
# A FAIL-severity verdict under an enforcing profile must exit non-zero...
check_exit "lint blocked-uk FAIL -> nonzero" 1 \
    "$CLI" lint --profile blocked-uk fixtures/lint_fail_layout.json
# ...while PASS/WARN (advisory toc never FAILs) exits zero.
check_exit "lint toc PASS/WARN -> zero" 0 \
    "$CLI" lint --profile toc tests/golden/arrange_bundled_17_fixed.json
# A --no-<bool> negation (optparse auto-negates booleans) is an undocumented
# flag name and must be rejected, not silently accepted (AC-CLI-2, R9). Without
# the guard this run would be accepted (best_effort(false) -> still strict) -> 0.
check_exit "arrange --no- flag rejected" 1 \
    "$CLI" arrange --no-best-effort --size 17 --input fixtures/bundled_17_clues.pl
# --size (exact NxN) and --max-size (ceiling + tight-square crop) are mutually
# exclusive framings; supplying both is a usage error, not a silent precedence.
check_exit "arrange --size + --max-size rejected" 1 \
    "$CLI" arrange --size 17 --max-size 20 --input fixtures/bundled_17_clues.pl
# A seed answer the dictionary can also place must report cleanly, not throw a
# raw unique_key_pairs domain error (regression: fill-seed-pin-crash-fix).
check_fail_report "fill seed-reused unsolvable -> clean fail" \
    "$CLI" fill --grid fixtures/fill_grid_split3.json \
        --seeds fixtures/fill_seed_cow_top.json --dict fixtures/dict_cow.txt
# Two identical seed answers must be rejected before searching (fill_seed_duplicate).
check_fail_report "fill duplicate seeds -> clean fail" \
    "$CLI" fill --grid fixtures/fill_grid_split3.json \
        --seeds fixtures/fill_seed_cow_both.json --dict fixtures/dict_cow.txt
# §8.4b rejection matrix (AC-FILL-11): --seed/--shuffle are mutually exclusive
# and text---dict-only (index artifacts pin candidate order); a negative seed
# is a usage error. --budget composes with --seed (exit 0 sanity leg).
check_exit "fill --seed + --shuffle rejected" 1 \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt --seed 3 --shuffle
check_exit "fill --seed -5 rejected" 1 \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt --seed -5
seed_idx="$(mktemp)"
check_exit "fill --seed with --save-index rejected" 1 \
    "$CLI" fill --save-index "$seed_idx" --dict fixtures/wordlist_sample.txt --seed 3
"$CLI" fill --save-index "$seed_idx" --dict fixtures/wordlist_sample.txt >/dev/null 2>&1
check_exit "fill --shuffle with --index rejected" 1 \
    "$CLI" fill --grid fixtures/fill_grid_3.json --index "$seed_idx" --shuffle
check_exit "fill --seed + --budget composes" 0 \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt --seed 7 --budget 1000000
rm -f "$seed_idx"
# grids (§8.3a): a generated grid goes straight into fill (AC-GRID-5); usage
# errors, a bad rubric (AC-GRID-7) and finding nothing (AC-GRID-6) all exit 1.
one_grid="$(mktemp)"
python3 -I -c 'import json,sys; json.dump(json.load(open(sys.argv[1]))["grids"][0], open(sys.argv[2],"w"))' \
    tests/golden/grids_cryptic_15.json "$one_grid"
check_exit "grids output -> fill --grid" 0 \
    "$CLI" fill --grid "$one_grid" --dict fixtures/dict/enable1.txt
rm -f "$one_grid"
check_exit "grids without --rubric rejected" 1 "$CLI" grids
check_exit "grids --seed + --shuffle rejected" 1 \
    "$CLI" grids --rubric rubrics/cryptic-13.json --seed 3 --shuffle
check_exit "grids --pool below --count rejected" 1 \
    "$CLI" grids --rubric rubrics/cryptic-13.json --count 5 --pool 4
check_exit "grids finds nothing -> nonzero" 1 \
    "$CLI" grids --rubric rubrics/cryptic-13.json --budget 1

# check_stderr <name> <grep-pattern> <want: present|absent> <command...>: run
# the command (stdout discarded) and assert whether its stderr matches.
check_stderr() {
    local name="$1" pattern="$2" want="$3"; shift 3
    local err; err="$("$@" 2>&1 >/dev/null)"
    local matched=absent
    if printf '%s' "$err" | grep -q "$pattern"; then matched=present; fi
    if [ "$matched" = "$want" ]; then
        echo "stderr ($name): OK ($pattern $want)"
    else
        echo "stderr ($name): FAILED (want $pattern $want, got: $err)"
        status=1
    fi
}

# check_stdout <name> <grep-pattern> <want: present|absent> <command...>: same
# as check_stderr but against stdout (stderr discarded) — payload assertions.
check_stdout() {
    local name="$1" pattern="$2" want="$3"; shift 3
    local out; out="$("$@" 2>/dev/null)"
    local matched=absent
    if printf '%s' "$out" | grep -q "$pattern"; then matched=present; fi
    if [ "$matched" = "$want" ]; then
        echo "stdout ($name): OK ($pattern $want)"
    else
        echo "stdout ($name): FAILED (want $pattern $want)"
        status=1
    fi
}

echo
echo "=== stderr contract (design-spec §5.1: quiet success, --verbose summaries) ==="
# Default: a clean success prints NOTHING on stderr - quality caveats (cap
# inert, dropped words) ride the payload's diagnostics, not the terminal.
check_stderr "arrange quiet by default" "placed" absent \
    "$CLI" arrange --size 17 --input fixtures/bundled_17_clues.pl
check_stderr "cap-inert off stderr" "cap inert" absent \
    "$CLI" arrange --size 17 --input fixtures/bundled_17_clues.pl
# ...the cap-inert compromise is reported in the payload instead (§7.2, INV-3,
# json-output-spec §6.4), alongside the dropped set.
check_stdout "capInert in diagnostics" '"capInert":true' present \
    "$CLI" arrange --size 17 --input fixtures/bundled_17_clues.pl
check_stdout "dropped set in diagnostics" '"OMEGA POINT"' present \
    "$CLI" arrange --best-effort --size 5 --input fixtures/bundled_17_clues.pl
# fill's payload must NOT grow arrange diagnostics.
check_stdout "fill payload has no diagnostics" '"diagnostics"' absent \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt
# --verbose opts into the summary (cap-status note included).
check_stderr "arrange --verbose summary" "placed 6, reward 72 (cap inert" present \
    "$CLI" arrange --verbose --size 17 --input fixtures/bundled_17_clues.pl
# fill: quiet by default, summary under --verbose.
check_stderr "fill quiet by default" "filled" absent \
    "$CLI" fill --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt
check_stderr "fill --verbose summary" "filled" present \
    "$CLI" fill --verbose --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt
# §8.4b --shuffle provenance: fill's payload carries no diagnostics (pinned
# above), so the fresh seed is reported ONLY under --verbose - quiet-success
# (§5.1) holds even when shuffling.
check_stderr "fill --shuffle quiet by default" "shuffle seed" absent \
    "$CLI" fill --shuffle --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt
check_stderr "fill --shuffle --verbose reports seed" "fill: shuffle seed" present \
    "$CLI" fill --shuffle --verbose --grid fixtures/fill_grid_3.json --dict fixtures/wordlist_sample.txt
# grids: quiet on success, summary under --verbose; a shortfall is always
# reported, with its cause, and a bad rubric is named (AC-GRID-6/7).
check_stderr "grids quiet by default" "." absent \
    "$CLI" grids --rubric rubrics/cryptic-13.json --count 2 --pool 5
check_stderr "grids --verbose summary" "2 chosen from 5 legal grids (seed 1)" present \
    "$CLI" grids --rubric rubrics/cryptic-13.json --count 2 --pool 5 --verbose
check_stderr "grids budget shortfall" "found 0 of 10 grids; the budget ended" present \
    "$CLI" grids --rubric rubrics/cryptic-13.json --budget 1
check_stderr "grids variety shortfall" "of 60 grids; the rest of the pool of 60 was too similar" present \
    "$CLI" grids --rubric rubrics/cryptic-13.json --count 60 --pool 60
check_stderr "grids bad rubric named" "unknown key mask" present \
    "$CLI" grids --rubric grids/amer11.json
check_stdout "grids writes nothing when it finds nothing" "." absent \
    "$CLI" grids --rubric rubrics/cryptic-13.json --budget 1

# The same checks on the saved state. It is rebuilt first, so a stale one is
# never what gets tested.
if ! $cli_only; then
    echo
    echo "=== saved state (make cli): the CLI checks again ==="
    if ! make -s cli; then
        echo "saved state: FAILED to build"
        status=1
    elif cli_log="$(./run_tests.sh --cli bin/crosswordsmith)"; then
        echo "saved state: OK ($(printf '%s\n' "$cli_log" | grep -c ': OK') checks)"
    else
        printf '%s\n' "$cli_log" | grep -v ': OK'
        echo "saved state: FAILED"
        status=1
    fi
fi

echo
if [ "$status" -eq 0 ]; then
    echo "ALL TESTS PASSED"
else
    echo "TESTS FAILED"
fi
exit "$status"
