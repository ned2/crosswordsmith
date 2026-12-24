% core.pl - the shared substrate: grid model, free-canvas legality core, clue
% numbering, JSON emit, input loading (design-spec §4/§6). Formerly the root
% crossword.pl; the CLI lives in the `crosswordsmith` script. This file carries
% NO initialization directive and no shebang, so loading it (via load.pl or
% directly) is side-effect free and its predicates are unit-testable in
% isolation.
%
% The export list is the verified union of every consumer's needs (metrics,
% arrange, stockgrid, fill, the CLI driver, the benchmarks — see the
% migration plan §4.7). Internals (incl. the legacy crossword/3,4 top-level,
% a benchmark-only research surface) are reached by tests as
% crosswordsmith_core:Pred(...).
%
% Copyright (C) 2011  Ned Letcher - nedned.net

:- module(crosswordsmith_core,
          [ % I/O + emit
            with_output/2,
            load_clues/2,
            % the file-free JSON-document input seam (browser.pl's params path)
            doc_to_words/2,
            emit_json/3,
            set_verbose/1,
            verbose_report/2,
            % clue numbering + layout build
            assign_clue_numbers/2,
            build_grid_rows/3,
            build_words/4,
            answer_meta_assoc/2,
            add_word_cells/3,
            % grid geometry
            cell_coord/3,
            init_grid/2,
            init_gs/2,
            start_loc/4,
            start_locs/1,
            valid_loc/1,
            next_cell/4,
            fits_on_grid/4,
            % search primitives
            assign_word/9,
            check_word_fits/5,
            find_intersecting_word/6,
            assign_words_inc/9,
            assign_words_direct/8,
            find_crossword/6,
            all_crossword/5,
            % the memo-hygiene seam every top-level search entry runs
            % (arrange.pl's entries are the out-of-module consumers)
            reset_search_memos/0,
            % strategy registry (valid_strategy/1 is internal-only: its sole
            % caller is require_strategy/1, the seam every entry runs)
            strategies/1,
            default_strategy/1,
            require_strategy/1,
            % placed-word record (pw/8) accessors
            pw_answer/2,
            pw_letters/2,
            pw_cells/2,
            pw_dir/2,
            pw_len/2,
            pw_start/2,
            pw_num/2,
            % utilities
            remove_x/3,
            shares_letter/2,
            check_unique_answers/1,
            same_letters_pair/3,
            % search perturbation (the arrange AND fill --seed / --shuffle
            % knobs; §7.6 + §8.4b draw from the same module-owned PRNG)
            set_search_seed/1,
            set_shuffle_seed/1,
            current_search_seed/1,
            seeded_permutation/2,
            prng_draw/1,
            prng_seed_state/1
          ]).


% The program uses two simple data structures. The first is a list of
% words that have been placed on the crossword grid with each element
% being a fixed-arity compound record pw/8 of the word's attributes. See
% the placed words utility predicate section below for its structure.
%
% The second data structure holds the contents of the grid. It is a single
% compound term grid(C1, ..., C(GridLen*GridLen)) whose Num-th argument is cell
% Num (1 through GridLen*GridLen, row-major): an UNBOUND variable when the cell
% is empty, bound to a letter atom when filled. Reads are arg/3 + var/nonvar
% (O(1), allocation-free); a placement unifies the cell variable with its
% letter and is undone automatically by the trail on backtracking, so a grid's
% GIn and GOut are one and the same term (the old immutable-version threading
% collapses onto the trail). See docs/experiments.md (E-H2). The search
% threads TWO such grids as the bundle gs(LetterGrid, BoundaryGrid) — see
% init_gs/2 and the boundary-grid note above assign_word/9.

% All library imports below carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).

% Used by the JSON output emitter — library(json), NOT the legacy
% library(http/json) alias: the alias does not resolve in the WASM image
% (C6; wasm/README.md "Browser gotchas"). NB the swap moves the CLI fill's
% one-off index build across a global-stack growth threshold (one extra stack
% SHIFT, a transient ~30 MB peak-RSS blip on the ENABLE-scale build); live
% usage (statistics globalused) and all gated inference counts are identical.
:- use_module(library(json), [json_read_dict/2, json_write_dict/2]).

% library(random) serves only set_shuffle_seed/1's entropy draw (which WANTS
% unpredictability). The seeded search deliberately does NOT use the VM RNG:
% set_random/
% random_permutation delegate to whatever backend the build linked (GMP's
% generator natively, SWI's builtin under the USE_GMP=OFF wasm build), so the
% same seed would produce different layouts on the CLI vs the browser. The
% seeded path draws from a module-owned portable PRNG instead (splitmix64,
% below). The entropy draw is never reached on the deterministic path
% (search_seed/1 unset). NB since §8.4c/C3 the default fill path MAY drive the
% portable PRNG too — reseeded from a PINNED engine constant via
% prng_seed_state/1, so its draw sequence (and the output) is a pure function
% of the input: deterministic, just not draw-free. Only --shuffle ever touches
% OS entropy. (set_random/1 itself is a system builtin, not a library import.)
:- use_module(library(random), [random_between/3]).

% aggregate_all/3, used to count solutions in all_crossword/5.
:- use_module(library(aggregate), [aggregate_all/3]).

% The list/assoc/pairs workhorses (previously autoload-supplied).
:- use_module(library(apply),
              [exclude/3, foldl/4, foldl/5, include/3, maplist/3]).
:- use_module(library(assoc),
              [empty_assoc/1, get_assoc/3, list_to_assoc/2, put_assoc/4]).
:- use_module(library(lists),
              [ append/2, append/3, intersection/3, last/2, list_to_set/2,
                member/2, nextto/3, nth1/3, numlist/3 ]).
:- use_module(library(pairs),
              [group_pairs_by_key/2, map_list_to_pairs/3, pairs_values/2]).
% read_file_to_terms/3 (the .pl clue-fixture reader). Present in the WASM
% image's library tree too (unlike the legacy http/json alias — C6).
:- use_module(library(readutil), [read_file_to_terms/3]).

% program predicates.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%!  strategies(-Strategies:list(atom)) is det.
%
%   The variable-ordering strategies the solver can run. `baseline` is the
%   original input-order search; `mrv`, `mrv_capped` and `mrv_inc` are the
%   fail-first variants (see select_word/9 and assign_words_inc/9). Adding a
%   strategy is a one-line entry here plus a select_word/9 clause.
%
%   PRODUCTION resolves through default_strategy/1 (mrv_inc) only; the others
%   are the research surface - the recorded evidence base for choosing
%   mrv_inc. Live consumers of the non-default strategies: `make bench-matrix`
%   (benchmarks/run_matrix.pl - this registry's only out-of-module caller),
%   benchmarks/start_sensitivity.pl (baseline-vs-mrv_inc sweep), and
%   tests/core.plt's enumeration-count oracle (baseline as the independent
%   check on all_crossword/5 - which is itself PRODUCTION, the arrange
%   --enumerate seam).
strategies([baseline, mrv, mrv_capped, mrv_inc]).

%!  default_strategy(-Strategy:atom) is det.
%
%   The production default when no --strategy is given. mrv_inc (incremental
%   capped MRV) is the best general strategy: it tames the pathological dense
%   search (~1300x fewer inferences than baseline) while keeping the large-grid
%   per-node cost low. See docs/experiments.md (entry E5) for the evidence.
default_strategy(mrv_inc).

%!  valid_strategy(+Strategy:atom) is semidet.
%
%   True iff Strategy is a registered strategy name (strategies/1).
valid_strategy(S) :-
    strategies(Ss),
    memberchk(S, Ss).

%!  require_strategy(+Strategy:atom) is det.
%
%   Like valid_strategy/1, but throws error(unknown_strategy(S), _) instead
%   of failing - the seam that turns an unknown strategy atom into a rendered
%   error; every CLI/API entry runs it before searching.
require_strategy(S) :-
    (   valid_strategy(S)
    ->  true
    ;   throw(error(unknown_strategy(S), _))
    ).

%!  valid_loc(+Loc:atom) is semidet.
%
%   True iff Loc is one of the named start locations (start_locs/1).
valid_loc(Loc) :-
    start_locs(Locs),
    memberchk(Loc, Locs).

%!  with_output(+File:atom, :Goal) is semidet.
%
%   Run Goal with its output sent to File, or straight to stdout when '' (no
%   --out). For a file the output is captured first and written only if Goal
%   succeeds, so a no-solution run leaves no empty file behind; the stdout
%   path is the unchanged direct write. Determinism follows Goal: det when
%   Goal is det, fails when Goal fails.
:- meta_predicate with_output(+, 0).   % Goal is called (P12)
with_output(File, Goal) :-
    (   File == ''
    ->  call(Goal)
    ;   with_output_to(string(Text), Goal),
        setup_call_cleanup(open(File, write, S), write(S, Text), close(S))
    ).

% Success-summary verbosity (design-spec §5.1). Routine success summaries
% ("arrange: grid ..., reward ...", "fill: ... filled N slots") print on
% stderr only under --verbose; verbose_report/2 is their one gate. Warnings
% and compromises (dropped words, fewer-than-K candidates, cap-inert
% degeneration) and all failure reports stay unconditional per INV-3 - they
% must NOT go through verbose_report.
:- dynamic verbose_mode/0.

%!  set_verbose(+OnOff:boolean) is semidet.
%
%   Set (true) or clear (false) the verbosity gate verbose_report/2 reads.
%   Fails on anything other than true/false rather than half-updating state
%   (browser.pl's per-request reset relies on the false path being cheap and
%   idempotent).
set_verbose(true)  :- ( verbose_mode -> true ; assertz(verbose_mode) ).
set_verbose(false) :- retractall(verbose_mode).

%!  verbose_report(+Format, +Args:list) is det.
%
%   format/3 Format with Args to user_error iff verbose mode is set
%   (set_verbose/1); otherwise do nothing.
verbose_report(Fmt, Args) :-
    ( verbose_mode -> format(user_error, Fmt, Args) ; true ).


% Clue input loading
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input files converge on the same internal Words list
% ([[Answer, MetaDict], ...]) before the pipeline runs. JSON is the
% interchange format; Prolog fixture files define a clues/1 term in the same
% shape. Everything after this loader is unchanged.

%!  load_clues(+File:atom, -Words:list) is det.
%
%   Load a clue file into the internal Words list ([[Answer, MetaDict], ...],
%   answers normalised to atoms). Dispatches on the file extension: .json
%   (the interchange format, via doc_to_words/2) or .pl (a Prolog fixture
%   defining a clues/1 term). Throws unsupported_clue_file for any other
%   extension, and the schema errors below for malformed content.
load_clues(File, Words) :-
    file_name_extension(_, Ext0, File),
    downcase_atom(Ext0, Ext),
    load_clues_by_extension(Ext, File, Words).

load_clues_by_extension(Ext, File, Words) :-
    (   Ext == json
    ->  read_clues_json(File, Words)
    ;   Ext == pl
    ->  read_clues_prolog(File, Words)
    ;   throw(error(unsupported_clue_file(File, Ext), _))
    ).

% Read a Prolog fixture file containing a clues/1 term. read_file_to_terms/3
% reads terms rather than consulting the file, so benchmark/main input
% fixtures do not define or redefine global predicates. (It parses the WHOLE
% file where the old hand-rolled loop stopped at the first clues/1 term, so a
% syntax error after the clues term now throws — for a fixture, a feature.)
% The payload is unified only AFTER memberchk commits to the first clues/1
% term, so a (mis)bound Words fails cleanly instead of skipping the term and
% throwing a bogus prolog_no_clues_term (steadfastness, audit C19/C38).
read_clues_prolog(File, Words) :-
    read_file_to_terms(File, Terms, []),
    (   memberchk(clues(Words0), Terms)
    ->  Words = Words0
    ;   throw(error(prolog_no_clues_term(File), _))
    ).

% Read and validate a JSON clue file into the internal Words list. A missing
% file or malformed JSON throws standard ISO errors (existence_error /
% syntax_error) that SWI's default handler renders clearly, so they need no
% handling here; schema violations are caught by doc_to_words/2.
read_clues_json(File, Words) :-
    setup_call_cleanup(open(File, read, S), json_read_dict(S, Doc), close(S)),
    doc_to_words(Doc, Words).

%!  doc_to_words(+Doc:dict, -Words:list) is det.
%
%   Map a parsed clues document to [[AtomAnswer, MetaDict], ...], the form
%   clues/1 already returns - the file-free JSON-document input seam
%   (browser.pl's params path). Schema violations throw error/2 terms
%   rendered by the prolog:error_message//1 clauses below.
%
%   json_read_dict does not check shape and atom_string/2 silently coerces (a
%   number or JSON null would become a bogus atom), so each type is guarded
%   *before* conversion. Answers are normalised to atoms so the emit-time
%   answer_meta_assoc/2 join and check_unique_answers/1 behave the same
%   way across sources.
doc_to_words(Doc, Words) :-
    (   is_dict(Doc), get_dict(clues, Doc, Clues), is_list(Clues)
    ->  true
    ;   throw(error(json_no_clues_array, _))
    ),
    maplist(entry_to_word, Clues, Words).

% One JSON clue entry -> [AtomAnswer, MetaDict]. `answer` is required and must
% be a string; `meta` is an optional object (default _{}), copied verbatim.
%
% The gate is SHAPE-only: the degenerate empty answer "" passes (-> the empty
% atom ''). That is the pinned wire contract (audit C62; tests/core.plt
% json_empty_answer_accepted_as_empty_atom): a zero-letter word can never
% cross anything, so it surfaces downstream as a strict no-possible-crossing
% failure or a best-effort drop - never as a silently placed ghost word.
% Tightening the gate here would break existing callers' inputs.
entry_to_word(Entry, [Answer, Meta]) :-
    (   is_dict(Entry), get_dict(answer, Entry, RawAnswer), string(RawAnswer)
    ->  atom_string(Answer, RawAnswer)
    ;   throw(error(json_invalid_answer(Entry), _))
    ),
    (   get_dict(meta, Entry, RawMeta)
    ->  (   is_dict(RawMeta)
        ->  Meta = RawMeta
        ;   throw(error(json_invalid_meta(Answer), _))
        )
    ;   Meta = _{}
    ).

% prolog:error_message//1 renders the formal term of an error(Formal, _). It is
% verified working on SWI 10.1.10 and re-verified on 11.1.0 (2026-11-29),
% 11.1.1 (2026-12-13) and 11.1.2 (2026-12-19) but is
% undocumented in the manual
% (which documents prolog:message//1); do not migrate without re-checking.
:- multifile prolog:error_message//1.
prolog:error_message(json_no_clues_array) -->
    [ 'clues file: expected a JSON object with a "clues" array' ].
prolog:error_message(json_invalid_answer(Entry)) -->
    [ 'clues file: every entry needs a string "answer" (offending entry: ~q)'-[Entry] ].
prolog:error_message(json_invalid_meta(Answer)) -->
    [ 'clues file: "meta" for answer ~q must be a JSON object'-[Answer] ].
% The expected-strategies list is rendered from strategies/1 at message time
% (via {}/1) so the registry stays the single source of truth: adding a
% strategy keeps this diagnostic current with no edit here.
prolog:error_message(unknown_strategy(S)) -->
    { strategies(Ss),
      atomic_list_concat(Ss, ', ', List)
    },
    [ 'unknown --strategy ~q; expected one of ~w'-[S, List] ].
prolog:error_message(unsupported_clue_file(File, Ext)) -->
    [ 'clues file ~q has unsupported extension ~q; expected .json or .pl'-
      [File, Ext] ].
prolog:error_message(prolog_no_clues_term(File)) -->
    [ 'Prolog clues file ~q does not contain a clues/1 term'-[File] ].


% --- LEGACY TOP-LEVEL: RESEARCH/BENCHMARK-ONLY SURFACE -----------------------
% crossword/3,4 - the pre-arrange top level: solve for one start position and
% emit the solution as a single JSON object. crossword/3 resolves the
% production default strategy (default_strategy/1); crossword/4 takes an
% explicit strategy. INTERNAL by design (not exported; never add an export for
% a test) and NOT a production path - the CLI verbs route through
% arrange.pl/fill.pl. Kept per the de-accretion roadmap's recorded decision
% (docs/STATUS.md) as the top level over the research strategies (see
% strategies/1); sanctioned consumers: this repo's tests only (tests/core.plt,
% research-surface section). It ROUTES THROUGH the production driver
% find_crossword/6 and its C1/C48 reset seam (THE SEAM INVARIANT below) - a
% thin research veneer over production machinery, not an isolated copy. The
% search is nondet (find_crossword/6 backtracks over solutions); callers take
% the first. docs/plans/legacy-surface-dissolution.md.
crossword(GridLen, Words, StartLoc) :-
    default_strategy(Strategy),
    crossword(Strategy, GridLen, Words, StartLoc).

crossword(Strategy, GridLen, Words, StartLoc) :-
    check_unique_answers(Words),
    find_crossword(Strategy, GridLen, Words, StartLoc, _Grid, PlacedWords),
    assign_clue_numbers(PlacedWords, NumberedPlacedWords),
    emit_json(NumberedPlacedWords, Words, GridLen).


%!  all_crossword(+Strategy:atom, +GridLen:integer, +Words:list,
%!                ?StartLoc:atom, -Num:integer) is det.
%
%   The number of solutions of the crossword search for a specific starting
%   position (or all start positions when StartLoc is unbound).
%   aggregate_all/3 runs the search once and counts deterministically.
%
%   (History: the previous length(Sols,Num)/findall idiom re-ran the entire
%   search once per candidate length and left a (failing) choicepoint behind.)
all_crossword(Strategy, GridLen, Words, StartLoc, Num) :-
    aggregate_all(count,
                  find_crossword(Strategy, GridLen, Words, StartLoc, _Grid, _Placed),
                  Num).


%!  reset_search_memos is det.
%
%   Abolish the two tabled search memos (pair_crossings/3, answer_letters/2)
%   so the next search starts from empty tables. Every TOP-LEVEL search entry
%   runs this exactly once on entry - read the seam invariant below (audit
%   C1/C48) before adding, moving, or removing a call.

% THE SEAM INVARIANT (audit C1/C48): every TOP-LEVEL search entry runs this
% exactly ONCE on entry, all strategies and paths alike - find_crossword/6
% below (which crossword/3,4 and all_crossword/5 route through; the benchmark
% samplers and tests call it directly) and arrange.pl's entry predicates
% (arrange_best_layout/6, arrange_best_effort/6, arrange_candidates/6,
% arrange_fragment_strict/6, arrange_fragment_best_effort/7). That restores
% two properties at once: (a) in-process inference counts are
% HISTORY-INDEPENDENT - a search's count never depends on which searches ran
% before it in the same process (the bench ratchet's determinism invariant;
% previously only the mrv_inc clause abolished, so baseline/greedy counts
% were call-order-dependent), and (b) table growth in a persistent process
% (WASM worker, native SDK embedding, this test suite) is BOUNDED to one
% request's residue, flushed by the next entry's reset, instead of one memo
% variant per (Letters, PLetters) pair ever seen. WITHIN one entry the memos
% are deliberately shared (corner sweeps, candidate pools, greedy per-move
% scoring): never call this from a per-corner/per-candidate loop.
%
% abolish_module_tables/1 "removes all tables that belong to predicates in
% Module" (tabling-preds.md); this module's tabled predicates are exactly the
% two memos, so the scope is precise - if a table with a DIFFERENT lifecycle
% ever lands in this module, revisit this call. It is chosen over two
% abolish_table_subgoals/1 calls on probe evidence: the module form is
% cheaper and varies less with the residue being flushed. On SWI 10.1.10 the
% subgoal form cost 70/74/16 inferences after a strict/greedy/no residue and
% the module form a constant 67 (9 when empty). Re-probed on 11.1.0
% (2026-11-29) on the bundled-17 fixture: module form 67/69/11, subgoal form
% 72/75/17; 11.1.1 (2026-12-13) and 11.1.2 (2026-12-19) give identical numbers. So on 11.x neither
% form is constant: flush cost grows with the
% number of variant tables in the residue (a synthetic probe flushing 10 vs
% 100 variants cost 28 vs 208 inferences). The +-2 difference between a
% strict and a greedy predecessor is within the cross-history tolerance the
% C1 test locks (arrange.plt, inference_counts_history_independent), and
% identical (entry, predecessor-type) pairs still agree exactly; the empty
% case is only ever a process's very first search, whose count carries
% one-time JIT/autoload noise anyway. Both forms were probe-verified to flush all
% variants; scoped abolition is preferred over abolish_all_tables/0 so any
% future table outside this module keeps its own lifecycle. (Test-side trap:
% current_table/2 VARIANT-matches its goal argument, so an open pattern
% silently enumerates nothing - census code must enumerate unbound and
% filter, never pattern-match.) Cost of the flush: the rebuild is ~|Words|^2
% pairs, negligible against the search it serves; the tabled values are pure
% functions of the answers' letters, so abolition can never change results -
% only memory and inference counts.
% Known measurement floor (probe-verified, irreducible from Prolog): the
% first tabled call after a reset costs +-2 inferences depending on the SHAPE
% of the residue the reset destroyed (e.g. whether the previous request ever
% populated answer_letters/2 - the greedy path does not). So an entry's total
% count is exact-deterministic given (its input, the predecessor entry's
% type), and cross-history counts agree to within 4 inferences (~0.002%);
% the memo WORK itself is exactly history-independent (decomposition probe:
% identical search counts after a manual pre-reset). Canonicalizing the
% post-abolish state (dummy seed variants, double abolish) was probed and
% does NOT remove this - the variance just moves into the seeding calls.
reset_search_memos :-
    abolish_module_tables(crosswordsmith_core).

% The driver predicate used to solve the crossword. find_crossword/5 uses the
% production default strategy (default_strategy/1); find_crossword/6 takes an
% explicit strategy. The benchmark harness calls /6 directly per strategy.
find_crossword(GridLen, Words, Loc, Grid, PlacedWords) :-
    default_strategy(Strategy),
    find_crossword(Strategy, GridLen, Words, Loc, Grid, PlacedWords).

%!  find_crossword(+Strategy:atom, +GridLen:integer, +Words:list,
%!                 ?StartLoc:atom, -Grid, -PlacedWords:list) is nondet.
%
%   Construct a full interlocking placement of Words on a GridLen x GridLen
%   grid under Strategy (strategies/1), starting at StartLoc (one of
%   start_locs/1; leave unbound to sweep all four). Grid is the solved
%   gs(LetterGrid, BoundaryGrid) bundle; PlacedWords the pw/8 records, clue
%   numbers unbound (assign_clue_numbers/2 is the numbering step). Backtracks
%   over every solution; strategies only REORDER the same search tree.

% find_crossword/6 is a TOP-LEVEL search entry, so it owns a
% reset_search_memos/0 seam: exactly one memo reset per external call, ALL
% strategies alike (see reset_search_memos/0 above). arrange.pl's strict
% corner sweep deliberately does NOT come through here - it calls the mrv_inc
% driver (init_gs/start_loc/assign_words_inc) directly under its own
% entry-level reset, so one arrange request's corners share the memos.
find_crossword(Strategy, GridLen, Words, Loc, Grid, PlacedWords) :-
    reset_search_memos,
    find_crossword_strategy(Strategy, GridLen, Words, Loc, Grid, PlacedWords).

% mrv_inc threads an incremental count cache, so it has its own driver
% (assign_words_inc/9) rather than sharing the stateless assign_words/9 path.
% The strategies are ENUMERATED clauses (one constant head per strategy, no
% var catch-all, no cut): first-argument indexing selects deterministically,
% and an unknown strategy FAILS here rather than falling through to the
% stateless path - require_strategy/1 is the seam that turns an unknown
% strategy atom into an error, and every CLI/API entry runs it first.
find_crossword_strategy(mrv_inc, GridLen, Words, Loc, Grid, PlacedWords) :-
    init_gs(GridLen, G1),
    start_loc(Loc, GridLen, StartNum, StartDir),
    assign_words_inc(Words, [], none, GridLen, StartNum, StartDir, G1, Grid, PlacedWords).
find_crossword_strategy(baseline, GridLen, Words, Loc, Grid, PlacedWords) :-
    find_crossword_stateless(baseline, GridLen, Words, Loc, Grid, PlacedWords).
find_crossword_strategy(mrv, GridLen, Words, Loc, Grid, PlacedWords) :-
    find_crossword_stateless(mrv, GridLen, Words, Loc, Grid, PlacedWords).
find_crossword_strategy(mrv_capped, GridLen, Words, Loc, Grid, PlacedWords) :-
    find_crossword_stateless(mrv_capped, GridLen, Words, Loc, Grid, PlacedWords).

% Shared driver for the stateless (non-incremental) strategies.
find_crossword_stateless(Strategy, GridLen, Words, Loc, Grid, PlacedWords) :-
    init_gs(GridLen, G1),
    % Get the cell number and direction for start loc
    start_loc(Loc, GridLen, StartNum, StartDir),
    assign_words(Strategy, Words, [], GridLen, StartNum, StartDir, G1, Grid, PlacedWords).


% Assign all words. The starting location is selected by locating an
% intersecting word from the words already placed.
% The [_|_] head keeps the clauses index-disjoint on arg 2 ([] vs cons): a
% terminal-[] call exits without leaving a choicepoint into this clause.
assign_words(_Strategy, [], P, _, _, _, G, G, P).
assign_words(Strategy, [W|Ws], PlacedWords, GridLen, Start, Dir, GIn, GOut, PlacedWordsOut) :-
    Words = [W|Ws],
    % select_word/9 chooses the next word to place (and the rest, RemWords)
    % according to the strategy; it is the only thing the strategies vary.
    select_word(Strategy, Words, PlacedWords, GridLen, Start, Dir, GIn, Entry, RemWords),
    Entry = [Answer|_],   % the solver uses only the answer; metadata is ignored
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    % on first pass, Start and Dir will be grounded with the start values
    % then afterwards will be unground, with find_intersecting_word grounding them
    find_intersecting_word(Letters, WLen, PlacedWords, GridLen, Start, Dir),
    assign_word(Answer, Letters, WLen, Start, Dir, GridLen, GIn, Placed, G1),
    assign_words(Strategy, RemWords, [Placed|PlacedWords], GridLen, _Start, _Dir, G1, GOut, PlacedWordsOut).


% Variable ordering, pluggable per strategy. Each clause picks the next Entry
% to place and returns the remaining words; selection stays backtrackable, so
% strategies only REORDER the same search tree (completeness is unchanged).
%
% baseline: take words in input order. member/2 is the backtrack point and
% find_intersecting_word/6 (in assign_words) rejects words that cannot connect
% to the current grid - exactly the original behaviour.
select_word(baseline, Words, _Placed, _GridLen, _Start, _Dir, _GIn, Entry, RemWords) :-
    member(Entry, Words),
    remove_x(Entry, Words, RemWords).

% mrv / mrv_capped, first word (grid empty): Start/Dir are the ground seed and
% every word has the same single placement there, so ranking is moot - branch
% over all words, keeping the seed-word choice a backtrack point. Cut-free:
% the []/[P|Ps] third-argument heads make this clause and the next disjoint
% (audit C47), so the old commit-cut had nothing left to cut.
select_word(Strategy, Words, [], _GridLen, _Start, _Dir, _GIn, Entry, RemWords) :-
    mrv_strategy(Strategy),
    member(Entry, Words),
    remove_x(Entry, Words, RemWords).

% mrv / mrv_capped, otherwise: fail-first ordering. Count each word's viable
% placements on the current grid, keep only those that can connect now
% (count > 0), and offer them MOST-CONSTRAINED FIRST via member/2 (still
% backtrackable). A word's placements must cross an already-placed word, so a
% count of 0 means "not connectable yet", NOT "dead" - hence we filter rather
% than fail. The branch is dead only when NOTHING is placeable, which leaves
% Ordered empty and fails here (a sound forward check).
select_word(Strategy, Words, [P|Ps], GridLen, Start, Dir, GIn, Entry, RemWords) :-
    PlacedWords = [P|Ps],
    mrv_strategy(Strategy),
    mrv_cap(Strategy, Cap),
    map_list_to_pairs(mrv_count(Cap, PlacedWords, GridLen, Start, Dir, GIn),
                      Words, Pairs),
    include(positive_key, Pairs, Placeable),
    keysort(Placeable, Sorted),
    pairs_values(Sorted, Ordered),
    member(Entry, Ordered),
    remove_x(Entry, Words, RemWords).

mrv_strategy(mrv).
mrv_strategy(mrv_capped).

% Placement-count cap. `mrv` counts every viable placement (exact MRV);
% `mrv_capped` saturates at 2 - the ordering/forward-check only needs the
% buckets 0 / 1 / >=2, so it stops enumerating after the 2nd hit and avoids
% full MRV's per-node enumeration cost on grids where words have many slots.
mrv_cap(mrv, unbounded).
mrv_cap(mrv_capped, 2).

positive_key(Count-_) :- Count > 0.

% Count Entry's viable placements right now, bounded by Cap. Each candidate is a
% (Start,Dir) from find_intersecting_word that also survives the assign_word
% adjacency/bounds checks. Like findall, counting UNDOES the goal's bindings, so
% the caller's Start/Dir (ground on the first word, unbound after) are left
% untouched.
%
% Cap is `unbounded` (exact MRV, `mrv` strategy) or the integer 2 (mrv_capped /
% mrv_inc, which only ever need the 0 / 1 / >=2 buckets - see select_word/9 and
% assign_words_inc/9). The unbounded path keeps aggregate_all/3; the hot Cap=2
% path uses count_upto2/2, a hand-rolled saturating counter that avoids
% aggregate_all's spec-checking (error:has_type/2) and limit/2's per-solution
% nb-state machinery. The two clauses dispatch on distinct first-arg constants
% (`unbounded` vs `2`), so clause indexing keeps each call deterministic - no
% cut needed.
mrv_count(unbounded, PlacedWords, GridLen, Start, Dir, GIn, Entry, Count) :-
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    aggregate_all(count,
                  viable_placement(Letters, WLen, PlacedWords, GridLen,
                                   Start, Dir, GIn),
                  Count).
mrv_count(2, PlacedWords, GridLen, Start, Dir, GIn, Entry, Count) :-
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    count_upto2(viable_placement(Letters, WLen, PlacedWords, GridLen,
                                 Start, Dir, GIn),
                Count).

% One viable placement of a word (placement letters Letters, length WLen) on
% the current grid: a candidate (Start,Dir) from find_intersecting_word that
% also survives the legality checks - the enumeration goal both count paths
% share, as a named predicate the cross-referencer/debugger sees instead of a
% goal term built at runtime (audit C44d). On backtracking it re-binds
% Start/Dir to the next placement (or leaves them unbound when it fails), so
% the counter around it must undo those bindings.
%
% Counting only needs to know whether a candidate placement is LEGAL, not to
% realize it: check_word_fits/5 runs the SAME checks as assign_word/9 but
% binds no grid cell and builds neither the Cells list nor the pw/8 record
% (all of which assign_word materialized only for count_upto2 to discard).
% Same accept/reject set in the same enumeration order -> every count is
% identical and the search tree/output/goldens stay byte-identical.
viable_placement(Letters, WLen, PlacedWords, GridLen, Start, Dir, GIn) :-
    find_intersecting_word(Letters, WLen, PlacedWords, GridLen, Start, Dir),
    check_word_fits(Letters, Start, Dir, GridLen, GIn).

% count_upto2(:Goal, -Count): Count is the number of solutions of Goal SATURATED
% at 2 (so Count is 0, 1, or 2, where 2 means ">=2"). Like findall/aggregate_all
% it leaves NO residual bindings from Goal on exit - the search relies on the
% caller's Start/Dir being untouched.
%
% This is the SWI manual's non-backtrackable solution counter (a fresh mutable
% holder incremented per solution via nb_setarg/3 - see manipterm, succeeds_n_times)
% with an early exit: the failure-driven loop stops the moment the 2nd solution
% lands (N >= 2), so it never enumerates a word's remaining placements. Wrapping
% the loop in \+ discards the loop's bindings whether it stopped early (inner goal
% succeeded -> \+ fails) or ran dry (inner goal failed -> \+ succeeds); either way
% the nb_setarg side effect on the holder survives (it is non-backtrackable) and
% carries the count out. A fresh holder per call keeps this reentrant - no global
% key to collide if counts ever nest.
:- meta_predicate count_upto2(0, -).
count_upto2(Goal, Count) :-
    Counter = counter(0),
    (   \+ ( Goal,
             arg(1, Counter, N0),
             N is N0 + 1,
             nb_setarg(1, Counter, N),
             N >= 2 )
    ->  true
    ;   true
    ),
    arg(1, Counter, Count).


% mrv_inc: capped MRV with an INCREMENTAL count cache (idea I1 in
% docs/experiments.md). mrv_capped recomputes every remaining word's placement
% count at every node; that per-node recount is its residual cost, which grows
% with word count and grid size. mrv_inc instead recomputes a count only for
% words that can have CHANGED since the last placement, and carries the rest
% forward.
%
% Correctness rests on this invariant: a placement must cross an already-placed
% word, so placing word W can only ADD options to words that SHARE A LETTER
% with W (a new crossing target); for every other word, placing W can only
% remove options (blocking), never add. Hence a carried-forward (not recounted)
% count is always >= the true current count - never an under-count. An
% over-count is safe: such a word is merely tried when it has no real
% placement, and find_intersecting_word/6 then fails it, so member/2 moves on.
% An under-count to 0 would be unsafe (it could wrongly prune a placeable word
% and break completeness) - and the invariant guarantees that never happens.
%
% The cache is threaded as a plain argument, so backtracking restores prior
% caches automatically. Counts are capped at 2 (as in mrv_capped).

%!  assign_words_inc(+Words:list, +Placed0:list, +State0, +GridLen:integer,
%!                   ?Start:integer, ?Dir:atom, +GSIn, -GSOut,
%!                   -PlacedWords:list) is nondet.
%
%   The mrv_inc search driver: place every word of Words onto the gs/2
%   bundle GSIn, threading the incremental placement-count cache State0
%   (`none` to start; state(CountAssoc, LastPlacedLetters, Perturb)
%   internally). Start/Dir are the ground seed cell/direction on the first
%   call and fresh variables afterwards (find_intersecting_word/6 grounds
%   them per placement). Placed0 is the already-placed pw/8 list - [] for a
%   fresh search; arrange.pl's fragment path seeds it. GSIn and GSOut are
%   the same term (trail-undone in-place binding). Backtracks over every
%   completion of the placement.

% State is `none` (no cache yet) or state(CountAssoc, LastPlacedLetters,
% Perturb) - Perturb is the once-per-search seeded-path flag (see
% state_perturb/2 below, audit C26).
% The [_|_] head keeps the clauses index-disjoint on arg 1 ([] vs cons): a
% terminal-[] call exits without leaving a choicepoint into this clause.
assign_words_inc([], P, _State, _, _, _, G, G, P).
assign_words_inc([W|Ws], PlacedWords, StateIn, GridLen, Start, Dir, GIn, GOut, Out) :-
    Words = [W|Ws],
    select_inc(Words, PlacedWords, StateIn, GridLen, Start, Dir, GIn,
               Entry, RemWords, StateOut),
    Entry = [Answer|_],
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    find_intersecting_word(Letters, WLen, PlacedWords, GridLen, Start, Dir),
    assign_word(Answer, Letters, WLen, Start, Dir, GridLen, GIn, Placed, G1),
    assign_words_inc(RemWords, [Placed|PlacedWords], StateOut, GridLen,
                     _Start, _Dir, G1, GOut, Out).

%!  assign_words_direct(+Words:list, +Placed0:list, +GridLen:integer,
%!                      ?Start:integer, ?Dir:atom, +GSIn, -GSOut,
%!                      -PlacedWords:list) is nondet.
%
%   Strict-search-only twin of assign_words_inc/9 using stable input-order
%   integer IDs and fixed-arity, backtrackable count/residue terms. The visible
%   bucket for remaining ID I is argument I of the count term; a bucket-1 ID's
%   sole source proof is argument I of the residue term. Letter-sharing words
%   are refreshed after a placement; non-sharing words retain their previous
%   (possibly stale) bucket and residue exactly as in the assoc implementation.
%   Ordinary setarg/3 updates are restored by the trail on backtracking.
%
%   The tagged entries retain the original, possibly non-ground input terms;
%   selection and removal use the integer ID rather than term identity. The
%   final unused argument of each mutable term is an unshared variable,
%   following the SWI setarg/3 guidance against accidental sharing on copies.
assign_words_direct(Words, Placed0, GridLen, Start, Dir, GIn, GOut, Out) :-
    tag_words(Words, Tagged),
    length(Words, Count),
    Arity is Count + 1,
    functor(Buckets, buckets, Arity),
    functor(Residues, residues, Arity),
    state_perturb(none, Perturb),
    assign_words_direct_(Tagged, Placed0,
                         direct(Buckets, Residues, none, Perturb),
                         GridLen, Start, Dir, GIn, GOut, Out).

assign_words_direct_([], P, _State, _, _, _, G, G, P).
assign_words_direct_([W|Ws], PlacedWords, StateIn, GridLen, Start, Dir,
                     GIn, GOut, Out) :-
    Words = [W|Ws],
    select_direct(Words, PlacedWords, StateIn, GridLen, Start, Dir, GIn,
                  Tagged, RemWords, StateOut),
    Tagged = wid(_ID, Entry),
    Entry = [Answer|_],
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    find_intersecting_word(Letters, WLen, PlacedWords, GridLen, Start, Dir),
    assign_word(Answer, Letters, WLen, Start, Dir, GridLen, GIn, Placed, G1),
    assign_words_direct_(RemWords, [Placed|PlacedWords], StateOut, GridLen,
                         _Start, _Dir, G1, GOut, Out).

% Stable IDs are positional and therefore independent of entry identity or
% metadata variables. Wrapping retains each original entry without copying it.
tag_words(Words, Tagged) :-
    tag_words_(Words, 1, Tagged).

tag_words_([], _, []).
tag_words_([Entry|Entries], ID, [wid(ID, Entry)|Tagged]) :-
    ID1 is ID + 1,
    tag_words_(Entries, ID1, Tagged).

% The seed branch preserves the existing seeded permutation and input-order
% behavior. Counts are first populated at the following interior node.
select_direct(Words, [], direct(Buckets, Residues, _LastLetters, Perturb),
               _GridLen, _Start, _Dir, _GIn,
               Tagged, RemWords,
               direct(Buckets, Residues, EntryLetters, Perturb)) :-
    seed_word_order(Words, SeedOrder),
    member(Tagged, SeedOrder),
    Tagged = wid(ID, Entry),
    remove_word_id(ID, Words, RemWords),
    entry_letters(Entry, EntryLetters).
select_direct(Words, [P|Ps],
               direct(Buckets, Residues, LastLetters, Perturb),
               GridLen, Start, Dir, GIn,
               Tagged, RemWords,
               direct(Buckets, Residues, EntryLetters, Perturb)) :-
    PlacedWords = [P|Ps],
    refresh_delta_counts(Words, Buckets, Residues, LastLetters, PlacedWords,
                         GridLen, Start, Dir, GIn),
    direct_partitions(Words, Buckets, Ones, Twos),
    direct_order(Perturb, Ones, Twos, Ordered),
    member(Tagged, Ordered),
    Tagged = wid(ID, Entry),
    remove_word_id(ID, Words, RemWords),
    entry_letters(Entry, EntryLetters).

% At the first interior node every remaining argument is fresh and receives a
% full count. Thereafter only letter-sharing IDs are overwritten; all other
% arguments retain the old assoc path's visible stale overestimate. Counts and
% sole-proof residues are parallel ID-indexed trailed terms.
refresh_delta_counts([], _, _, _, _, _, _, _, _).
refresh_delta_counts([wid(ID, Entry)|Words], Buckets, Residues, LastLetters,
                     PlacedWords, GridLen, Start, Dir, GIn) :-
    arg(ID, Buckets, Previous),
    (   var(Previous)
    ->  direct_full_recount(ID, Entry, Buckets, Residues, PlacedWords,
                            GridLen, Start, Dir, GIn)
    ;   entry_letters(Entry, ELetters),
        (   shares_letter(ELetters, LastLetters)
        ->  direct_delta_recount(ID, Entry, Previous, Buckets, Residues,
                                 PlacedWords, GridLen, Start, Dir, GIn)
        ;   true
        )
    ),
    refresh_delta_counts(Words, Buckets, Residues, LastLetters, PlacedWords,
                         GridLen, Start, Dir, GIn).

direct_full_recount(ID, Entry, Buckets, Residues, PlacedWords,
                    GridLen, Start, Dir, GIn) :-
    direct_count_proofs(Entry, PlacedWords, GridLen, Start, Dir, GIn,
                        Count, Residue),
    direct_store_count(ID, Buckets, Residues, Count, Residue).

% Previous bucket 2 has unobserved proofs beyond the cap and is always fully
% recounted. Buckets 0/1 scan only the newest source. A bucket-1 old proof is
% checked only when the newest source did not itself saturate the cap.
direct_delta_recount(ID, Entry, 2, Buckets, Residues, PlacedWords,
                     GridLen, Start, Dir, GIn) :-
    direct_full_recount(ID, Entry, Buckets, Residues, PlacedWords,
                        GridLen, Start, Dir, GIn).
direct_delta_recount(ID, Entry, Previous, Buckets, Residues,
                     [Newest|Older], GridLen, Start, Dir, GIn) :-
    Previous < 2,
    direct_count_proofs(Entry, [Newest], GridLen, Start, Dir, GIn,
                        NewestCount, NewestResidue),
    direct_delta_result(Previous, ID, Entry, Residues, Older,
                        GridLen, GIn, NewestCount, NewestResidue,
                        Count, Residue),
    direct_store_count(ID, Buckets, Residues, Count, Residue).

direct_delta_result(0, _ID, _Entry, _Residues, _Older, _GridLen, _GIn,
                    Count, Residue, Count, Residue).
direct_delta_result(1, _ID, _Entry, _Residues, _Older, _GridLen, _GIn,
                    2, _NewestResidue, 2, none).
direct_delta_result(1, ID, Entry, Residues, Older, GridLen, GIn,
                    NewestCount, NewestResidue, Count, Residue) :-
    NewestCount < 2,
    arg(ID, Residues, OldResidue),
    OldResidue = proof(_, _, _, _, _),
    (   direct_residue_valid(Entry, Older, GridLen, GIn, OldResidue)
    ->  direct_add_old_proof(NewestCount, NewestResidue, OldResidue,
                             Count, Residue)
    ;   Count = NewestCount,
        Residue = NewestResidue
    ).

direct_add_old_proof(0, _NewestResidue, OldResidue, 1, OldResidue).
direct_add_old_proof(1, _NewestResidue, _OldResidue, 2, none).

direct_store_count(ID, Buckets, Residues, Count, Residue) :-
    setarg(ID, Buckets, Count),
    setarg(ID, Residues, Residue).

% Count legal support proofs in original placed-source/crossing order and stop
% at Cap=2. The retained descriptor is ground and names both the exact old
% source and candidate geometry; equal geometries from distinct proofs remain
% distinct solutions of the generator.
direct_count_proofs(Entry, PlacedWords, GridLen, Start, Dir, GIn,
                    Count, Residue) :-
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    count_upto2_proof(
        viable_placement_proof(Letters, WLen, PlacedWords, GridLen,
                               Start, Dir, GIn),
        _Proof, Count, Residue0),
    ( Count =:= 1 -> Residue = Residue0 ; Residue = none ).

:- meta_predicate count_upto2_proof(1, -, -, -).
count_upto2_proof(Goal, Proof, Count, Residue) :-
    Counter = counter(0, none),
    (   \+ ( call(Goal, Proof),
             arg(1, Counter, N0),
             N is N0 + 1,
             nb_setarg(1, Counter, N),
             ( N =:= 1 -> nb_setarg(2, Counter, Proof) ; true ),
             N >= 2 )
    ->  true
    ;   true
    ),
    arg(1, Counter, Count),
    arg(2, Counter, Residue).

viable_placement_proof(Letters, WLen, PlacedWords, GridLen, Start, Dir,
                       GIn, Proof) :-
    intersecting_source(Letters, WLen, PlacedWords, GridLen,
                        Start, Dir, Source),
    source_proof(Source, Start, Dir, Proof),
    check_word_fits(Letters, Start, Dir, GridLen, GIn).

source_proof(PW, Start, Dir,
             proof(SourceAnswer, SourceStart, SourceDir, Start, Dir)) :-
    pw_answer(PW, SourceAnswer),
    pw_start(PW, SourceStart),
    pw_dir(PW, SourceDir).

% Re-run the full proof, not merely its geometry: source identity/orientation,
% matching crossing positions, finite-canvas fit, boundaries, letters, and
% adjacency must all still hold. Older sources remain in their original order.
direct_residue_valid(Entry, Older, GridLen, GIn, Residue) :-
    entry_letters(Entry, Letters),
    length(Letters, WLen),
    once(viable_placement_proof(Letters, WLen, Older, GridLen,
                                _Start, _Dir, GIn, Residue)).

% A stable one-pass partition is equivalent to stable keysort/2 over the only
% positive capped keys, 1 and 2. Bucket 0 remains visible in Buckets but is not
% offered as a candidate, matching positive_key/1 on the assoc path.
direct_partitions(Words, Buckets, Ones, Twos) :-
    direct_partitions_(Words, Buckets, Ones, [], Twos, []).

direct_partitions_([], _, Ones, Ones, Twos, Twos).
direct_partitions_([Tagged|Words], Buckets, Ones0, Ones, Twos0, Twos) :-
    Tagged = wid(ID, _),
    arg(ID, Buckets, Count),
    direct_bucket(Count, Tagged, Ones0, Ones1, Twos0, Twos1),
    direct_partitions_(Words, Buckets, Ones1, Ones, Twos1, Twos).

direct_bucket(0, _, Ones, Ones, Twos, Twos).
direct_bucket(1, Tagged, [Tagged|Ones], Ones, Twos, Twos).
direct_bucket(2, Tagged, Ones, Ones, [Tagged|Twos], Twos).

direct_order(false, Ones, Twos, Ordered) :-
    append(Ones, Twos, Ordered).
direct_order(true, [], Twos, Ordered) :-
    direct_shuffle_nonempty(Twos, Ordered).
direct_order(true, [One|Ones], [], Ordered) :-
    seeded_permutation([One|Ones], Ordered).
direct_order(true, [One|Ones], [Two|Twos], Ordered) :-
    seeded_permutation([One|Ones], ShuffledOnes),
    seeded_permutation([Two|Twos], ShuffledTwos),
    append(ShuffledOnes, ShuffledTwos, Ordered).

direct_shuffle_nonempty([], []).
direct_shuffle_nonempty([X|Xs], Ordered) :-
    seeded_permutation([X|Xs], Ordered).

remove_word_id(_, [], []).
remove_word_id(ID, [Tagged|Words], Rest) :-
    Tagged = wid(Here, _),
    (   ID == Here
    ->  Rest = Words
    ;   Rest = [Tagged|Tail],
        remove_word_id(ID, Words, Tail)
    ).

% --- search perturbation (the arrange --seed knob) --------------------------
% The mrv_inc search is DETERMINISTIC by default. With no seed installed,
% seed_word_order/2 and order_candidates/3 are pure identities and no RNG
% builtin is reachable, so a default run's output is byte-identical (the golden
% invariant holds) and the RNG is never even seeded. A seed opts into a
% REPRODUCIBLE pseudo-random perturbation of the SAME search tree: it reorders
% branches, never prunes or adds them, so completeness is unchanged. The seed
% lives only on the perturbed path — it can never influence the deterministic
% one.
:- dynamic search_seed/1.

% prng_state/1: the advancing state of the module-owned PRNG. Exists while
% search_seed/1 does, and (since §8.4c/C3) may also exist after a default-path
% fill reseeded it from the pinned constant via prng_seed_state/1 — stale but
% harmless: every consumer seeds before drawing. Like the global RNG it
% replaced, it is NON-backtrackable (retract/assert survives backtracking into
% the search) and shared with {engine:true} search engines (dynamics live in
% the global database).
:- dynamic prng_state/1.

%!  set_search_seed(+N:integer) is semidet.
%
%   Install the search seed. -1 (the CLI "not given" sentinel) clears it ->
%   the fully deterministic path. N>=0 records the seed and seeds the
%   module's PORTABLE PRNG (splitmix64) ONCE, so a given N always reproduces
%   the same layout — on every build of every platform. FAILS on anything
%   else (non-integer, or negative other than -1) rather than half-updating
%   state; browser.pl's option resolvers rely on that failure.

% We own the PRNG algorithm precisely so reproducibility is NOT
% engine-build-scoped: SWI's set_random/1 seeds GMP's generator natively but
% SWI's builtin under the USE_GMP=OFF wasm build, which made the same seed
% diverge CLI vs browser (finding 2026-07-06, wasm-sdk-strategy §10). Mirrors
% set_check_target/1: at most one search_seed/1 fact, retract before assert.
% This setter is the sole sanctioned writer of search_seed/1; prng_state/1 is
% seeded or cleared only here and in prng_seed_state/1 — and prng_draw/1 below ADVANCES
% prng_state/1 during a seeded search, so the pair are two mutable module
% facts, not one. (browser.pl's per-request reset clears both through the -1
% sentinel here; prng_state/1 is the "fourth dynamic fact" its state-reset
% comment names.)
set_search_seed(-1) :- !,
    retractall(search_seed(_)),
    retractall(prng_state(_)).
set_search_seed(N) :-
    integer(N), N >= 0,
    retractall(search_seed(_)),
    retractall(prng_state(_)),
    S0 is N /\ 0xFFFFFFFFFFFFFFFF,
    assertz(prng_state(S0)),
    assertz(search_seed(N)).

%!  current_search_seed(-N:integer) is semidet.
%
%   The installed search seed, or FAILS if none (the deterministic default).
%   Lets the emitter record the seed as provenance in the output without
%   threading it through every emit signature.
current_search_seed(N) :- search_seed(N).

%!  set_shuffle_seed(-N:integer) is det.
%
%   The --shuffle path. Draw an UNPREDICTABLE seed from the OS entropy source
%   (a different N on each process run -> a different layout), then install
%   it as a normal search seed. Returning N keeps shuffle RECOVERABLE: the
%   run is still reproducible via --seed N, so a liked layout is never lost.
%   This is the only place that reseeds from entropy; --seed N and the
%   deterministic default never do. FAILS, before any side effect, when N is
%   already bound (misuse of the -N mode) — the same clean-failure contract
%   as the sibling setters.
set_shuffle_seed(N) :-
    % var/1 first: with a (mis)bound N the old body reseeded the global RNG
    % from OS entropy and THEN failed in random_between/3 — a dirty failure
    % that clobbered RNG state (audit C20). Validate, then mutate.
    var(N),
    set_random(seed(random)),
    random_between(0, 1_000_000_000, N),
    set_search_seed(N).

% The portable PRNG: splitmix64 (public-domain algorithm; reference vectors
% locked in tests/arrange.plt). Pure unbounded-integer arithmetic masked to 64
% bits, so it is bit-identical under GMP and LibBF — the same guarantee the
% inference-parity certification rests on.
splitmix64(S0, V, S1) :-
    S1 is (S0 + 0x9E3779B97F4A7C15) /\ 0xFFFFFFFFFFFFFFFF,
    Z1 is ((S1 xor (S1 >> 30)) * 0xBF58476D1CE4E5B9) /\ 0xFFFFFFFFFFFFFFFF,
    Z2 is ((Z1 xor (Z1 >> 27)) * 0x94D049BB133111EB) /\ 0xFFFFFFFFFFFFFFFF,
    V is Z2 xor (Z2 >> 31).

%!  prng_draw(-V:integer) is det.
%
%   Draw one 64-bit value from the module-owned splitmix64 stream and
%   advance the state destructively (mirrors the global RNG's
%   non-backtracking stream; CLI/WASM bit-identical). Throws
%   existence_error(prng_state, unseeded) if no seed is installed — every
%   caller is guarded by current_search_seed/1, so reaching this seedless
%   is a program error. Exported for fill's §8.4c seeded top-3 pick (DP-8);
%   arrange's §7.6 knobs use it via seeded_permutation/2.
prng_draw(V) :-
    (   retract(prng_state(S0))
    ->  splitmix64(S0, V, S1),
        assertz(prng_state(S1))
    ;   throw(error(existence_error(prng_state, unseeded), _))
    ).

%!  prng_seed_state(+N:integer) is det.
%
%   Seed ONLY the module-owned PRNG stream, leaving search_seed/1 (the
%   seeded-path sentinel) untouched. The §8.4c default-path diversification
%   seam (DP-8/C3): fill's restart loop reseeds the stream from a PINNED
%   engine constant when a default-path attempt moves past strict greedy,
%   so the draw sequence — and therefore the output — stays a pure function
%   of the input. current_search_seed/1 remains false, so no load seam,
%   tie-break, or provenance path ever sees a "seed". Throws type_error on a
%   non-integer.
prng_seed_state(N) :-
    (   integer(N) -> true
    ;   throw(error(type_error(integer, N), _))
    ),
    retractall(prng_state(_)),
    S0 is N /\ 0xFFFFFFFFFFFFFFFF,
    assertz(prng_state(S0)).

%!  seeded_permutation(+List:list, -Perm:list) is det.
%
%   Selection shuffle driven by prng_draw/1 — one draw per element, index by
%   V mod remaining-length. The tiny modulo bias (~len/2^64) is irrelevant
%   here: the contract is reproducibility, not statistical uniformity.
%   A local Fenwick tree selects and deletes the same surviving original
%   position in O(log n), without changing the draw sequence. THROWS
%   (existence_error) if no search seed is installed — every caller guards on
%   current_search_seed/1 first. Exported since §8.4b (DP-6): fill's
%   perturbation seams reorder candidate ties and MRV slot ties through this
%   same PRNG stream, so arrange and fill inherit the identical CLI↔WASM
%   reproducibility guarantee.
seeded_permutation([], []) :- !.
seeded_permutation(List, Perm) :-
    length(List, N),
    compound_name_arguments(Items, items, List),
    functor(Live, fenwick, N),
    fenwick_init(1, N, Live),
    seeded_permutation_(N, Items, Live, Perm).

seeded_permutation_(0, _Items, _Live, []) :- !.
seeded_permutation_(N, Items, Live, [X|Perm]) :-
    prng_draw(V),
    Rank is V mod N,
    fenwick_select(Live, Rank, I),
    arg(I, Items, X),
    fenwick_delete(I, Live),
    N1 is N - 1,
    seeded_permutation_(N1, Items, Live, Perm).

% With every original position live, Fenwick cell I starts at lowbit(I).
fenwick_init(I, N, Live) :-
    (   I > N
    ->  true
    ;   Count is I /\ -I,
        nb_setarg(I, Live, Count),
        I1 is I + 1,
        fenwick_init(I1, N, Live)
    ).

% Find the smallest original index whose live-prefix count exceeds Rank.
fenwick_select(Live, Rank, I) :-
    functor(Live, fenwick, N),
    fenwick_top_bit(N, Bit),
    fenwick_select_bit(Bit, Live, N, Rank, 0, Pos),
    I is Pos + 1.

fenwick_top_bit(N, Bit) :-
    fenwick_top_bit_(1, N, Bit).

fenwick_top_bit_(Bit0, N, Bit) :-
    Bit1 is Bit0 << 1,
    (   Bit1 > N
    ->  Bit = Bit0
    ;   fenwick_top_bit_(Bit1, N, Bit)
    ).

fenwick_select_bit(0, _Live, _N, _Rank, Pos, Pos) :- !.
fenwick_select_bit(Bit, Live, N, Rank0, Pos0, Pos) :-
    Next is Pos0 + Bit,
    (   Next =< N,
        arg(Next, Live, Count),
        Count =< Rank0
    ->  Pos1 = Next,
        Rank1 is Rank0 - Count
    ;   Pos1 = Pos0,
        Rank1 = Rank0
    ),
    Bit1 is Bit >> 1,
    fenwick_select_bit(Bit1, Live, N, Rank1, Pos1, Pos).

fenwick_delete(I, Live) :-
    functor(Live, fenwick, N),
    fenwick_delete_(I, N, Live).

fenwick_delete_(I, N, Live) :-
    (   I > N
    ->  true
    ;   arg(I, Live, Count0),
        Count is Count0 - 1,
        nb_setarg(I, Live, Count),
        Step is I /\ -I,
        I1 is I + Step,
        fenwick_delete_(I1, N, Live)
    ).

% Seed-word order: which word anchors the layout. Deterministic = input order;
% seeded = a shuffled copy (the single biggest source of layout variety).
seed_word_order(Words, Order) :-
    ( search_seed(_) -> seeded_permutation(Words, Order) ; Order = Words ).

% Interior value ordering over the keysorted Count-Entry pairs (most-constrained
% first), dispatched on the threaded Perturb flag (constant heads, indexed -
% the file's enumerated-clause idiom). Deterministic (false) = the plain
% values; seeded (true) = shuffled WITHIN each equal-count bucket only, so the
% fail-first heuristic (and thus solution quality) is preserved while
% equally-ranked branches are explored in a seed-varied order.
order_candidates(false, Sorted, Ordered) :-
    pairs_values(Sorted, Ordered).
order_candidates(true, Sorted, Ordered) :-
    group_pairs_by_key(Sorted, Groups),
    maplist(shuffle_bucket, Groups, Buckets),
    append(Buckets, Ordered).

% The search's perturbation flag: read the search_seed/1 dynamic ONCE per
% search - at the first interior node, before any cache exists - and thread it
% forward inside the state bundle, instead of one dynamic-predicate lookup per
% search node (audit C26). The deterministic path is provably unchanged:
% Perturb == false is exactly the old per-node lookup failing, and no writer
% can change the seed mid-search (the setters are entry-time seams).
state_perturb(none, Perturb) :-
    ( search_seed(_) -> Perturb = true ; Perturb = false ).
state_perturb(state(_, _, Perturb), Perturb).

shuffle_bucket(_Count-Entries, Shuffled) :- seeded_permutation(Entries, Shuffled).

% Seed word (grid empty): branch over all words, as the other MRV strategies
% do; the next node builds the full cache (StateOut = none).
select_inc(Words, [], _StateIn, _GridLen, _Start, _Dir, _GIn, Entry, RemWords, none) :-
    seed_word_order(Words, SeedOrder),
    member(Entry, SeedOrder),
    remove_x(Entry, Words, RemWords).
% Otherwise: get current counts (full or incremental), order most-constrained
% first over the connectable words, pick backtrackably. The cache passed
% forward is this node's count map tagged with the chosen word's letters, so
% the next node only recounts words sharing a letter with it. The [_|_] head
% keeps the two clauses index-disjoint on arg 2 ([] vs cons), so no cut is
% needed to stop a seed-node call falling into this clause on backtracking.
select_inc(Words, [P|Ps], StateIn, GridLen, Start, Dir, GIn, Entry, RemWords, StateOut) :-
    PlacedWords = [P|Ps],
    state_perturb(StateIn, Perturb),
    inc_counts(StateIn, Words, PlacedWords, GridLen, Start, Dir, GIn, CountMap),
    % map_list_to_pairs keeps the ORIGINAL word terms (findall would copy them,
    % breaking the ==-based remove_x below and looping forever).
    map_list_to_pairs(count_of(CountMap), Words, Pairs),
    include(positive_key, Pairs, Placeable),
    keysort(Placeable, Sorted),
    order_candidates(Perturb, Sorted, Ordered),
    member(Entry, Ordered),
    remove_x(Entry, Words, RemWords),
    entry_letters(Entry, EntryLetters),
    StateOut = state(CountMap, EntryLetters, Perturb).

count_of(CountMap, [A|_], Count) :-
    get_assoc(A, CountMap, Count).

% Build the count map for the current words. With no cache yet, count them all;
% otherwise recount only words sharing a letter with the last-placed word and
% carry the rest forward from the previous map.
inc_counts(none, Words, PlacedWords, GridLen, Start, Dir, GIn, CountMap) :-
    empty_assoc(A0),
    foldl(full_count(PlacedWords, GridLen, Start, Dir, GIn), Words, A0, CountMap).
inc_counts(state(PrevMap, LastLetters, _Perturb), Words, PlacedWords, GridLen, Start, Dir, GIn, CountMap) :-
    empty_assoc(A0),
    foldl(inc_count(PrevMap, LastLetters, PlacedWords, GridLen, Start, Dir, GIn),
          Words, A0, CountMap).

full_count(PlacedWords, GridLen, Start, Dir, GIn, Entry, AIn, AOut) :-
    Entry = [A|_],
    mrv_count(2, PlacedWords, GridLen, Start, Dir, GIn, Entry, Count),
    put_assoc(A, AIn, Count, AOut).

inc_count(PrevMap, LastLetters, PlacedWords, GridLen, Start, Dir, GIn, Entry, AIn, AOut) :-
    Entry = [A|_],
    entry_letters(Entry, ELetters),
    (   shares_letter(ELetters, LastLetters)
    ->  mrv_count(2, PlacedWords, GridLen, Start, Dir, GIn, Entry, Count)
    ;   get_assoc(A, PrevMap, Count)            % carry forward (>= true count)
    ->  true
    ;   mrv_count(2, PlacedWords, GridLen, Start, Dir, GIn, Entry, Count)
    ),
    put_assoc(A, AIn, Count, AOut).

entry_letters([Word|_], Letters) :-
    answer_letters(Word, Letters).

% answer_letters(+Word, -Letters): the placement footprint (letters with space,
% hyphen, apostrophe, and period separators dropped) of a single answer atom.
% Word is ground, so this is a pure function of the atom and is tabled: the
% mrv_inc counting path (mrv_count/select_inc/inc_count) re-derives a word's
% letters per node, and the atom_chars + separator strip are memoized to one
% lookup after the first.
% Reset alongside pair_crossings/3 by reset_search_memos/0 at every top-level
% search entry, so inference counts stay self-contained per entry.
:- table answer_letters/2.
answer_letters(Word, Letters) :-
    stripped_letters(Word, Letters).

% The untabled strip, for callers outside a search (check_unique_answers/1):
% they must not leave memo entries behind before the entry's reset.
stripped_letters(Word, Letters) :-
    atom_chars(Word, L0),
    exclude(separator_char, L0, Letters).

% Word-separator characters: enumeration markers, not grid cells. Widened by
% the P4 native-schema rider: apostrophes and periods join space/hyphen
% (DON'T places D,O,N,T; ST. MORITZ places ST,MORITZ), so a seeded display
% answer can never place a literal punctuation cell (the revamp-R1 pattern).
% (delete/3, the previous strip, is deprecated in SWI 10 and took two passes.)
separator_char(' ').
separator_char('-').
separator_char('''').
separator_char('.').

%!  shares_letter(+Letters:list, +OtherLetters:list) is semidet.
%
%   True iff the two letter lists share at least one letter. Short-circuits
%   at the first shared letter (P6).
shares_letter(Letters, OtherLetters) :-
    member(L, Letters),
    memberchk(L, OtherLetters),
    !.


%!  find_intersecting_word(+Letters:list, +WLen:integer, +PlacedWords:list,
%!                         +GridLen:integer, ?Start:integer, ?Dir:atom) is nondet.
%
%   Locate a candidate start cell + direction at which a word with Letters
%   (placement length WLen) crosses one of PlacedWords, perpendicular to the
%   crossed word. With PlacedWords == [] (the first placement) it succeeds
%   once, leaving Start/Dir at the caller's ground seed values. On
%   backtracking it enumerates every crossing candidate that fits on the
%   grid; candidates are NOT yet fully legality-checked - assign_word/9 /
%   check_word_fits/5 accept or reject each one.

% No placed words; just use grounded Start and Dir values
find_intersecting_word(_Letters, _WLen, [], _GridLen, _Start, _Dir).

find_intersecting_word(Letters, WLen, PlacedWords, GridLen, Start, Dir) :-
    member(PW, PlacedWords),
    pw_letters(PW, PLetters),
    pw_dir(PW, PDir),
    pw_start(PW, PStart),
    % The (PPos,Pos) crossing sequence for this (new letters, placed letters)
    % pair is grid-independent and unchanging, so it is memoized once by
    % pair_crossings/3 (tabled) and replayed here. member/2 walks the precomputed
    % list in the SAME order the former inline intersection/list_to_set/nth1/nth1
    % conjunction produced (HARD requirement: order is golden-visible).
    %
    % NB member(Crossing, Crossings) then `Crossing = x(PPos, Pos)`, NOT
    % member(x(PPos, Pos), Crossings), is deliberate. Since SWI 11.1.1, member/2
    % with a compound element runs a trial unification per list element
    % (https://github.com/SWI-Prolog/swipl-devel/issues/1660; partly fixed in
    % 11.1.2). With a fresh-variable element it takes the cheap path, and the
    % separate unification is compiled inline. Measured 2026-12-19 on 11.1.2: arrange search
    % wall -2.3% (ladder) and -2.6% (real fixtures) vs the compound form, same
    % inference counts, byte-identical layouts. The same applies in
    % intersecting_source/7 below.
    pair_crossings(Letters, PLetters, Crossings),
    member(Crossing, Crossings),
    Crossing = x(PPos, Pos),
    calc_num(PDir, GridLen, PPos, PStart, PNum),
    swap_dir(PDir, Dir),
    calc_start(Dir, GridLen, Pos, PNum, Start),
    fits_on_grid(Dir, Start, WLen, GridLen).

% Source-retaining twin used only by A-D2 proof counts. Its conjunction is kept
% verbatim with find_intersecting_word/6 so source/crossing order and proof
% multiplicity match while existing greedy/assoc callers pay no wrapper call.
intersecting_source(Letters, WLen, PlacedWords, GridLen, Start, Dir, PW) :-
    member(PW, PlacedWords),
    pw_letters(PW, PLetters),
    pw_dir(PW, PDir),
    pw_start(PW, PStart),
    pair_crossings(Letters, PLetters, Crossings),
    member(Crossing, Crossings),
    Crossing = x(PPos, Pos),
    calc_num(PDir, GridLen, PPos, PStart, PNum),
    swap_dir(PDir, Dir),
    calc_start(Dir, GridLen, Pos, PNum, Start),
    fits_on_grid(Dir, Start, WLen, GridLen).

% pair_crossings(+Letters, +PLetters, -Crossings): the ordered list of x(PPos,Pos)
% cells at which a NEW word (letters Letters) can cross an already-placed word
% (letters PLetters) - PPos the crossing position in the placed word, Pos the
% position in the new word. Both letter-lists are GROUND (derived from the ground
% answer atom; the non-ground part of a [Answer,_{...}] entry never reaches here),
% so this is a pure function of the two letter sequences and is memoized with
% tabling: a search reuses each pair across all its nodes instead of re-deriving
% intersection/3 + list_to_set/2 + two nth1/3 backtracking passes per call.
%
% ORDER IS LOAD-BEARING. The findall reproduces the former inline conjunction
% verbatim: intersection/3 keeps Letters-order-with-duplicates, list_to_set/2
% dedupes to the new word's distinct crossing letters in first-occurrence order,
% then for each such Val, PPos ascends over the placed word and Pos ascends over
% the new word. Replaying the collected list preserves first (and all) solutions
% byte-for-byte. Val itself is not retained - the caller only needs the two
% positions. Tabling is supported under the SWI WASM build.
:- table pair_crossings/3.
pair_crossings(Letters, PLetters, Crossings) :-
    findall(x(PPos, Pos),
            ( intersection(Letters, PLetters, Vals),
              list_to_set(Vals, Vals2),
              member(Val, Vals2),
              nth1(PPos, PLetters, Val),
              nth1(Pos, Letters, Val) ),
            Crossings).


% The working grid is the bundle gs(LetterGrid, BoundaryGrid) (see init_gs/2):
% two grid-sized compound terms threaded as one. LetterGrid holds placed letters
% (empty = unbound var); BoundaryGrid marks the permanently-unfillable boundary
% cells of placed words (marked = atom `b`, empty = unbound var). Bundling keeps
% the deep counting chain (mrv_count / select_inc / inc_count) a pure pass-through
% - it never inspects the grid, only carries it - so only the sites that actually
% read cells (assign_word, check_word_fits, the greedy scorer, the fragment pin)
% destructure the bundle.

%!  assign_word(+Word:atom, +Letters:list, +WLen:integer, +Start:integer,
%!              +Dir:oneof([across,down]), +GridLen:integer, +GSIn, -Placed,
%!              -GSOut) is semidet.
%
%   Place Word (placement letters Letters, length WLen) at cell Start in Dir
%   on the gs(LetterGrid, BoundaryGrid) bundle: run the full legality core
%   (bounds, prev-cell, per-cell letter match / adjacency, boundary-merge,
%   next-cell), bind the letter cells, mark the word's boundary cells, and
%   return the pw/8 record Placed (clue number left unbound). GSIn and GSOut
%   are the SAME term - cells are bound in place and undone by the trail on
%   backtracking. Fails on any illegal placement.

% NB no placed-words argument: placement legality depends only on the grid
% state - the boundary grid subsumed the old placed-words scan, and the
% vestigial _PlacedWords parameter the arity-10 signature still advertised
% was dropped with it (C15).
assign_word(Word, Letters, WLen, Start, Dir, GridLen,
            gs(LGrid, BGrid), Placed, gs(LGrid, BGrid)) :-
    % Reject an off-grid (underflow) start cell. find_intersecting_word/6 can
    % compute a Start < 1 that still passes fits_on_grid (the end lands on-grid),
    % which the old assoc grid rejected implicitly: get_assoc/3 FAILED for the
    % absent negative key. arg/3 instead THROWS for a negative index (0 and
    % >arity still fail, as get_assoc did), so we reject Start < 1 here, once per
    % word. With Start >= 1 and a valid run, every downstream cell index is >= 1,
    % so no read can go negative (an over-grid index fails, never throws).
    Start >= 1,
    % make sure previous cell does not have a letter
    check_prev_cell(Dir, Start, GridLen, LGrid),
    assign_letters(Letters, Start, Dir, GridLen, Cells, LGrid, LGrid),
    % keep every word a maximal run: this word must not fill the boundary cell
    % of an already-placed word (docs/experiments.md I5). O(1)/cell via the
    % boundary grid: no cell of this word may be a marked boundary cell.
    no_word_merge_bg(Cells, BGrid),
    % Precompute the word's END cell (last of the cells run) once here so
    % mark_boundary/5 needs no last/2, and record it in the pw/8 record.
    last(Cells, End),
    % Incrementally maintain the boundary structure: mark THIS word's 0-2 on-grid
    % boundary cells (before-start / after-end). The trail undoes these marks on
    % backtrack, exactly as it undoes the letter bindings.
    mark_boundary(Start, End, Dir, GridLen, BGrid),
    Placed = pw(Word, Letters, Cells, Dir, WLen, Start, End, _Num).


% A valid crossword needs every word to be a MAXIMAL run of cells - bounded on
% both ends, in its own direction, by an empty cell or the grid edge.
% check_prev_cell/4 and check_next_cell/4 enforce that only at the moment a word
% is placed; a later, longer collinear word can pass straight through a shorter
% word's cells (the X==L branch of assign_letters/7 skips adjacency checks) and
% fill the cell just past its end, retroactively making the shorter word a
% "word inside a word". That produces two same-direction answers sharing a start
% cell, which assign_clue_numbers/2 cannot number. We forbid it here: the word
% being placed (cells Cells) must not occupy a marked boundary cell. (The reverse
% - an existing word occupying THIS word's boundary - is already caught by
% check_prev_cell/check_next_cell, so together the invariant holds inductively.)
%
% BoundaryGrid carries, for the current placed set, EXACTLY the union of every
% placed word's on-grid boundary cells - the same set the former placed-words
% scan (member/placed_boundary_cell/memberchk) recomputed per candidate - so the
% accept/reject is identical, at O(1) per cell instead of O(placed words).
no_word_merge_bg(Cells, BGrid) :-
    \+ ( member(Cell, Cells),
         arg(Cell, BGrid, Mark),
         nonvar(Mark) ).

% Mark a placed word's on-grid boundary cells in BoundaryGrid: the cell just
% before its start, and the cell just after its end, in the word's own direction
% (omitting either when the word abuts the grid edge there - the exact edge
% conditions the former placed_boundary_cell/3 used). arg/3 with `b` binds an
% empty boundary cell, or unifies harmlessly when two words' boundaries coincide.
mark_boundary(Start, End, Dir, GridLen, BGrid) :-
    (   is_start_cell(Dir, Start, GridLen)
    ->  true
    ;   prev_cell(Dir, Start, GridLen, Before),
        arg(Before, BGrid, b)
    ),
    (   is_end_cell(Dir, End, GridLen)
    ->  true
    ;   next_cell(Dir, End, GridLen, After),
        arg(After, BGrid, b)
    ).


%!  check_word_fits(+Letters:list, +Start:integer, +Dir:oneof([across,down]),
%!                  +GridLen:integer, +GS) is semidet.
%
%   A pure legality PROBE for the mrv_count Cap=2 counting path
%   (mrv_count_goal) and the greedy constructor's candidate scan (arrange.pl
%   word_best_placement/7). It answers "would assign_word/9 accept this
%   candidate?" with NO side effects - it binds no letter cell, marks no
%   boundary cell, and builds neither the Cells run nor the pw/8 record (all
%   of which assign_word materialized only for count_upto2 to discard) - so
%   it is cheaper per counted candidate and leaves nothing for count_upto2's
%   \+ to unwind (no trail churn in the loop).

% CORRECTNESS (must match assign_word exactly): Start >= 1 ; check_prev_cell ;
% per cell (not a marked boundary cell, then a matching existing letter OR an
% empty cell with free perpendicular neighbours) ; check_next_cell. Not binding is
% sound for a one-shot check: a straight run's cells are all distinct (no
% self-collision within one word) and adj_is_free reads only the two PERPENDICULAR
% off-line neighbours - never a cell this word occupies - so nothing a check would
% bind is ever re-read by the same check. Each counted candidate is thus evaluated
% against the same grid, exactly as assign_word is (whose bindings the counting
% loop backtracks away between candidates anyway). The boundary test is folded
% into the per-cell walk (an O(1) BoundaryGrid read) rather than run as a separate
% pass; the accept/reject SET is unchanged (a pure conjunction of the same
% conditions), so every count stays byte-identical to the placed-words scan.
check_word_fits(Letters, Start, Dir, GridLen, gs(LGrid, BGrid)) :-
    Start >= 1,
    check_prev_cell(Dir, Start, GridLen, LGrid),
    check_letters(Letters, Start, Dir, GridLen, BGrid, LGrid).

% Non-binding twin of assign_letters/7 with the O(1) boundary test folded in:
% same per-cell letter test (matching existing letter, or empty cell with free
% perpendicular neighbours) and same trailing check_next_cell/4, but it binds no
% cell, marks no boundary, and builds no Cells run or pw/8 record.
check_letters([], Num, Dir, GridLen, _BGrid, LGrid) :-
    check_next_cell(Dir, Num, GridLen, LGrid).
check_letters([L|Ls], Num, Dir, GridLen, BGrid, LGrid) :-
    arg(Num, BGrid, Mark), var(Mark),      % not a placed word's boundary cell
    arg(Num, LGrid, Cell),
    (   nonvar(Cell)
    ->  Cell == L
    ;   adj_is_free(Dir, Num, GridLen, LGrid)
    ),
    next_cell(Dir, Num, GridLen, Num2),
    check_letters(Ls, Num2, Dir, GridLen, BGrid, LGrid).


% Previous cell before start of word. Make sure it doesn't contain
% anything.
check_prev_cell(Dir, Num, GridLen, Grid) :-
    (   % don't check if start letter is start of a row/col
        is_start_cell(Dir, Num, GridLen)
    ->  true
    ;   % otherwise prev cell must be empty (an unbound var)
        prev_cell(Dir, Num, GridLen, Prev),
        arg(Prev, Grid, Cell), var(Cell)
    ).


% Next cell after end of word. Make sure it doesn't contain anything.
check_next_cell(Dir, Num, GridLen, Grid) :-
    prev_cell(Dir, Num, GridLen, Prev),
    (   % no need to check if prev was end of row/col
        is_end_cell(Dir, Prev, GridLen)
    ->  true
    ;   % then this cell must be empty (an unbound var)
        arg(Num, Grid, Cell), var(Cell)
    ).


% Assign each letter of the word, checking that adjacent cells are empty to
% prevent words being placed next to each other. The grid is mutated in place by
% binding empty cell vars, so GIn and GOut are the SAME term (backtracking
% unbinds via the trail); they thread as one.

% Last letter of word, make sure next cell is free
assign_letters([], Num, Dir, GridLen, [], Grid, Grid) :-
    check_next_cell(Dir, Num, GridLen, Grid).

assign_letters([L|Ls], Num, Dir, GridLen, [Num|RestCells], Grid, GridOut) :-
    arg(Num, Grid, Cell),
    (   nonvar(Cell)
    ->  % existing letter in this cell matches letter being placed,
        % nothing needs doing, we can continue to next letter
        Cell == L
    ;   % empty cell (an unbound var), so check adjacent cells are free
        % and then bind this cell to the letter
        adj_is_free(Dir, Num, GridLen, Grid),
        Cell = L
    ),
    next_cell(Dir, Num, GridLen, Num2),
    assign_letters(Ls, Num2, Dir, GridLen, RestCells, Grid, GridOut).


% check that adjacent cells are empty (unbound vars). arg/3 + var/1 is a pure
% test - it never binds a cell (aliasing a fresh local to an empty cell's var
% leaves both unbound), so a CHECK can never accidentally fill a cell.
%
% NB `M == 0` / `M == 1` (term comparison), NOT the arithmetic `=:=`, is
% DELIBERATE and measured on this per-cell hot path: in compiled clauses SWI
% (10.1.10; re-verified on 11.1.0, 2026-11-29, 11.1.1, 2026-12-13, and 11.1.2, 2026-12-19:
% b_eq_vc vs i_call((=:=)/2))
% inlines the ==-against-constant condition to a VM instruction (zero
% inferences) while `=:=` executes as a counted arithmetic call - swapping
% these two tests (+ fits_on_grid's \==) to the arithmetic forms cost
% +3.1-4.1% search inferences on every ratchet rung (audit C44c, reverted;
% compiled probe: +~1 inference per =:= evaluation). Truth values are
% identical: M comes fresh from is/2 and is always a plain integer.
adj_is_free(down, Num, GridLen, Grid) :-
    N1 is Num - 1,
    N2 is Num + 1,
    M is Num mod GridLen,
    (   M == 0                        % last cell in row
    ->  arg(N1, Grid, C1), var(C1)
    ;   M == 1                        % first cell in row
    ->  arg(N2, Grid, C2), var(C2)
    ;   arg(N1, Grid, C1), var(C1),
        arg(N2, Grid, C2), var(C2)
    ).

adj_is_free(across, Num, GridLen, Grid) :-
    N1 is Num - GridLen,
    N2 is Num + GridLen,
    LastCell is (GridLen * GridLen),
    (   N1 =< 0                       % before beginning of grid
    ->  arg(N2, Grid, C2), var(C2)
    ;   N2 > LastCell                 % after end of grid
    ->  arg(N1, Grid, C1), var(C1)
    ;   arg(N1, Grid, C1), var(C1),
        arg(N2, Grid, C2), var(C2)
    ).


%!  assign_clue_numbers(+PlacedWords:list, -Numbered:list) is det.
%
%   Assign crossword clue numbers to the placed pw/8 records: sort by start
%   cell, give two words sharing a start cell (one across + one down) the
%   same number, and number the groups 1..N in start-cell order. Returns the
%   records rebuilt with Num bound (pure rebuild, no setarg). Succeeds
%   exactly once without a choicepoint (determinism-audit L2) - callers need
%   no defensive once/1.
assign_clue_numbers(PlacedWords, WordsClues) :-
    % sort placed words by their start number
    map_list_to_pairs(start_is, PlacedWords, Pairs),
    keysort(Pairs, SortedPairs),

    % group clues that have the same start num together (ie a cell
    % that is start of both across and down clue) as these will
    % recieve the same clue number
    group_pairs_by_key(SortedPairs, GroupedPairs),

    % assign the clue numbers, starting at 1
    add_clue_nums(GroupedPairs, 1, WordsClues).


% Updates the placed words list by appending the clue number to the end
% of each word. The list now looks like this:
% placed words -- [word, letters, cells, dir, len, start, clue_num]
%
% Invariant: each key-group (words sharing a start cell) holds 1 or 2 words - a
% cell begins at most one across AND one down word, never 3+. The group's first
% word is consumed here; the tail goes through add_group_tail/4, which has
% deliberately only [] and [W2] clauses - a >2 group is structurally impossible
% and (by design) has no clause (P17).
%
% Head shapes are []/[_|_] on both predicates, so SWI's two-clause special-case
% indexing selects deterministically - assign_clue_numbers/2 succeeds WITHOUT a
% choicepoint, and callers need no defensive once/1 (determinism-audit L2).
add_clue_nums([], _, []).
add_clue_nums([_-[W|More]|Rest], ClueNum, [WClue|Clues]) :-
    add_clue_word(W, ClueNum, WClue),
    add_group_tail(More, ClueNum, Clues, RestClues),
    ClueNum2 is ClueNum + 1,
    add_clue_nums(Rest, ClueNum2, RestClues).

% The group's second word shares the first word's clue number (a cell that
% starts both an across and a down word). Difference-list tail: RestClues is
% where the remaining groups' clues continue.
add_group_tail([], _, Clues, Clues).
add_group_tail([W2], ClueNum, [WClue2|Clues], Clues) :-
    add_clue_word(W2, ClueNum, WClue2).


% JSON output
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%!  check_unique_answers(+Words:list) is det.
%
%   Throw if two input entries place the same letters; succeed silently
%   otherwise. Two entries with the same spelling throw
%   error(duplicate_answer(Answer), _). Two that differ only in separators
%   ('RE-COVER' and 'RECOVER') throw error(duplicate_answer(A, B), _): they
%   fill identical cells, so a search could lay one exactly on top of the
%   other, and a crossword does not repeat an entry. The emit-time metadata
%   join, keyed on the answer string, also relies on this check.
check_unique_answers(Words) :-
    findall(A, member([A|_], Words), Answers),
    (   same_letters_pair(Answers, A1, A2)
    ->  (   A1 == A2
        ->  throw(error(duplicate_answer(A1), _))
        ;   throw(error(duplicate_answer(A1, A2), _))
        )
    ;   true
    ).

%!  same_letters_pair(+Answers:list(atom), -A:atom, -B:atom) is semidet.
%
%   True when two members of Answers have the same letters once separators
%   are dropped. A and B are the first such pair in standard order of the
%   letters, in list order within the pair (keysort/2 is stable).
same_letters_pair(Answers, A, B) :-
    map_list_to_pairs(stripped_letters, Answers, Pairs),
    keysort(Pairs, Sorted),
    nextto(Letters-A, Letters-B, Sorted),
    !.

prolog:error_message(duplicate_answer(Answer)) -->
    [ 'duplicate answer ~q in clues; answers must be unique'-[Answer] ].
prolog:error_message(duplicate_answer(A, B)) -->
    [ 'answers ~q and ~q have the same letters; answers must be unique ignoring spaces and punctuation'-[A, B] ].


%!  emit_json(+NumberedPlacedWords:list, +Words:list, +GridLen:integer) is det.
%
%   Emit the solved crossword as a single JSON object (the canonical layout:
%   gridLength, dense grid rows, words array) on the current output. Words is
%   the original input list, used to rejoin per-word metadata.
emit_json(NumberedPlacedWords, Words, GridLen) :-
    build_grid_rows(NumberedPlacedWords, GridLen, GridRows),
    build_words(NumberedPlacedWords, Words, GridLen, WordObjs),
    Payload = _{gridLength: GridLen, grid: GridRows, words: WordObjs},
    current_output(Out),
    json_write_dict(Out, Payload),
    nl(Out).


%!  build_grid_rows(+PlacedWords:list, +GridLen:integer, -Rows:list) is det.
%
%   Build the dense GridLen x GridLen cell array, row-major. Empty cells are
%   the atom `null` (written as JSON null); filled cells are dicts
%   {letter, number, across, down}.
build_grid_rows(PlacedWords, GridLen, Rows) :-
    empty_assoc(A0),
    foldl(add_word_cells, PlacedWords, A0, CellMap),
    NumCells is GridLen * GridLen,
    numlist(1, NumCells, AllCells),
    maplist(cell_to_json(CellMap), AllCells, FlatCells),
    rows_of(FlatCells, GridLen, Rows).


%!  add_word_cells(+PW, +AssocIn:assoc, -AssocOut:assoc) is det.
%
%   Fold one placed pw/8 record's cells into the cell map (cell number ->
%   cell(Letter, AcrossNum, DownNum, CornerLabel)).
add_word_cells(PW, AIn, AOut) :-
    pw_cells(PW, Cells),
    pw_letters(PW, Letters),
    pw_dir(PW, Dir),
    pw_num(PW, Num),
    pw_start(PW, Start),
    foldl(add_cell(Dir, Num, Start), Cells, Letters, AIn, AOut).


% Record one cell's letter, its across/down clue numbers, and (if it is the
% start cell of a word) its corner-label number.
add_cell(Dir, Num, Start, Cell, Letter, AIn, AOut) :-
    (   get_assoc(Cell, AIn, cell(_, Ac0, Dn0, N0))
    ->  true
    ;   Ac0 = null, Dn0 = null, N0 = null
    ),
    ( Dir == across -> Ac = Num, Dn = Dn0 ; Ac = Ac0, Dn = Num ),
    ( Cell =:= Start -> N = Num ; N = N0 ),
    put_assoc(Cell, AIn, cell(Letter, Ac, Dn, N), AOut).


cell_to_json(CellMap, Cell, Json) :-
    (   get_assoc(Cell, CellMap, cell(Letter, Ac, Dn, N))
    ->  Json = _{letter: Letter, number: N, across: Ac, down: Dn}
    ;   Json = null
    ).


% Group a flat list of cells into rows of length GridLen.
rows_of([], _, []) :- !.
rows_of(Flat, GridLen, [Row|Rows]) :-
    length(Row, GridLen),
    append(Row, Rest, Flat),
    rows_of(Rest, GridLen, Rows).


%!  build_words(+PlacedWords:list, +Words:list, +GridLen:integer,
%!              -WordObjs:list(dict)) is det.
%
%   Build the canonical `words` array: one dict {number, direction, answer,
%   cells, meta} per placed word, in canonical emit order (clue number, then
%   across before down - see canonical_word_order/2). Metadata is rejoined
%   from the input list by answer - via a one-shot answer->meta assoc so the
%   join is O(n log n), not a member/2 rescan of the whole input per placed
%   word (P5).
build_words(PlacedWords, Words, GridLen, WordObjs) :-
    canonical_word_order(PlacedWords, Ordered),
    answer_meta_assoc(Words, MetaAssoc),
    maplist(placed_to_word(MetaAssoc, GridLen), Ordered, WordObjs).

%!  answer_meta_assoc(+Words:list, -Assoc:assoc) is det.
%
%   answer -> metadata dict for every input entry. An entry may omit metadata
%   ([Answer] -> _{}); answers are unique (every emit path runs
%   check_unique_answers/1 upstream: the CLI input paths, fill's emit_fill/4,
%   and the legacy research driver crossword/4), so no key clash.
answer_meta_assoc(Words, Assoc) :-
    findall(A-Meta,
            ( member(Entry, Words), Entry = [A|_],
              ( Entry = [_, M] -> Meta = M ; Meta = _{} ) ),
            Pairs),
    list_to_assoc(Pairs, Assoc).

% Canonical emit order for the `words` array: by clue number, then across before
% down (atom order 'across' @< 'down'). Two words sharing a start cell (same
% number, one across + one down) are otherwise emitted in placement order, which
% differs between the strict DFS and a fragment re-solve - breaking the
% emit -> re-ingest-as-fragment byte-identity (AC-EMIT-2, R3). num+dir is unique
% per word, so this is a total, stable order. The grid rows are built from cell
% occupancy and are unaffected. map_list_to_pairs (not findall) keeps the
% original pw/8 records (no copy).
canonical_word_order(PlacedWords, Ordered) :-
    map_list_to_pairs(word_canon_key, PlacedWords, Keyed),
    keysort(Keyed, Sorted),
    pairs_values(Sorted, Ordered).

word_canon_key(PW, Num-Dir) :- pw_num(PW, Num), pw_dir(PW, Dir).


placed_to_word(MetaAssoc, GridLen, PW, WordObj) :-
    pw_answer(PW, Answer),
    pw_dir(PW, Dir),
    pw_num(PW, Num),
    pw_cells(PW, Cells),
    maplist(cell_coord(GridLen), Cells, Coords),
    get_assoc(Answer, MetaAssoc, Meta),
    WordObj = _{number: Num, direction: Dir, answer: Answer,
                cells: Coords, meta: Meta}.


%!  cell_coord(+GridLen:integer, +Cell:integer, -RowCol:list(integer)) is det.
%
%   Cell number (1-based, row-major) to 0-based [Row, Col].
cell_coord(GridLen, Cell, [Row, Col]) :-
    Row is (Cell - 1) // GridLen,
    Col is (Cell - 1) mod GridLen.



% Placed word utility predicates:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%!  pw_answer(+PW, -Answer:atom) is det.
%!  pw_letters(+PW, -Letters:list) is det.
%!  pw_cells(+PW, -Cells:list(integer)) is det.
%!  pw_dir(+PW, -Dir:oneof([across,down])) is det.
%!  pw_len(+PW, -Len:integer) is det.
%!  pw_start(+PW, -Start:integer) is det.
%!  pw_num(+PW, -Num:integer) is det.
%
%   Field accessors for the placed-word record. A placed word is a
%   fixed-arity compound record (formerly a word{...} dict):
%
%       pw(Answer, Letters, Cells, Dir, Len, Start, End, Num)
%
%   End is the word's last cell (precomputed in assign_word/9). Num (the
%   clue number) is a fresh, unbound var until assign_clue_numbers/2 rebuilds
%   the record with it bound (a pure, setarg-free rebuild). The accessors are
%   arg/3-style one-liners the compiler indexes cheaply; call sites read like
%   the old dict gets.
pw_answer( pw(A,_,_,_,_,_,_,_), A).
pw_letters(pw(_,L,_,_,_,_,_,_), L).
pw_cells(  pw(_,_,C,_,_,_,_,_), C).
pw_dir(    pw(_,_,_,D,_,_,_,_), D).
pw_len(    pw(_,_,_,_,L,_,_,_), L).
pw_start(  pw(_,_,_,_,_,S,_,_), S).
pw_num(    pw(_,_,_,_,_,_,_,N), N).


start_is(PW, Start) :- pw_start(PW, Start).

% Bind the assigned clue number into a placed word by rebuilding the record with
% Num filled (pure; no setarg, no dict mutation). The unnumbered record's Num var
% is left untouched, so this is safe to backtrack over.
add_clue_word(pw(A,L,C,D,Len,S,E,_), ClueNum, pw(A,L,C,D,Len,S,E,ClueNum)).



% grid utility predicates
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

swap_dir(down, across).
swap_dir(across, down).


%!  start_locs(-Locs:list(atom)) is det.
%
%   The list of named start locations the search can seed from.
start_locs([topleft_across, topleft_down, topright, bottomleft]).

%!  start_loc(+Loc:atom, +GridLen:integer, -StartNum:integer,
%!            -StartDir:oneof([across,down])) is semidet.
%!  start_loc(-Loc:atom, +GridLen:integer, -StartNum:integer,
%!            -StartDir:oneof([across,down])) is multi.
%
%   The start cell number + direction of each named start location
%   (start_locs/1). With Loc bound: fails on an unknown name (valid_loc/1 is
%   the validating guard). With Loc unbound: enumerates all four locations.
start_loc(topleft_across, _GridLen, 1, across).
start_loc(topleft_down, _GridLen, 1, down).
start_loc(topright, GridLen, GridLen, down).
start_loc(bottomleft, GridLen, StartNum, across) :-
    StartNum is (GridLen * GridLen) - (GridLen - 1).


%!  fits_on_grid(+Dir:oneof([across,down]), +Start:integer, +WLen:integer,
%!               +GridLen:integer) is semidet.
%
%   True iff a word of length WLen starting at cell Start in Dir stays
%   within the grid (across: within Start's row; down: within the column).

% make sure word fits in the row...
fits_on_grid(across, Start, WLen, GridLen) :-
    M is Start mod GridLen,
    M \== 0,      % term comparison on purpose - see the adj_is_free/4 note (C44c)
    Space is GridLen - (M - 1),
    WLen =< Space.

% Make sure word fits in the column...
fits_on_grid(down, Start, WLen, GridLen) :-
    EndNum is Start + (GridLen * (WLen - 1)),
    EndNum =< GridLen * GridLen.


is_start_cell(across, Num, GridLen) :- 1 is Num mod GridLen.
is_start_cell(down, Num, GridLen) :- Num =< GridLen.
is_end_cell(across, Num, GridLen) :- 0 is Num mod GridLen.
is_end_cell(down, Num, GridLen) :- Num > (GridLen - 1) * GridLen.


prev_cell(across, Num, _GridLen, Prev) :- Prev is Num - 1.
prev_cell(down, Num, GridLen, Prev) :- Prev is Num - GridLen.


%!  next_cell(+Dir:oneof([across,down]), +Num:integer, +GridLen:integer,
%!            -Next:integer) is det.
%
%   The cell number one step from Num in Dir (across: +1; down: +GridLen).
%   Pure arithmetic - no bounds check; callers guard with fits_on_grid/4 /
%   is_end_cell/3.
next_cell(across, Num, _GridLen, Next) :- Next is Num + 1.
next_cell(down, Num, GridLen, Next) :- Next is Num + GridLen.


% Calculates the start of a word given the number
% of a letter that occurs at a certain position
calc_start(across, _GridLen, PPos, WNum, Start) :-
    Start is WNum - (PPos - 1).

calc_start(down, GridLen, PPos, WNum, Start) :-
    Start is WNum - (GridLen * (PPos - 1)).


% Calulates the number of a letter in a word given
% the position in the word and the number it starts at
calc_num(across, _GridLen, WPos, WStart, WNum) :-
    WNum is  WStart + (WPos - 1).

calc_num(down, GridLen, WPos, WStart, WNum) :-
    WNum is  WStart + (GridLen * (WPos - 1)).


%!  init_grid(+GridLen:integer, -Grid:compound) is det.
%
%   A fresh letter grid: the compound term grid(C1,...,C(N*N)); cell Num is
%   arg Num, an unbound var when empty. functor/3 builds it with N*N fresh
%   variables in one allocation (441 args at 21x21 is fine). See the
%   data-structure note at the top of this file.
init_grid(GridLen, Grid) :-
    NumTiles is GridLen * GridLen,
    functor(Grid, grid, NumTiles).

%!  init_gs(+GridLen:integer, -GS) is det.
%
%   A fresh working-grid bundle gs(LetterGrid, BoundaryGrid) - what the
%   search threads. LetterGrid is the letter grid above; BoundaryGrid is a
%   second grid-sized all-var term in which assign_word marks the placed
%   words' boundary cells (atom `b`), giving no_word_merge_bg/2 and
%   check_word_fits/5 an O(1) arg/3+nonvar boundary test instead of a scan
%   over all placed words. Boundary cells stay UNBOUND in LetterGrid (they
%   must still read as empty to check_prev/next_cell and adj_is_free - a
%   nonvar sentinel there would change the search); the mark lives only in
%   BoundaryGrid. Both structures backtrack via the trail, so the bundle
%   threads exactly as the single grid did.
init_gs(GridLen, gs(LGrid, BGrid)) :-
    init_grid(GridLen, LGrid),
    init_grid(GridLen, BGrid).



% (the solved crossword is emitted as JSON by emit_json/3; see the
% "JSON output" section above)



% generic utility predicates
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%!  remove_x(+X, +List:list, -Rest:list) is det.
%
%   Rest is List with the first ==-identical occurrence of X removed
%   (identity, not unification: entries are selected from List by member/2
%   upstream, so the match must be the very term, never a unifiable
%   lookalike). If X does not occur, Rest is List. The []/[_|_] heads are
%   index-disjoint and the if-then-else leaves no choicepoint, so the
%   traversal is deterministic - the search backtracks straight to member/2's
%   real alternative instead of grinding through one dead remove_x
%   choicepoint per traversed element.
remove_x(_, [], []).
remove_x(Y, [X|Xs], R) :-
    (   Y == X
    ->  R = Xs
    ;   R = [X|Tail],
        remove_x(Y, Xs, Tail)
    ).
