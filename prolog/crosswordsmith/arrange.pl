% arrange.pl - Flavour-A layout engine: the scoring oracle + the
% construct/rescore/emit driver, fragment seeding, diverse candidates, and the
% greedy density constructor (moved here from metrics.pl - see the section at
% the foot of this file). See docs/arrange-implementation-plan.md and
% docs/design-spec.md §7.
%
% This file deliberately does NOT define `main`/initialization, so it can be
% loaded by a harness without side effects. It reuses core.pl's legality core
% and MRV-inc branch step and the checking metrics — both explicit imports
% below (crosswordsmith_core, crosswordsmith_metrics). (The Phase-1.5
% `gate_*` measurement harness that lived here was removed once the gate's
% descope decision was recorded in the implementation plan.)
%
% Exports: the four *_solve CLI seams, the fragment API the driver and fill
% share (load_fragment/4, reconcile_fragment_size/3), set_check_target/1
% (the only sanctioned writer of the module-private check_target_override/1
% dynamic), and two non-CLI seams: arrange_outcome/5 (browser/WASM) and
% arrange_best_layout/6 (the benchmark search sampler — C25 export
% promotion). White-box test helpers are NOT exported — arrange.plt reaches
% them as crosswordsmith_arrange:Pred(...).

:- module(crosswordsmith_arrange,
          [ arrange_solve/4,
            arrange_fragment_solve/5,
            arrange_candidates_solve/5,
            arrange_enumerate_solve/2,
            % the browser/WASM envelope seam (no emit, tagged outcome) —
            % crosswordsmith_browser is its consumer
            arrange_outcome/5,
            % the benchmark search seam (budget-explicit; benchmarks/
            % subjects.pl) — every recorded search_inf baseline is defined
            % against /6, so benchmarks must never re-point elsewhere
            arrange_best_layout/6,
            load_fragment/4,
            fragment_doc/4,
            reconcile_fragment_size/3,
            set_check_target/1,
            % fill's emit_fill(max) delegates its cropped emit here
            emit_arrange/4
          ]).

% All library imports carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).
% library(json), NOT the legacy library(http/json) alias — the alias does not
% resolve in the WASM image (C6): fragment load + the JSON emits.
:- use_module(library(json), [json_read_dict/2, json_write_dict/2]).
:- use_module(library(apply), [exclude/3, foldl/4, maplist/3]).
:- use_module(library(aggregate), [aggregate_all/3]).
:- use_module(library(assoc),
              [assoc_to_keys/2, empty_assoc/1, get_assoc/3, list_to_assoc/2]).
:- use_module(library(lists),
              [append/3, member/2, nextto/3, numlist/3, reverse/2, selectchk/3]).
:- use_module(library(ordsets), [ord_union/3]).
% map_list_to_pairs/3, pairs_values/2 (fragment ordering, candidate rescore,
% and the greedy constructor's seed selection).
:- use_module(library(pairs), [map_list_to_pairs/3, pairs_values/2]).

% The shared metric layer: optimizer signals (word_checked_count/3,
% placed_bbox/4, word_cells/5), the answer footprint (word_letters/3), and
% cell_rc/4 for the constructor's bbox-growth scoring.
:- use_module(crosswordsmith(metrics),
              [ word_checked_count/3,
                word_letters/3,
                placed_bbox/4,
                word_cells/5,
                cell_rc/4,
                crossing_count/6,
                layout_dir_cells/2,
                word_checked_bitmap/3,
                bits_checked_count/2,
                bits_max_unch_run/2
              ]).

% The shared substrate: legality core + MRV-inc branch step, layout build +
% numbering, geometry, and the strategy registry.
:- use_module(crosswordsmith(core),
              [ verbose_report/2,
                assign_clue_numbers/2,
                build_grid_rows/3,
                build_words/4,
                answer_meta_assoc/2,
                add_word_cells/3,
                cell_coord/3,
                init_gs/2,
                fits_on_grid/4,
                assign_word/9,
                check_word_fits/5,
                assign_words_inc/9,
                % the C1/C48 memo-hygiene seam: run ONCE at each of this
                % module's top-level search entries (see core.pl)
                reset_search_memos/0,
                pw_answer/2,
                pw_cells/2,
                pw_dir/2,
                pw_len/2,
                pw_start/2,
                pw_num/2,
                remove_x/3,
                shares_letter/2,
                % the --seed/--shuffle state (§7.6)
                current_search_seed/1,
                seeded_permutation/2,
                check_unique_answers/1
              ]).

% The search for layouts of every word, and the floating canvas the greedy
% constructor shares with it.
:- use_module(crosswordsmith(layout_search),
              [ search_layout/7,
                all_layouts/3,
                floating_seed/6,
                frame_window/4,
                crossing_placement/7,
                layout_on_grid/4
              ]).
:- use_module(crosswordsmith(layout_improve), [ improve_layout/7 ]).
:- use_module(crosswordsmith(layout_proof), [ prove_layout/5 ]).


% ---------------------------------------------------------------------------
% Phase 1 - the scoring oracle (from-scratch capped reward over a placement).
% ---------------------------------------------------------------------------

% Default integer weights: WCap:WTail = 5:1  => epsilon = WTail/WCap = 0.2.
arrange_weights(5, 1).

% Per-word checking target: ceil(L/2) by default (== word_meets_half/2's
% threshold in metrics.pl; L is the placed dict's `len`). The §7.2 reachability
% escape hatch `--check-target N` lowers the ceiling to min(ceil(L/2), N) via
% check_target_override/1 (absent => the default). min/2 means N only ever
% LOWERS the target - an N above ceil(L/2) is a no-op - matching the spec intent
% ("lowering target below ceil(L/2) where half is unreachable").
% Invariant: at most ONE check_target_override/1 fact. set_check_target/1 (the
% exported setter - the ONLY sanctioned writer; the dynamic itself is
% module-private) always retractall's before assertz, so check_target/2's `->`
% (which commits to the first solution) reads the single current override. Do
% not assertz a second without retracting (P17).
:- dynamic check_target_override/1.
check_target(L, T) :-
    T0 is (L + 1) // 2,
    ( check_target_override(K) -> T is min(T0, K) ; T = T0 ).

%!  set_check_target(+N:integer) is semidet.
%
%   Install the global --check-target ceiling (spec §7.2 reachability escape
%   hatch). -1 (the CLI's "not given" sentinel) clears any override; N>=1
%   lowers each word's target to min(ceil(L/2), N). Argument validation (and
%   the CLI error message) stays with the driver; this setter FAILS on
%   anything else rather than half-updating the state.
set_check_target(-1) :- !, retractall(check_target_override(_)).
set_check_target(N) :-
    integer(N), N >= 1,
    retractall(check_target_override(_)),
    assertz(check_target_override(N)).

% Per-word integer reward contribution:
%   WCap * min(checked, target) + WTail * checked
% checked(w) is reused from metrics.pl's word_checked_count/3 (W's cells that
% are also covered by a perpendicular placed word).
word_reward(WCap, WTail, PW, Placed, R) :-
    pw_len(PW, L),
    check_target(L, T),
    word_checked_count(PW, Placed, C),
    Capped is min(C, T),
    R is WCap * Capped + WTail * C.

% Total objective over a complete (or partial) placement - the from-scratch
% oracle Phase 2's incremental delta must match.
% NB named helper, not a yall lambda: this module never imports library(yall),
% so a `>>` here would be interpreted (meta-call + lambda copy per placed word
% per rescore) - the cost mode fill.pl's alpha_chars/2 comment documents
% avoiding. First-order closure instead.
layout_reward(WCap, WTail, Placed, Reward) :-
    foldl(add_word_reward(WCap, WTail, Placed), Placed, 0, Reward).

add_word_reward(WCap, WTail, Placed, PW, A0, A) :-
    word_reward(WCap, WTail, PW, Placed, R),
    A is A0 + R.

% How many placed words reach their cap (checked >= ceil(L/2)) - the
% reachability probe: if this is ~0, the cap is inert and the objective has
% degenerated to plain total-crossings.
cap_binding_count(Placed, Count) :-
    aggregate_all(count,
                  ( member(PW, Placed),
                    pw_len(PW, L), check_target(L, T),
                    word_checked_count(PW, Placed, C),
                    C >= T ),
                  Count).

% §7.2 (INV-3): when the cap binds on NO placed word, the objective has
% degenerated to plain total-crossings. That compromise - like a best-effort
% drop - is reported in the emitted payload's diagnostics property
% (json-output-spec §6.4) rather than on stderr: arrange output is best-effort
% by nature, so quality caveats are data for the consumer, not terminal noise.
cap_inert(Placed, CapInert) :-
    cap_binding_count(Placed, CB),
    (   CB =:= 0 -> CapInert = true ; CapInert = false ).

% The diagnostics.arrange sub-dict for an emitted layout: what the solver
% alone knows about how the result compromised. Recomputed from the final
% placement so every emit path (strict, best-effort, fragment, candidates)
% reports identically. dropped preserves input order. `seed` is added ONLY when
% --seed/--shuffle perturbed the search (provenance to reproduce the layout via
% --seed N); a deterministic run omits it, so its output is byte-unchanged.
arrange_diag_dict(Numbered, Words, Diag) :-
    arrange_weights(WCap, WTail),
    layout_reward(WCap, WTail, Numbered, Reward),
    cap_inert(Numbered, CapInert),
    dropped_answers(Words, Numbered, Dropped),
    Base = _{capInert: CapInert, dropped: Dropped, reward: Reward},
    (   current_search_seed(Seed)
    ->  put_dict(seed, Base, Seed, Diag)
    ;   Diag = Base
    ).

% maplist/exclude, not findall: these are deterministic 1:1 maps/filters and
% copy nothing — findall copies every collected term, the exact footgun the
% apply_move comment below documents for non-ground [Answer, _{...}] entries
% (audit C27). Named helpers, not lambdas (C13: this module never imports
% library(yall), so a >> here would be meta-called).
dropped_answers(Words, Placed, Dropped) :-
    maplist(pw_answer, Placed, PlacedAnswers),
    maplist(entry_answer, Words, All),
    exclude(answer_placed(PlacedAnswers), All, Dropped).

% The answer atom of one input entry [Answer|_] (answer first, maybe meta).
entry_answer([A|_], A).

answer_placed(PlacedAnswers, A) :- memberchk(A, PlacedAnswers).

% Human-readable cap-status suffix for the --verbose summary line (the
% payload's capInert, surfaced for interactive runs that opted in).
cap_status_note(Placed, Note) :-
    (   cap_inert(Placed, true)
    ->  Note = " (cap inert: objective = total-crossings; tune with --check-target)"
    ;   Note = ""
    ).


% ---------------------------------------------------------------------------
% Strict layout: search, compare a few, emit, with size framing.
%
% By default this driver starts from greedy layouts and improves them step by
% step (layout_improve.pl), which also places the words they lack.
% layout_proof.pl decides whether there is a layout at all: briefly for a short
% list that looks difficult, and to the end if nothing else finds one.
%
% Seeded requests must vary, so they start from a layout that layout_search.pl
% finds from a random first word, and improve it for fewer steps. Best-effort
% uses that search alone.
% ---------------------------------------------------------------------------

% Inference budget for one whole request, shared by everything it tries.
arrange_budget(500_000_000).

% search_round(FirstWords, MaxNodes): try this many first words with this node
% limit each, in this order. A search that has gone wrong rarely recovers, so
% short searches from several words find most layouts far sooner than one long
% one. The last round is unlimited: one search run to the end is what proves a
% list infeasible. Measured in docs/experiments.md (A-F1).
search_round(8, 200).
search_round(4, 1000).
search_round(2, 5000).
search_round(1, inf).

% Compare this many layouts: more for short lists, where a layout is cheap.
layouts_to_compare(Words, Count) :-
    length(Words, N),
    Count is max(1, min(4, 80 // N)).

% Internal default-budget form: reads arrange_budget/1 and delegates to /6.
% Outcome contract as documented on /6 below.
arrange_best_layout(Words, GridLen, Numbered, Reward, Outcome) :-
    arrange_budget(Budget),
    arrange_best_layout(Words, GridLen, Budget, Numbered, Reward, Outcome).

%!  arrange_best_layout(+Words:list, +GridLen:integer, +Budget:integer,
%!                      -Numbered:list, -Reward:integer,
%!                      -Outcome:oneof([placed,not_proven,infeasible])) is det.
%
%   The best-scoring complete layout found, at the top-left of the grid. Budget
%   is one inference budget for the whole request; the internal /5 reads the
%   shipped default from arrange_budget/1.
%   Always succeeds exactly once. Without a layout, Numbered = [], Reward = -1
%   and Outcome is not_proven (the budget ran out, or the list was too long for
%   the search to the end; see layout_proof.pl) or infeasible (that search
%   finished). If the budget runs out after a layout was found, that
%   layout is the answer. An empty word list has the empty layout.
%
%   Exported for the benchmark search sampler (benchmarks/subjects.pl),
%   which raises Budget above the shipped default so hard rungs run to true
%   completion (C25 export promotion, 2026-07-06). Every recorded search_inf
%   baseline is defined against this predicate; benchmarks must not re-point
%   at another seam (e.g. arrange_outcome/5) — that would silently move the
%   gated counts.
arrange_best_layout(Words, GridLen, Budget, Numbered, Reward, Outcome) :-
    % Top-level search entry: one memo reset per request (core.pl
    % reset_search_memos/0, C1/C48). Everything the request tries
    % shares the memos.
    reset_search_memos,
    ( current_search_seed(_) -> Method = seeded ; Method = improve ),
    best_layout(Words, GridLen, Budget, Method, Numbered, Reward, Outcome).

% arrange_best_layout/6 without the reset. Method is improve (the default),
% seeded, or search: layout_search.pl alone, which best-effort uses.
best_layout([], _GridLen, _Budget, _Method, [], 0, placed).
best_layout(Words, GridLen, Budget, Method, Numbered, Reward, Outcome) :-
    Words = [_|_],
    % best(Reward, Layout, Found, Tie), updated in place, so it survives running
    % out of budget. Found counts the layouts noted.
    Best = best(-1, none, 0, none),
    % No catch/3: call_with_inference_limit/3 reports the budget itself, so an
    % exception here is a real bug and must surface.
    call_with_inference_limit(
        find_layouts(Method, Words, GridLen, Best, End),
        Budget, Limit),
    Best = best(Reward, BestPlaced, _, _),
    (   BestPlaced \== none
    ->  assign_clue_numbers(BestPlaced, Numbered),
        Outcome = placed
    ;   Numbered = [],
        (   Limit \== inference_limit_exceeded, End == exhausted
        ->  Outcome = infeasible
        ;   Outcome = not_proven
        )
    ).

% End is exhausted if there is no layout. Otherwise it says nothing: Best tells.
find_layouts(search, Words, GridLen, Best, End) :-
    words_longest_first(Words, Firsts),
    layouts_to_compare(Words, Wanted),
    findall(round(Count, MaxNodes), search_round(Count, MaxNodes), Rounds),
    search_rounds(Rounds, Firsts, Words, GridLen, Wanted, Best, End).
find_layouts(improve, Words, GridLen, Best, End) :-
    words_longest_first(Words, Firsts),
    improve_greedy(Firsts, Words, GridLen, Best, End).
find_layouts(seeded, Words, GridLen, Best, End) :-
    seeded_start(Words, GridLen, Firsts, Start, End0),
    Start = best(_, Placed, _, _),
    (   Placed \== none
    ->  improve_layouts([placed(Placed)], Words, GridLen, Best),
        End = placed
    ;   End0 == exhausted
    ->  End = exhausted
    ;   improve_greedy(Firsts, Words, GridLen, Best, End)
    ).

% The words in random order, and the layout that a seeded request starts from. Only
% the first round is searched: if it finds nothing, improving a layout that lacks
% words finds one sooner than a longer search does.
seeded_start(Words, GridLen, Firsts, Start, End) :-
    seeded_permutation(Words, Firsts),
    once(search_round(Count, MaxNodes)),
    Start = best(-1, none, 0, none),
    search_rounds([round(Count, MaxNodes)], Firsts, Words, GridLen, 1, Start, End).

% Improve the greedy layouts from each of Firsts, in that order, or find that
% there is no layout.
improve_greedy([First|Firsts], Words, GridLen, Best, End) :-
    (   once(greedy_construct(Words, GridLen, First, Placed, Dropped))
    ->  quick_check(Dropped, Words, GridLen, Checked),
        (   Checked == exhausted
        ->  End = exhausted
        ;   improve_layouts([Checked, greedy(Placed, Dropped), seeds(Firsts)],
                            Words, GridLen, Best),
            arg(3, Best, Found),
            (   Found > 0
            ->  End = placed
            ;   prove_layout(Words, GridLen, inf, Result, _Nodes),
                improve_layouts([Result], Words, GridLen, Best),
                End = Result
            )
        )
    ;   End = exhausted                 % the word is longer than the grid
    ).

% ---------------------------------------------------------------------------
% The default: improve greedy layouts
% ---------------------------------------------------------------------------

% If a short list's first greedy layout lacks words, look briefly for a layout,
% or for a proof that there is none. Most impossible lists of this length are
% settled here, before any time goes into improving. With more words a search
% seldom settles anything, so there only the test that comes before it is run: do
% the words share enough letters to be connected at all?
quick_check([], _Words, _GridLen, node_limit).
quick_check([_|_], Words, GridLen, Result) :-
    length(Words, Count),
    ( Count =< 15 -> MaxNodes = 2000 ; MaxNodes = 0 ),
    prove_layout(Words, GridLen, MaxNodes, Result, _Nodes).

% improve_steps(Count, Limit, More): how many steps to spend on the layouts of a
% list of Count words, and how many more while none has every word. A short list
% has fewer layouts to find, and its users would notice the time most (measured
% in docs/experiments.md, A-F4). With a seed, lists of fewer than ten words get half
% as many: with more, most seeds end at the same few layouts (A-F5).
improve_steps(Count, Limit, 900) :-
    Steps is Count*(Count - 3),
    (   current_search_seed(_),
        Count < 10
    ->  Limit is max(5, Steps // 2)
    ;   Limit is min(100, max(10, Steps))
    ).

% Improve each layout that Sources give, in that order, until the steps run out.
% A layout is left when a round of steps changes nothing.
improve_layouts(Sources, Words, GridLen, Best) :-
    length(Words, Count),
    improve_steps(Count, Limit, More0),
    Steps = steps(0, Limit, More0),
    ( current_search_seed(_) -> Shuffle = true ; Shuffle = false ),
    forall(( member(Source, Sources),
             source_layout(Source, Words, GridLen, Steps, Best, Placed, Dropped) ),
           improve_layout(Placed, Dropped, GridLen, Steps, Shuffle, layout_quality,
                          note_improved(Best))).

% A layout to start from, and the entries it lacks. The seed words come last, as
% each greedy layout takes time to build.
source_layout(placed(Placed), _, _, _, _, Placed, []).
source_layout(greedy(Placed, Dropped), _, _, Steps, Best, Placed, Dropped) :-
    steps_left(Steps, Best).
source_layout(seeds(Seeds), Words, GridLen, Steps, Best, Placed, Dropped) :-
    member(Seed, Seeds),
    steps_left(Steps, Best),
    once(greedy_construct(Words, GridLen, Seed, Placed, Dropped)).

% Once a layout has every word, the extra steps are gone.
steps_left(Steps, Best) :-
    arg(3, Best, Found),
    ( Found > 0 -> nb_setarg(3, Steps, 0) ; true ),
    Steps = steps(Done, Limit, More),
    Done < Limit + More.

% Destructive like note_layout/2.
note_improved(Best, Placed, Reward, Tie) :-
    Best = best(BestReward, _, Found0, BestTie),
    Found is Found0 + 1,
    nb_setarg(3, Best, Found),
    (   Reward-Tie @> BestReward-BestTie
    ->  nb_setarg(2, Best, Placed),
        nb_setarg(1, Best, Reward),
        nb_setarg(4, Best, Tie)
    ;   true
    ).

% The reward, and what decides between layouts with the same one: the house
% rules it doesn't cover (design-spec §8.1), as minus the number of faults.
layout_quality(Placed, Reward, Tie) :-
    arrange_weights(WCap, WTail),
    layout_dir_cells(Placed, DirCells),
    foldl(add_word_quality(WCap, WTail, DirCells), Placed, 0-0, Reward-Faults),
    Tie is -Faults.

add_word_quality(WCap, WTail, DirCells, PW, Reward0-Faults0, Reward-Faults) :-
    pw_len(PW, Len),
    check_target(Len, Target),
    word_checked_bitmap(PW, DirCells, Bits),
    bits_checked_count(Bits, Checked),
    Reward is Reward0 + WCap*min(Checked, Target) + WTail*Checked,
    unchecked_faults(Bits, Faults1),
    Faults is Faults0 + Faults1.

% A fault is three or more unchecked letters in a row, or two at an end of the
% word: 0 to 3 in all.
unchecked_faults(Bits, Faults) :-
    ( bits_max_unch_run(Bits, Run), Run >= 3 -> Long = 1 ; Long = 0 ),
    ( Bits = [0, 0|_] -> Start = 1 ; Start = 0 ),
    ( append(_, [0, 0], Bits) -> End = 1 ; End = 0 ),
    Faults is Long + Start + End.

% ---------------------------------------------------------------------------
% Search from different first words (seeded requests and best-effort)
% ---------------------------------------------------------------------------

% Stop after the first round that found a layout, or as soon as a search is
% exhausted without one: it has then covered every layout there is.
search_rounds([round(Count, MaxNodes)|Rounds], Firsts, Words, GridLen, Wanted,
              Best, End) :-
    first_n(Count, Firsts, RoundFirsts),
    search_round_words(RoundFirsts, MaxNodes, Words, GridLen, Wanted, Best,
                       RoundEnd),
    (   RoundEnd == continue, Rounds = [_|_]
    ->  search_rounds(Rounds, Firsts, Words, GridLen, Wanted, Best, End)
    ;   End = RoundEnd
    ).

search_round_words([], _, _, _, _, best(_, _, Found, _), End) :-
    ( Found =:= 0 -> End = continue ; End = placed ).
search_round_words([First|Firsts], MaxNodes, Words, GridLen, Wanted, Best, End) :-
    ( current_search_seed(_) -> Shuffle = true ; Shuffle = false ),
    search_layout(Words, First, GridLen, MaxNodes, Shuffle, Result, _Nodes),
    note_layout(Result, Best),
    arg(3, Best, Found),
    (   Found >= Wanted
    ->  End = placed
    ;   Result == exhausted, Found =:= 0
    ->  End = exhausted
    ;   search_round_words(Firsts, MaxNodes, Words, GridLen, Wanted, Best, End)
    ).

% Destructive on purpose (see Best above). nb_setarg/3 copies the layout, so
% nothing in it depends on the search that is about to be undone.
note_layout(placed(Placed), Best) :-
    arrange_weights(WCap, WTail),
    layout_reward(WCap, WTail, Placed, Reward),
    Best = best(BestReward, _, Found0, _),
    Found is Found0 + 1,
    nb_setarg(3, Best, Found),
    (   Reward > BestReward
    ->  nb_setarg(2, Best, Placed),
        nb_setarg(1, Best, Reward)
    ;   true
    ).
note_layout(node_limit, _).
note_layout(exhausted, _).

% The first N elements of List, or all of a shorter one.
first_n(N, List, Prefix) :-
    length(List, Len),
    PrefixLen is min(N, Len),
    length(Prefix, PrefixLen),
    append(Prefix, _, List).

% Construct the best strict layout, emit it (framed by SizeMode) on stdout,
% report on stderr. On any non-placed outcome: report + fail with no stdout
% (the json-output-spec §6.3 "no output / non-zero exit" contract).
arrange_strict_solve(Words, GridLen, SizeMode) :-
    check_unique_answers(Words),
    arrange_best_layout(Words, GridLen, Numbered, Reward, Outcome),
    (   Outcome == placed
    ->  emit_arrange_diag(Numbered, Words, GridLen, SizeMode),
        length(Numbered, NP),
        cap_status_note(Numbered, Note),
        verbose_report("arrange: grid ~w, mode ~w, placed ~w, reward ~w~w~n",
                       [GridLen, SizeMode, NP, Reward, Note])
    ;   arrange_report_failure(Outcome, Words, GridLen),
        fail
    ).

arrange_report_failure(not_proven, _Words, GridLen) :-
    format(user_error,
           "arrange: not proven within budget on ~wx~w grid \c
(search did not complete; feasibility unresolved)~n",
           [GridLen, GridLen]).
arrange_report_failure(infeasible, Words, GridLen) :-
    (   unplaceable_words(Words, Bad), Bad = [_|_]
    ->  format(user_error,
               "arrange: cannot place all words on ~wx~w grid; \c
words with no possible crossing: ~w~n",
               [GridLen, GridLen, Bad])
    ;   format(user_error,
               "arrange: no complete placement on ~wx~w grid \c
(grid too small or no full interlock)~n",
               [GridLen, GridLen])
    ).

% A word sharing no letter with any other word can never be crossed - the
% spec's "genuinely unplaceable (no legal intersection anywhere)".
unplaceable_words(Words, Bad) :-
    exclude(crossable_in(Words), Words, BadEntries),
    maplist(entry_answer, BadEntries, Bad).

crossable_in(Words, Entry) :- word_shares_letter(Entry, Words).

word_shares_letter(Entry, Words) :-
    Entry = [A|_], word_letters(Entry, Ls, _),
    member(Other, Words), Other = [B|_], B \== A,
    word_letters(Other, OLs, _),
    shares_letter(Ls, OLs).   % short-circuits at the first shared letter (P6)


% --- Phase 4: best-effort (drop) via the greedy constructor ----------------
% Per the Phase-1.5 result, best-effort is served by metrics.pl's greedy
% constructor (which drops words it cannot place), NOT a drop-branch on the
% strict DFS. Construct a layout from each seed word on the given grid,
% then rescore and pick lexicographically: most words placed, then highest
% reward. If even that layout drops a word, a short strict search tries to place
% them all.

% Inference budget for that strict search. On the lists measured it succeeds
% within 2M or not even at 50M (docs/experiments.md, A-F1).
best_effort_strict_budget(5_000_000).

arrange_best_effort(Words, GridLen, Numbered, Reward, NumPlaced, Dropped) :-
    arrange_greedy(Words, GridLen, Numbered0, Reward0, NumPlaced0, Dropped0),
    (   Dropped0 = [_|_],
        best_effort_strict_budget(Budget),
        best_layout(Words, GridLen, Budget, search, Numbered1, Reward1, placed)
    ->  Numbered = Numbered1,
        Reward = Reward1,
        length(Numbered, NumPlaced),
        Dropped = []
    ;   Numbered = Numbered0,
        Reward = Reward0,
        NumPlaced = NumPlaced0,
        Dropped = Dropped0
    ).

% Best greedy layout on GridLen. The key score(NumPlaced, Reward) compared in
% standard term order ranks most-placed first, then highest reward.
arrange_greedy(Words, GridLen, Numbered, Reward, NumPlaced, Dropped) :-
    % Top-level search entry: one memo reset per request (core.pl
    % reset_search_memos/0, C1/C48 - this greedy path never reset before, so
    % its tables grew without bound in persistent processes and its inference
    % counts depended on call history). The seed words' constructions SHARE
    % the memos - do not reset per greedy_construct.
    reset_search_memos,
    arrange_weights(WCap, WTail),
    greedy_constructions(Words, GridLen, Constructions),
    findall(score(NP, R)-pd(Placed, DroppedAnswers),
            ( member(gc(Placed, DroppedEntries), Constructions),
              length(Placed, NP),
              layout_reward(WCap, WTail, Placed, R),
              maplist(entry_answer, DroppedEntries, DroppedAnswers) ),
            Results),
    Results = [_|_],
    sort(1, @>=, Results, [score(NumPlaced, Reward)-pd(BestPlaced, Dropped)|_]),
    assign_clue_numbers(BestPlaced, Numbered).

% Construct the best-effort layout, emit it, report placed/dropped on stderr.
% Fails only when nothing at all is placeable (AC-ARR-2).
arrange_best_effort_solve(Words, GridLen, SizeMode) :-
    check_unique_answers(Words),
    (   arrange_best_effort(Words, GridLen, Numbered, Reward, NP, Dropped)
    ->  % the dropped set rides the payload's diagnostics (INV-3, AC-ARR-2);
        % the stderr summary is routine -> --verbose only
        emit_arrange_diag(Numbered, Words, GridLen, SizeMode),
        length(Dropped, ND),
        verbose_report(
               "arrange: grid ~w, mode ~w, placed ~w, dropped ~w ~w, reward ~w~n",
               [GridLen, SizeMode, NP, ND, Dropped, Reward])
    ;   format(user_error, "arrange: nothing placeable on ~wx~w grid~n",
               [GridLen, GridLen]),
        fail
    ).


% --- emit framing (Phase 3) ------------------------------------------------
% fixed : exactly GridLen x GridLen (the canonical emit_json/3).
% max   : crop to the tight SQUARE enclosing the content (side = max(H,W)),
%         anchored at the bbox top-left. Square keeps the single-`gridLength`
%         output schema (rectangular grids are out of scope, design-spec §3).

%!  emit_arrange(+Numbered:list, +Words:list, +GridLen:integer,
%!               +SizeMode:oneof([fixed,max])) is det.
%
%   Emit one placed layout as the canonical JSON object on the current
%   output, framed by SizeMode (fixed: the N x N grid; max: the tight
%   enclosing-square crop). Plain emit: layout only, no diagnostics. This is
%   the variant fill's emit_fill(max) delegates to - fill has no
%   arrange-solver compromises to report, so its payload must not grow a
%   diagnostics.arrange sub-object.
emit_arrange(Numbered, Words, GridLen, SizeMode) :-
    arrange_layout_dict(Numbered, Words, GridLen, SizeMode, Payload),
    emit_payload(Payload).

% arrange's own emit: the layout dict plus the diagnostics property
% (json-output-spec §6.4) carrying the solver's quality caveats.
emit_arrange_diag(Numbered, Words, GridLen, SizeMode) :-
    arrange_diag_layout_dict(Numbered, Words, GridLen, SizeMode, Payload),
    emit_payload(Payload).

% The one emit body every payload writer shares (single layout, diag layout,
% candidates array): write the JSON value + newline on the current output
% (audit C45a; byte-identical to the three inlined copies it replaces).
emit_payload(Payload) :-
    current_output(Out),
    json_write_dict(Out, Payload),
    nl(Out).

arrange_diag_layout_dict(Numbered, Words, GridLen, SizeMode, Payload) :-
    arrange_layout_dict(Numbered, Words, GridLen, SizeMode, Layout),
    arrange_diag_dict(Numbered, Words, Diag),
    put_dict(diagnostics, Layout, _{arrange: Diag}, Payload).

% Build (without writing) the canonical layout dict for one placement, framed by
% SizeMode. Splitting dict-construction from writing lets --candidates emit an
% array of these (emit_candidates/4) while single emit writes exactly one.
%   fixed : the canonical N x N dict (identical to emit_json/3's payload).
%   max   : the tight enclosing-square crop dict.
arrange_layout_dict(Numbered, Words, GridLen, fixed,
                    _{gridLength: GridLen, grid: Rows, words: WordObjs}) :-
    build_grid_rows(Numbered, GridLen, Rows),
    build_words(Numbered, Words, GridLen, WordObjs).
arrange_layout_dict(Numbered, Words, GridLen, max, Dict) :-
    placed_bbox(Numbered, GridLen, bbox(MinR, MaxR, MinC, MaxC), _Area),
    H is MaxR - MinR + 1, W is MaxC - MinC + 1, S is max(H, W),
    cropped_layout_dict(Numbered, Words, GridLen, MinR, MinC, S, Dict).

% The S x S crop dict of a GridLen grid, origin at (MinR,MinC); same JSON shape
% as emit_json/3, reusing add_word_cells/3, cell_coord/3 and answer_meta_assoc/2.
cropped_layout_dict(PlacedWords, Words, GridLen, MinR, MinC, S,
                    _{gridLength: S, grid: Rows, words: WordObjs}) :-
    empty_assoc(A0),
    foldl(add_word_cells, PlacedWords, A0, CellMap),
    Smax is S - 1, numlist(0, Smax, Idxs),
    maplist(cropped_row(CellMap, GridLen, MinR, MinC, Idxs), Idxs, Rows),
    answer_meta_assoc(Words, MetaAssoc),
    maplist(cropped_word(MetaAssoc, GridLen, MinR, MinC), PlacedWords, WordObjs).

cropped_row(CellMap, GridLen, MinR, MinC, CIdxs, R, Row) :-
    maplist(cropped_cell(CellMap, GridLen, MinR, MinC, R), CIdxs, Row).

cropped_cell(CellMap, GridLen, MinR, MinC, R, C, Json) :-
    OrigR is MinR + R, OrigC is MinC + C,
    (   OrigR < GridLen, OrigC < GridLen,
        OrigCell is OrigR * GridLen + OrigC + 1,
        get_assoc(OrigCell, CellMap, cell(Letter, Ac, Dn, N))
    ->  Json = _{letter: Letter, number: N, across: Ac, down: Dn}
    ;   Json = null
    ).

cropped_word(MetaAssoc, GridLen, MinR, MinC, PW, WordObj) :-
    pw_answer(PW, Answer),
    pw_dir(PW, Dir),
    pw_num(PW, Num),
    pw_cells(PW, Cells),
    maplist(cropped_coord(GridLen, MinR, MinC), Cells, Coords),
    get_assoc(Answer, MetaAssoc, Meta),
    WordObj = _{number: Num, direction: Dir, answer: Answer,
                cells: Coords, meta: Meta}.

cropped_coord(GridLen, MinR, MinC, Cell, [R, C]) :-
    cell_coord(GridLen, Cell, [R0, C0]),
    R is R0 - MinR, C is C0 - MinC.

%!  arrange_solve(+Words:list, +GridLen:integer,
%!                +Drop:oneof([strict,best_effort]),
%!                +SizeMode:oneof([fixed,max])) is semidet.
%
%   The `arrange` CLI seam: solve Words on a GridLen x GridLen grid under
%   the Drop contract and emit the layout (with diagnostics) on stdout,
%   framed by SizeMode; success summaries go to stderr under --verbose. On
%   any non-placed outcome: report on stderr and FAIL with no stdout (the
%   json-output-spec §6.3 "no output / non-zero exit" contract). Throws
%   duplicate_answer(_) on a duplicate input answer.
%
%   Drop-contract dispatch (strict | best_effort) -> the matching solver. The
%   crosswordsmith CLI is the entry point; it calls arrange_solve/4 (and the
%   fragment/candidates/enumerate solvers) directly on a loaded Words list.
arrange_solve(Words, GridLen, strict, SizeMode) :-
    arrange_strict_solve(Words, GridLen, SizeMode).
arrange_solve(Words, GridLen, best_effort, SizeMode) :-
    arrange_best_effort_solve(Words, GridLen, SizeMode).

%!  arrange_outcome(+Words:list, +GridLen:integer,
%!                  +Drop:oneof([strict,best_effort]),
%!                  +SizeMode:oneof([fixed,max]), -Outcome) is det.
%
%   The browser/WASM envelope seam (wasm-sdk-strategy §3, DEC-7): same search
%   as arrange_solve/4 but EMITS NOTHING and NEVER FAILS — it returns a
%   tagged outcome carrying the diagnostics-bearing layout dict, so the
%   caller (crosswordsmith_browser) can wrap every result in a discriminated
%   envelope instead of collapsing the non-happy paths into a bare fail.
%   Tags:
%
%     placed(Dict)       strict search placed a full interlock
%     not_proven         the inference budget elapsed first (feasibility open)
%     infeasible(Bad)    strict search completed with no full placement; Bad =
%                        the genuinely-uncrossable answers ([] = interlock/size)
%     best_effort(Dict)  best-effort placement (drops ride
%                        Dict.diagnostics.arrange.dropped)
%     nothing_placeable  best-effort could not place a single word
%
%   Throws duplicate_answer(_) like the solve seams; Dict is built by
%   arrange_diag_layout_dict/5 (identical to the emitted payload, framed by
%   SizeMode) but never written, so the envelope nests it as a live dict
%   (DEC-8).
arrange_outcome(Words, GridLen, strict, SizeMode, Outcome) :-
    !,
    check_unique_answers(Words),
    arrange_best_layout(Words, GridLen, Numbered, _Reward, Outcome0),
    (   Outcome0 == placed
    ->  % once/1: arrange_layout_dict/5's fixed|max clauses leave a spurious
        % choicepoint (no arg-4 indexing); the dict is single-valued.
        once(arrange_diag_layout_dict(Numbered, Words, GridLen, SizeMode, Dict)),
        Outcome = placed(Dict)
    ;   Outcome0 == not_proven
    ->  Outcome = not_proven
    ;   unplaceable_words(Words, Bad),
        Outcome = infeasible(Bad)
    ).
arrange_outcome(Words, GridLen, best_effort, SizeMode, Outcome) :-
    !,
    check_unique_answers(Words),
    (   arrange_best_effort(Words, GridLen, Numbered, _Reward, _NP, _Dropped)
    ->  once(arrange_diag_layout_dict(Numbered, Words, GridLen, SizeMode, Dict)),
        Outcome = best_effort(Dict)
    ;   Outcome = nothing_placeable
    ).


% ===========================================================================
% Phase 5 - fragment-grid seeding (the anchor mechanism). design-spec §6.6.
%
% A fragment grid is the emit JSON made partial (words-only v1): presence =
% fixed. A thin hand-authorable [{answer,row,col,dir}] spelling (AC-FRAG-4)
% desugars to the same terms at the parse boundary below. The engine pins
% every fragment word at exactly its cells, then solves the unmatched
% remainder with the SAME construct path as the unseeded engine.
% This generalises the single seed: instead of seeding one word, we seed the
% whole fragment into (Placed, Grid) and shrink Words.
%
% Load-bearing properties:
%   AC-EMIT-2 emit -> re-ingest as fragment -> identical layout (an emitted
%             layout IS already a valid fragment).
%   AC-FRAG-3 pinned words sit at exactly their fragment positions.
% Everything here reuses core.pl's legality core (assign_word and the
% adjacency/merge/prev-cell checks it calls), geometry (cell_coord, word_cells,
% fits_on_grid) and the MRV-inc remainder search; nothing is re-derived.
% ===========================================================================

:- multifile prolog:error_message//1.

% --- fragment schema parsing (canonical + thin forms) ------------------------
% Canonical: the emit format made partial - a {gridLength, words:[{answer,
% direction, cells}...]} object. Thin (§6.6 convenience form, AC-FRAG-4): a
% top-level JSON LIST of {answer, row, col, dir} entries - hand-authorable, no
% gridLength; the caller's size frame provides N. The top-level JSON type is
% the form discriminator. Both forms converge on the same frag(Answer, Dir,
% Start, CellNums) terms HERE, at the parse boundary, so seed_from_fragment
% and everything downstream are form-agnostic. Validates shape only;
% reconciliation against --input and legality are seed_from_fragment's job.
% Throws shaped error/2 terms (rendered by the hooks at the foot of file).

% Dispatch on the decoded top level: dict = canonical, list = thin.
fragment_json(Json, _SizeCtx, GridLen, Frags) :-
    is_dict(Json), !,
    fragment_dict_words(Json, GridLen, Frags).
fragment_json(Json, SizeCtx, GridLen, Frags) :-
    is_list(Json), !,
    thin_size(SizeCtx, GridLen),
    maplist(fragment_thin_word(GridLen), Json, Frags).
fragment_json(_Json, _SizeCtx, _, _) :-
    throw(error(fragment_bad_toplevel, _)).

%!  fragment_doc(+Json, +SizeCtx, -GridLen:integer, -Frags:list) is det.
%
%   Parse an already-decoded canonical or thin fragment document into the
%   shared frag/4 representation. This is load_fragment/4 without filesystem
%   I/O, for in-memory consumers such as the browser/WASM fill adapter.
fragment_doc(Json, SizeCtx, GridLen, Frags) :-
    fragment_json(Json, SizeCtx, GridLen, Frags).

% The thin form carries no gridLength, so the consumer's size frame sets N:
% arrange passes its explicit --size/--max-size value, or `none` when neither
% is given - the default 15, the same frame a bare invocation resolves to
% (the CLI's resolve_size/2, design-spec §7.1); fill passes its grid's own
% side, so thin seeds desugar to cell numbers on exactly the grid they pin.
thin_size(none, 15) :- !.
thin_size(N, N).

fragment_dict_words(Dict, GridLen, Frags) :-
    (   is_dict(Dict), get_dict(gridLength, Dict, GridLen),
        integer(GridLen), GridLen > 0
    ->  true
    ;   throw(error(fragment_no_grid_length, _))
    ),
    (   get_dict(words, Dict, WordEntries), is_list(WordEntries)
    ->  true
    ;   throw(error(fragment_no_words_array, _))
    ),
    maplist(fragment_word(GridLen), WordEntries, Frags).

% One fragment word entry -> frag(Answer, Dir, Start, CellNums). Only
% answer/direction/cells are read; emit's `number`/`meta` are ignored (number
% is reassigned by clue numbering, meta rejoined from --input at emit time).
% Start is the 1-based cell number of cells[0]; CellNums is the full declared
% run as cell numbers (validated against the answer in seed_from_fragment).
fragment_word(GridLen, Entry, frag(Answer, Dir, Start, CellNums)) :-
    (   is_dict(Entry), get_dict(answer, Entry, RawAns), fragment_atom(RawAns, Answer)
    ->  true
    ;   throw(error(fragment_invalid_answer(Entry), _))
    ),
    (   get_dict(direction, Entry, RawDir), fragment_dir(RawDir, Dir)
    ->  true
    ;   throw(error(fragment_invalid_direction(Answer), _))
    ),
    (   get_dict(cells, Entry, RawCells), is_list(RawCells), RawCells = [_|_]
    ->  true
    ;   throw(error(fragment_no_cells(Answer), _))
    ),
    maplist(cell_pair_to_num(GridLen, Answer), RawCells, CellNums),
    CellNums = [Start|_].

% Normalise a JSON string-or-atom to an atom (independent of the double_quotes
% flag, which differs between consulted source and json_read_dict output).
fragment_atom(X, A) :- atom(X), !, A = X.
fragment_atom(X, A) :- string(X), !, atom_string(A, X).

fragment_dir(Raw, Dir) :- fragment_atom(Raw, A), fragment_dir_atom(A, Dir).
fragment_dir_atom(across, across).
fragment_dir_atom(down,   down).

% A [Row, Col] pair (0-based, on-grid) -> 1-based row-major cell number.
cell_pair_to_num(GridLen, Answer, Pair, Num) :-
    (   Pair = [R, C], integer(R), integer(C),
        R >= 0, R < GridLen, C >= 0, C < GridLen
    ->  Num is R * GridLen + C + 1
    ;   throw(error(fragment_invalid_cell(Answer, Pair), _))
    ).

% One thin entry {answer, row, col, dir} -> frag(Answer, Dir, Start, CellNums).
% row/col are the 0-based start cell; the run is GENERATED (word_cells/5, over
% the answer's separator-stripped footprint - the same footprint the pin path
% checks), not declared, so a thin entry cannot be internally inconsistent -
% it can only fall off the N-grid, rejected here with a precise error. Extra
% keys are ignored, like canonical's number/meta.
fragment_thin_word(GridLen, Entry, frag(Answer, Dir, Start, CellNums)) :-
    (   is_dict(Entry), get_dict(answer, Entry, RawAns), fragment_atom(RawAns, Answer)
    ->  true
    ;   throw(error(fragment_invalid_answer(Entry), _))
    ),
    (   get_dict(dir, Entry, RawDir), fragment_dir(RawDir, Dir)
    ->  true
    ;   throw(error(fragment_thin_invalid_dir(Answer), _))
    ),
    (   get_dict(row, Entry, Row), integer(Row), Row >= 0, Row < GridLen,
        get_dict(col, Entry, Col), integer(Col), Col >= 0, Col < GridLen
    ->  true
    ;   throw(error(fragment_thin_invalid_position(Answer, GridLen), _))
    ),
    Start is Row * GridLen + Col + 1,
    word_letters([Answer], _Letters, WLen),
    (   fits_on_grid(Dir, Start, WLen, GridLen)
    ->  word_cells(Start, Dir, WLen, GridLen, CellNums)
    ;   throw(error(fragment_thin_off_grid(Answer, Row, Col, Dir, GridLen), _))
    ).

%!  load_fragment(+File:atom, +SizeCtx, -GridLen:integer, -Frags:list) is det.
%
%   Read a fragment file (JSON) into its GridLen and frag(Answer, Dir,
%   Start, CellNums) terms. Accepts BOTH §6.6 forms: the canonical
%   emit-made-partial object (SizeCtx ignored; the declared gridLength is
%   returned) and the thin hand-authorable [{answer,row,col,dir}] list,
%   desugared on the SizeCtx frame - a positive integer (arrange's
%   --size/--max-size value; fill's own grid side) or `none` (default 15).
%   Validates shape only (throws the shaped fragment_* errors below);
%   reconciliation against --input and legality are seed_from_fragment's
%   job (fill reconciles by slot instead: apply_seeds).
load_fragment(File, SizeCtx, GridLen, Frags) :-
    setup_call_cleanup(open(File, read, S), json_read_dict(S, Json), close(S)),
    fragment_json(Json, SizeCtx, GridLen, Frags).

%!  reconcile_fragment_size(+FragGridLen:integer, +OptSize, -GridLen:integer) is det.
%
%   The fragment's gridLength sets N; an explicit --size (OptSize `none` when
%   not given) is redundant and an error if it disagrees (design-spec §6.6):
%   throws fragment_size_mismatch on a conflict. Decides on the two INPUTS
%   only, unifying GridLen after — so a (mis)bound GridLen fails cleanly
%   instead of turning an agreeing input pair into a bogus mismatch throw
%   (steadfastness, audit C18; the single-clause if-then-else also retires
%   the two commit cuts the census called A4/A5).
reconcile_fragment_size(FragGridLen, OptSize, GridLen) :-
    (   ( OptSize == none ; OptSize == FragGridLen )
    ->  GridLen = FragGridLen
    ;   throw(error(fragment_size_mismatch(FragGridLen, OptSize), _))
    ).


% --- seeding: pin the fragment, validate up front, shrink Words -------------
% Pin every fragment word into (Placed, Grid) via the legality core, returning
% the seeded state and the remaining (unpinned) input words. ALL validation
% happens here, before any search: AC-FRAG-1 (answer in --input), the declared
% cells being a legal straight run, and AC-FRAG-2 (the pin is legal against the
% already-pinned words). Any violation throws a shaped error.
seed_from_fragment(Frags, Words, GridLen, SeededPlaced, SeededGrid, Remaining) :-
    check_fragment_unique(Frags),
    sort_frags_by_start(Frags, Ordered),
    init_gs(GridLen, G0),
    foldl(pin_fragment_word(Words, GridLen), Ordered, []-G0, SeededPlaced-SeededGrid),
    fragment_answers(Ordered, Pinned),
    remaining_words(Words, Pinned, Remaining).

% Pin one fragment word. Order of checks is deliberate: input-membership first
% (the clearest authoring error), then declared-cells consistency, then the
% on-grid legality pin (whose failure is diagnosed by fragment_conflict/7).
pin_fragment_word(Words, GridLen, frag(Answer, Dir, Start, FragCellNums),
                  PlacedIn-GridIn, [PW|PlacedIn]-GridOut) :-
    (   reconcile_answer(Answer, Words, Entry)
    ->  true
    ;   throw(error(fragment_word_not_in_input(Answer), _))
    ),
    word_letters(Entry, Letters, WLen),
    (   expected_run(Start, Dir, WLen, GridLen, FragCellNums)
    ->  true
    ;   throw(error(fragment_cells_inconsistent(Answer), _))
    ),
    (   assign_word(Answer, Letters, WLen, Start, Dir, GridLen,
                    GridIn, PW, GridOut)
    ->  true
    ;   fragment_conflict(Answer, Letters, Start, Dir, WLen, GridLen, GridIn)
    ).

% The declared cells must be exactly the straight, on-grid run of the answer's
% length from Start in Dir - i.e. the fragment's geometry agrees with its own
% answer/direction. (For a fragment produced by emit this always holds.)
expected_run(Start, Dir, WLen, GridLen, FragCellNums) :-
    fits_on_grid(Dir, Start, WLen, GridLen),
    word_cells(Start, Dir, WLen, GridLen, Run),
    Run == FragCellNums.

% Diagnose (and throw on) an illegal pin. A clashing fixed letter is the common,
% precisely-reportable case; anything else (adjacency/merge/abutment) is reported
% generically. fragment_conflict/7 always throws. It receives the gs/2 bundle and
% reads the LETTER grid (a boundary-cell violation has no letter to report and
% falls through to the generic branch).
fragment_conflict(Answer, Letters, Start, Dir, WLen, GridLen, gs(Grid, _BGrid)) :-
    word_cells(Start, Dir, WLen, GridLen, Cells),
    (   clashing_cell(Cells, Letters, Grid, Cell, Existing, Wanted)
    ->  cell_coord(GridLen, Cell, RC),
        throw(error(fragment_letter_clash(Answer, RC, Existing, Wanted), _))
    ;   throw(error(fragment_illegal_pin(Answer), _))
    ).

% First cell whose grid letter is already fixed to something the word cannot
% supply (an overlap conflict). Cells and Letters are the parallel run.
clashing_cell([Cell|_], [L|_], Grid, Cell, Existing, L) :-
    arg(Cell, Grid, Existing),
    nonvar(Existing),               % a filled cell (an empty cell is an unbound var)
    Existing \== L,
    !.
clashing_cell([_|Cs], [_|Ls], Grid, Cell, Existing, Wanted) :-
    clashing_cell(Cs, Ls, Grid, Cell, Existing, Wanted).

% Reconcile a fragment answer to its --input entry (==-keyed on the answer).
reconcile_answer(Answer, Words, Entry) :-
    member(Entry, Words), Entry = [A|_], A == Answer, !.

fragment_answers(Frags, Answers) :-
    maplist(frag_answer, Frags, Answers).

frag_answer(frag(A, _, _, _), A).

% exclude/3, not findall: the surviving entries flow onward into search state,
% and exclude keeps the ORIGINAL (possibly non-ground [Answer, _{...}]) terms
% where findall handed the search copies (audit C27).
remaining_words(Words, Pinned, Remaining) :-
    exclude(entry_pinned(Pinned), Words, Remaining).

entry_pinned(Pinned, [A|_]) :- memberchk(A, Pinned).

% Stable order by start cell so pin order, error reporting and numbering are
% deterministic (an across+down sharing a start keep fragment order).
sort_frags_by_start(Frags, Ordered) :-
    map_list_to_pairs(frag_start, Frags, Pairs),
    keysort(Pairs, Sorted),
    pairs_values(Sorted, Ordered).
frag_start(frag(_, _, Start, _), Start).

% A fragment must not pin the same answer twice (silent double-place guard;
% mirrors check_unique_answers/1 for the input set).
check_fragment_unique(Frags) :-
    fragment_answers(Frags, As),
    msort(As, Sorted),
    % two equal neighbours = a double-pinned answer (same nextto/3 idiom as
    % core's check_unique_answers/1 — audit C41).
    (   nextto(D, D, Sorted)
    ->  throw(error(fragment_duplicate_answer(D), _))
    ;   true
    ).


% --- solving from the seed --------------------------------------------------
% Generalises the single-seed construct: start from the fragment-seeded
% (Placed, Grid) and place Remaining via the reused MRV-inc path (select_inc's
% non-empty-Placed clause fires immediately). One deterministic construction -
% the fragment fixes the canvas and anchors, so there is no corner/seed sweep.
construct_from_seed(Remaining, SeededPlaced, SeededGrid, GridLen, AllPlaced) :-
    assign_words_inc(Remaining, SeededPlaced, none, GridLen, _S, _D,
                     SeededGrid, _GOut, AllPlaced).

% Strict fragment solve: pin (validating up front), construct the remainder
% under a budget, rescore, number. Outcome: placed | not_proven | infeasible.
% seed_from_fragment runs OUTSIDE the budget so conflicts are reported before
% any search (the §6.6 "validate up front" contract).
arrange_fragment_strict(Words, Frags, GridLen, Numbered, Reward, Outcome) :-
    % Top-level search entry: one memo reset per request (core.pl
    % reset_search_memos/0, C1/C48 - this path reaches assign_words_inc
    % directly and never reset before).
    reset_search_memos,
    arrange_weights(WCap, WTail),
    seed_from_fragment(Frags, Words, GridLen, SeededPlaced, SeededGrid, Remaining),
    arrange_budget(Budget),
    construct_fragment_one(Remaining, SeededPlaced, SeededGrid, GridLen, Budget, Res),
    (   Res = ok(AllPlaced)
    ->  layout_reward(WCap, WTail, AllPlaced, Reward),
        assign_clue_numbers(AllPlaced, Numbered),
        Outcome = placed
    ;   Numbered = [], Reward = -1,
        ( Res == budget -> Outcome = not_proven ; Outcome = infeasible )
    ).

% First MRV-inc completion from the seed, under a budget. Always succeeds with a
% tag: ok(Placed) | budget | exhausted (mirrors arrange_best_layout/6).
construct_fragment_one(Remaining, SeededPlaced, SeededGrid, GridLen, Budget, Res) :-
    % No catch/3: see arrange_best_layout/6 - the budget is handled inside
    % call_with_inference_limit/3, and a thrown error is a real bug to surface.
    call_with_inference_limit(
        ( construct_from_seed(Remaining, SeededPlaced, SeededGrid, GridLen, P)
        ->  Found = P
        ;   Found = none ),
        Budget, Outcome),
    (   Outcome == inference_limit_exceeded -> Res = budget
    ;   Found == none                       -> Res = exhausted
    ;   Res = ok(Found)
    ).

% Best-effort fragment solve: pin, then place the remainder with the greedy
% constructor (which drops what it cannot place). greedy_loop/7 accepts a
% starting (Placed, Grid), and only ever drops from Remaining - the pins are
% never dropped (AC-FRAG-3 holds under drop too).
arrange_fragment_best_effort(Words, Frags, GridLen, Numbered, Reward, NumPlaced, Dropped) :-
    % Top-level search entry: one memo reset per request (core.pl
    % reset_search_memos/0, C1/C48).
    reset_search_memos,
    arrange_weights(WCap, WTail),
    seed_from_fragment(Frags, Words, GridLen, SeededPlaced, SeededGrid, Remaining),
    greedy_loop(Remaining, SeededPlaced, GridLen, fixed, SeededGrid,
                FinalPlaced, DroppedEntries),
    layout_reward(WCap, WTail, FinalPlaced, Reward),
    length(FinalPlaced, NumPlaced),
    maplist(entry_answer, DroppedEntries, Dropped),
    assign_clue_numbers(FinalPlaced, Numbered).


% --- fragment solve entry points (emit + report) ---------------------------

%!  arrange_fragment_solve(+Words:list, +Frags:list, +GridLen:integer,
%!                         +Drop:oneof([strict,best_effort]),
%!                         +SizeMode:oneof([fixed,max])) is semidet.
%
%   The fragment-seeded `arrange` CLI seam: pin every fragment word of Frags
%   (load_fragment/4) at exactly its cells, solve the remaining Words around
%   the seed under the Drop contract, and emit/report exactly as
%   arrange_solve/4 does - emit on stdout, report on stderr; on any
%   non-placed outcome report and FAIL with no stdout layout. Throws
%   duplicate_answer(_) and the shaped fragment_* validation errors
%   (AC-FRAG-1/2: answer not in --input, inconsistent cells, illegal pin).
arrange_fragment_solve(Words, Frags, GridLen, strict, SizeMode) :-
    check_unique_answers(Words),
    arrange_fragment_strict(Words, Frags, GridLen, Numbered, Reward, Outcome),
    (   Outcome == placed
    ->  emit_arrange_diag(Numbered, Words, GridLen, SizeMode),
        length(Numbered, NP),
        cap_status_note(Numbered, Note),
        verbose_report(
               "arrange: fragment-seeded, grid ~w, mode ~w, placed ~w, reward ~w~w~n",
               [GridLen, SizeMode, NP, Reward, Note])
    ;   arrange_fragment_report_failure(Outcome, Words, GridLen),
        fail
    ).
arrange_fragment_solve(Words, Frags, GridLen, best_effort, SizeMode) :-
    check_unique_answers(Words),
    (   arrange_fragment_best_effort(Words, Frags, GridLen, Numbered, Reward, NP, Dropped)
    ->  % same contract as arrange_best_effort_solve: drops ride the payload's
        % diagnostics, the stderr summary is --verbose only
        emit_arrange_diag(Numbered, Words, GridLen, SizeMode),
        length(Dropped, ND),
        verbose_report(
               "arrange: fragment-seeded, grid ~w, mode ~w, placed ~w, dropped ~w ~w, reward ~w~n",
               [GridLen, SizeMode, NP, ND, Dropped, Reward])
    ;   format(user_error,
               "arrange: nothing placeable around the fragment on ~wx~w grid~n",
               [GridLen, GridLen]),
        fail
    ).

arrange_fragment_report_failure(not_proven, _Words, GridLen) :-
    format(user_error,
           "arrange: fragment search not proven within budget on ~wx~w grid \c
(search did not complete; feasibility unresolved)~n",
           [GridLen, GridLen]).
arrange_fragment_report_failure(infeasible, Words, GridLen) :-
    (   unplaceable_words(Words, Bad), Bad = [_|_]
    ->  format(user_error,
               "arrange: cannot place all words around the fragment on ~wx~w grid; \c
words with no possible crossing: ~w~n",
               [GridLen, GridLen, Bad])
    ;   format(user_error,
               "arrange: no complete placement around the fragment on ~wx~w grid \c
(remaining words cannot all interlock with the pinned seed)~n",
               [GridLen, GridLen])
    ).


% --- fragment error messages ------------------------------------------------
prolog:error_message(fragment_no_grid_length) -->
    [ 'fragment: expected a JSON object with a positive integer "gridLength"' ].
prolog:error_message(fragment_no_words_array) -->
    [ 'fragment: expected a "words" array' ].
prolog:error_message(fragment_invalid_answer(Entry)) -->
    [ 'fragment: every word needs a string "answer" (offending entry: ~q)'-[Entry] ].
prolog:error_message(fragment_invalid_direction(Answer)) -->
    [ 'fragment: word ~q needs a "direction" of "across" or "down"'-[Answer] ].
prolog:error_message(fragment_no_cells(Answer)) -->
    [ 'fragment: word ~q needs a non-empty "cells" array'-[Answer] ].
prolog:error_message(fragment_invalid_cell(Answer, Pair)) -->
    [ 'fragment: word ~q has an invalid cell ~q (need [row,col] within the grid)'-[Answer, Pair] ].
prolog:error_message(fragment_duplicate_answer(Answer)) -->
    [ 'fragment: answer ~q appears more than once; a fragment pins each answer at most once'-[Answer] ].
prolog:error_message(fragment_word_not_in_input(Answer)) -->
    [ 'fragment: word ~q is not one of the --input answers (a fragment word must come from the input set)'-[Answer] ].
prolog:error_message(fragment_cells_inconsistent(Answer)) -->
    [ 'fragment: the cells of word ~q are not a straight on-grid run matching its direction and length'-[Answer] ].
prolog:error_message(fragment_letter_clash(Answer, RC, Existing, Wanted)) -->
    [ 'fragment: word ~q conflicts at cell ~w - already-pinned letter ~w but this word needs ~w'-[Answer, RC, Existing, Wanted] ].
prolog:error_message(fragment_illegal_pin(Answer)) -->
    [ 'fragment: word ~q cannot be legally pinned (it abuts or merges with another pinned word)'-[Answer] ].
prolog:error_message(fragment_size_mismatch(FragGridLen, OptSize)) -->
    [ 'fragment: gridLength ~w disagrees with the requested --size ~w'-[FragGridLen, OptSize] ].
prolog:error_message(fragment_bad_toplevel) -->
    [ 'fragment: expected a canonical fragment object ({gridLength, words}) or a thin list of {answer, row, col, dir} entries' ].
prolog:error_message(fragment_thin_invalid_dir(Answer)) -->
    [ 'fragment: thin entry ~q needs a "dir" of "across" or "down"'-[Answer] ].
prolog:error_message(fragment_thin_invalid_position(Answer, GridLen)) -->
    [ 'fragment: thin entry ~q needs 0-based integer "row" and "col" within the ~wx~w grid'-[Answer, GridLen, GridLen] ].
prolog:error_message(fragment_thin_off_grid(Answer, Row, Col, Dir, GridLen)) -->
    [ 'fragment: thin entry ~q does not fit on the ~wx~w grid from [~w,~w] going ~w'-[Answer, GridLen, GridLen, Row, Col, Dir] ].


% ===========================================================================
% Phase 6 - candidates (diverse alternative layouts). design-spec §7.4, AC-ARR-7.
%
% Default output is a single deterministic best. `--candidates K` opts into up
% to K *meaningfully distinct* layouts. Distinctness comes from CONSTRUCTOR
% BREADTH (the greedy constructor over seed words and their transposes) + GREEDY DIVERSITY:
% rank the pool best-first, take the best, then each next-best whose
% placement-distance >= tau from ALL already-picked. This is why candidates ride
% the greedy path, not a single deterministic search's near-duplicate leaves.
%
% Placement distance is TRANSLATION-INVARIANT: each word's position is taken
% relative to its layout's bounding-box origin, so two layouts that differ only
% by a global shift count as the same candidate (the same crossword), matching
% AC-ARR-7's "meaningfully distinct". Distance = fraction of answers whose
% (rel-row, rel-col, direction) differs; integer-compared (no floats) for
% deterministic output (INV-2).
% ===========================================================================

% tau = 0.30 placement-distance threshold, as integer percent (OD-9: tunable /
% to be calibrated against the fixtures alongside epsilon/target).
candidate_tau_pct(30).

% The candidate pool: every greedy construction and its transpose, ranked
% best-first by score(NumPlaced, Reward) in standard term order. Under --strict
% only full placements are eligible. Each entry is tagged with its
% translation-invariant placement assoc (answer -> RelRow-RelCol-Dir).
arrange_candidate_pool(Words, GridLen, DropContract, Pool) :-
    arrange_weights(WCap, WTail),
    length(Words, Total),
    greedy_constructions(Words, GridLen, Constructions),
    findall(score(NP, R)-Placed,
            ( member(gc(Placed, _Dropped), Constructions),
              length(Placed, NP),
              ( DropContract == strict -> NP =:= Total ; true ),
              layout_reward(WCap, WTail, Placed, R) ),
            Raw),
    sort(1, @>=, Raw, Sorted),                 % best-first; stable for ties
    pairs_values(Sorted, Placeds),
    maplist(tag_with_assoc(GridLen), Placeds, Pool).

tag_with_assoc(GridLen, Placed, c(Placed, Assoc)) :-
    placement_assoc(Placed, GridLen, Assoc).

% answer -> (RelRow - RelCol - Dir), positions relative to the layout's bbox
% origin (translation-invariant). Answers are unique within a layout.
placement_assoc(Placed, GridLen, Assoc) :-
    placed_bbox(Placed, GridLen, bbox(MinR, _MaxR, MinC, _MaxC), _Area),
    findall(A-(RR-RC-D),
            ( member(PW, Placed),
              pw_answer(PW, A), pw_start(PW, S), pw_dir(PW, D),
              cell_coord(GridLen, S, [SR, SC]),
              RR is SR - MinR, RC is SC - MinC ),
            Pairs),
    list_to_assoc(Pairs, Assoc).

% Greedy diversity selection: best-first, keep each layout that is >= tau from
% every already-kept one, until K kept or the pool is exhausted. Need counts
% DOWN the picks still wanted (Need = K - |Acc| invariantly, so Need =< 0 is
% exactly the old length(Acc) >= K stop) — the standard countdown accumulator
% instead of an O(K) length/2 per pool element (audit C29).
pick_diverse(Pool, TauPct, Total, K, Picked) :-
    pick_diverse_(Pool, TauPct, Total, K, [], Rev),
    reverse(Rev, Picked).

pick_diverse_([], _TauPct, _Total, _Need, Acc, Acc).
pick_diverse_([c(P, A)|Cs], TauPct, Total, Need, Acc, Out) :-
    (   Need =< 0
    ->  Out = Acc
    ;   Acc == []
    ->  Need1 is Need - 1,                                         % best: always kept
        pick_diverse_(Cs, TauPct, Total, Need1, [c(P, A)], Out)
    ;   far_from_all(A, Acc, TauPct, Total)
    ->  Need1 is Need - 1,
        pick_diverse_(Cs, TauPct, Total, Need1, [c(P, A)|Acc], Out)
    ;   pick_diverse_(Cs, TauPct, Total, Need, Acc, Out)
    ).

far_from_all(Assoc, Acc, TauPct, Total) :-
    forall(member(c(_, A2), Acc),
           ( pos_diff_count(Assoc, A2, Diff), Diff * 100 >= TauPct * Total )).

% Number of answers placed differently between two layouts (present-vs-absent or
% a differing relative position/direction both count as a difference).
pos_diff_count(A1, A2, Diff) :-
    assoc_to_keys(A1, K1), assoc_to_keys(A2, K2),
    ord_union(K1, K2, Keys),
    aggregate_all(count, ( member(K, Keys), \+ same_pos(K, A1, A2) ), Diff).

same_pos(K, A1, A2) :- get_assoc(K, A1, P), get_assoc(K, A2, P).

% Up to K diverse numbered layouts for the word set. Returned =< K; fewer only
% when fewer >= tau-distinct layouts exist (reported by the solve wrapper).
arrange_candidates(Words, GridLen, DropContract, K, Numbered, Returned) :-
    % Top-level search entry: one memo reset per request (core.pl
    % reset_search_memos/0, C1/C48). The pool's K greedy constructions
    % SHARE the memos - the reset lives here, never inside the pool sweep.
    reset_search_memos,
    arrange_candidate_pool(Words, GridLen, DropContract, Pool),
    Pool = [_|_],
    length(Words, Total),
    candidate_tau_pct(TauPct),
    pick_diverse(Pool, TauPct, Total, K, Picked),
    % a 1:1 map (assign_clue_numbers/2 is det, choicepoint-free — its PlDoc
    % header locks that), so maplist states it directly (audit C27)
    maplist(numbered_candidate, Picked, Numbered),
    length(Numbered, Returned).

numbered_candidate(c(P, _), N) :- assign_clue_numbers(P, N).

% Emit the candidates as a JSON ARRAY of canonical layout dicts (each element is
% itself a valid fragment for re-ingestion). Single-layout emit stays a bare
% object; the array shape is what `--candidates` opts into.
emit_candidates(NumberedLayouts, Words, GridLen, SizeMode) :-
    maplist(candidate_dict(Words, GridLen, SizeMode), NumberedLayouts, Dicts),
    emit_payload(Dicts).
% Each candidate carries its own diagnostics: quality caveats are per-layout
% (rewards differ; under a drops contract the dropped sets can too).
candidate_dict(Words, GridLen, SizeMode, Numbered, Dict) :-
    arrange_diag_layout_dict(Numbered, Words, GridLen, SizeMode, Dict).

%!  arrange_candidates_solve(+Words:list, +GridLen:integer,
%!                           +DropContract:oneof([strict,best_effort]),
%!                           +SizeMode:oneof([fixed,max]), +K:integer) is semidet.
%
%   The `--candidates K` CLI seam: solve + emit up to K meaningfully distinct
%   layouts as a JSON ARRAY on stdout (each element a valid fragment for
%   re-ingestion), report requested/returned/tau on stderr (INV-3: a short
%   return is reported, never silent; the got-what-you-asked-for summary is
%   --verbose only). FAILS (no stdout) if nothing is placeable. Throws
%   duplicate_answer(_) on a duplicate input answer.
arrange_candidates_solve(Words, GridLen, DropContract, SizeMode, K) :-
    check_unique_answers(Words),
    (   arrange_candidates(Words, GridLen, DropContract, K, Layouts, Returned),
        Returned > 0
    ->  emit_candidates(Layouts, Words, GridLen, SizeMode),
        candidate_tau_pct(TauPct),
        % fewer-than-K is a reportable compromise (AC-ARR-7): unconditional;
        % the got-what-you-asked-for summary is routine -> --verbose only
        (   Returned < K
        ->  format(user_error,
                   "arrange: ~w candidate(s) requested, ~w returned (tau ~w%); \c
fewer >=tau-distinct layouts exist~n",
                   [K, Returned, TauPct])
        ;   verbose_report(
                   "arrange: ~w candidate(s) requested, ~w returned (tau ~w%)~n",
                   [K, Returned, TauPct])
        )
    ;   format(user_error, "arrange: no candidate layout on ~wx~w grid~n",
               [GridLen, GridLen]),
        fail
    ).


% --- enumerate (count all feasible full placements) ------------------------
% The `--enumerate` engine seam (design-spec §7.1, AC-ARR-8): the number of
% different ways to place every word on the N x N grid. all_layouts/3 gives
% each layout once with the first word across. Each also has a transpose, and
% each of those can be slid to every offset that keeps it on the grid.
arrange_enumerate([], _GridLen, 1).
arrange_enumerate(Words, GridLen, Num) :-
    Words = [_|_],
    reset_search_memos,
    aggregate_all(sum(Count),
                  ( all_layouts(Words, GridLen, Placed),
                    placement_count(Placed, GridLen, Count) ),
                  Num).

placement_count(Placed, GridLen, Count) :-
    placed_bbox(Placed, GridLen, bbox(MinR, MaxR, MinC, MaxC), _Area),
    Count is 2 * (GridLen - (MaxR - MinR)) * (GridLen - (MaxC - MinC)).

%!  arrange_enumerate_solve(+Words:list, +GridLen:integer) is det.
%
%   The `--enumerate` CLI seam: print on stdout, as a bare integer, the number
%   of different full placements of Words on the GridLen x GridLen grid (which
%   word is in which cells, in which direction). Throws duplicate_answer(_) on
%   a duplicate input answer.
arrange_enumerate_solve(Words, GridLen) :-
    check_unique_answers(Words),
    arrange_enumerate(Words, GridLen, Num),
    current_output(Out),
    writeln(Out, Num).


% ---------------------------------------------------------------------------
% The greedy density constructor (moved here from metrics.pl in Phase 3 of the
% source-structure migration - arrange is its only consumer, and its project
% dependencies are core's search primitives, not the metrics).
%
% arrange's best-effort and candidates path: greedily place the
% highest-(new-crossings, then lowest-bbox-growth) legal placement each step,
% dropping words that cannot be placed. One pass, no backtracking, cut-free.
% ---------------------------------------------------------------------------

% --- seed selection (greedy restart diversity) ----------------------------

% Seed candidates: the K longest words (restart diversity to escape greedy
% local optima). K shrinks as the set grows, so the total work stays bounded
% (and deterministic).
seed_candidates(Words, Seeds) :-
    length(Words, N),
    K is max(2, min(10, 160 // max(1, N))),
    words_longest_first(Words, ByLenDesc),
    first_n(K, ByLenDesc, Seeds).

% sort(1, @>=) on the positive lengths — the file's own stable-descending
% idiom (best_move, arrange_candidate_pool) — instead of negating keys for an
% ascending keysort; both are stable, ties keep input order (audit C30).
words_longest_first(Words, ByLenDesc) :-
    map_list_to_pairs(answer_len, Words, Pairs),
    sort(1, @>=, Pairs, Sorted),
    pairs_values(Sorted, ByLenDesc).

answer_len(Entry, WLen) :- word_letters(Entry, _, WLen).

% One greedy layout from each seed word, followed by their transposes. A seed
% longer than the grid contributes neither. Dropped entries remain copies of
% the original input terms; they are never rebuilt from answer atoms.
greedy_constructions(Words, GridLen, Constructions) :-
    seed_candidates(Words, Seeds),
    findall(gc(Placed, Dropped),
            ( member(Seed, Seeds),
              greedy_construct(Words, GridLen, Seed, Placed, Dropped) ),
            Direct),
    maplist(transpose_construction(GridLen), Direct, Transposed),
    append(Direct, Transposed, Constructions).

transpose_construction(GridLen, gc(Placed, Dropped),
                       gc(Transposed, TransposedDropped)) :-
    transpose_placed(Placed, GridLen, Transposed),
    copy_term(Dropped, TransposedDropped).

transpose_placed([], _GridLen, []).
transpose_placed([pw(A,L,Cells,Dir,Len,Start,End,_)|Placed], GridLen,
                 [pw(A,L,TCells,TDir,Len,TStart,TEnd,_)|Transposed]) :-
    maplist(transpose_cell(GridLen), Cells, TCells),
    transpose_dir(Dir, TDir),
    transpose_cell(GridLen, Start, TStart),
    transpose_cell(GridLen, End, TEnd),
    transpose_placed(Placed, GridLen, Transposed).

transpose_cell(GridLen, Cell, Transposed) :-
    Row is (Cell - 1) // GridLen,
    Col is (Cell - 1) mod GridLen,
    Transposed is Col * GridLen + Row + 1.

transpose_dir(across, down).
transpose_dir(down, across).

% --- greedy construction from one seed word --------------------------------

% Built on layout_search.pl's floating canvas (side W), like the strict search,
% then moved to the top-left of the grid. Fails if Seed is longer than GridLen.
greedy_construct(Words, GridLen, Seed, Placed, Dropped) :-
    remove_x(Seed, Words, Rest),
    floating_seed(Seed, GridLen, W, GS, SeedPW, _Win),
    greedy_loop(Rest, [SeedPW], W, floating(GridLen), GS, Floating, Dropped),
    layout_on_grid(Floating, W, GridLen, Placed).

% Place the globally best-scoring placeable word, repeat; drop the rest. The
% construction is cut-free: instead of an `( Best -> place ; stop )` if-then-else,
% the next move (or `none`) is reified as a term and dispatched on the mutually
% exclusive clause heads of best_move/5 ([] vs [_|_]). No !, ->, or \+ here or in
% word_best_placement below; only findall/sort/arithmetic and the winner's one
% assign_word remain. (This replaced an equivalent cut-based version; it is
% identical-output and faster - see docs/cryptic-layout-spec.md v1b.1.)
%
% Frame says which cells may be used (layout_search.pl frame_window/4):
% `fixed` around a fragment, floating(N) otherwise.
greedy_loop(Remaining, Placed, GridLen, Frame, Grid, FinalPlaced, Dropped) :-
    next_move(Remaining, Placed, GridLen, Frame, Grid, Move),
    apply_move(Move, Remaining, Placed, GridLen, Frame, FinalPlaced, Dropped).

apply_move(none, Remaining, Placed, _GridLen, _Frame, Placed, Remaining).
apply_move(move(Answer, NewPW, NewGrid), Remaining, Placed, GridLen, Frame,
           FinalPlaced, Dropped) :-
    % Answer is the winner's ground answer ATOM (atoms survive next_move's
    % findall copy identically); the full entry in Remaining can be non-ground
    % (a .pl fixture's [Answer, _{...}] has an unbound dict tag), so an
    % ==-keyed remove_x on a copied Entry would drop nothing and greedy_loop
    % would re-offer the just-placed word forever. Key the removal on the
    % answer atom instead (answers are unique, check_unique_answers/1);
    % selectchk keeps the original, uncopied tail. (Same term-copy footgun the
    % MRV path avoids via map_list_to_pairs - see core.pl select_inc.)
    selectchk([Answer|_], Remaining, Remaining1),
    greedy_loop(Remaining1, [NewPW|Placed], GridLen, Frame, NewGrid,
                FinalPlaced, Dropped).

% The best placeable word as move(Answer,PW,Grid), or `none` when nothing fits.
% Among remaining words with a legal placement, the one whose best placement
% scores highest (most new crossings, then least bbox growth). The [] vs [_|_]
% dispatch in best_move/5 is what lets greedy_loop avoid an if-then-else.
%
% The findall collects only a lightweight GROUND descriptor per word
% (Score-best(Answer,Letters,WLen,Start,Dir)) - legality inside
% word_best_placement is the pure probe check_word_fits/5, so no mutated grid
% is materialized or snapshotted per candidate; assign_word/9 runs ONCE, for
% the winner, in best_move. (This replaced a version whose findall templates
% snapshotted the whole gs/2 bundle - 2 x N^2 args - per legal placement AND
% per word; identical output, the probe/assign accept sets and the
% first-tie-wins selection are unchanged.) The max_key_first/3 fold compares
% KEYS only and keeps the incumbent on ties, so the winner is the
% FIRST-generated candidate with the maximal score, exactly as before.
next_move(Remaining, Placed, GridLen, Frame, Grid, Move) :-
    placed_bbox(Placed, GridLen, BBox, _),
    frame_window(Frame, GridLen, BBox, Win),
    findall(Score-Best,
            ( member(Entry, Remaining),
              word_best_placement(Entry, Placed, GridLen, Win, Grid, BBox,
                                  Score, Best) ),
            Cands),
    best_move(Cands, Placed, GridLen, Grid, Move).

% The running maximum by key, in one pass. The comparison MUST be the strict
% @>: on a key tie the incumbent (earlier-generated) candidate wins, exactly
% the head of the stable sort(1, @>=, L, [Best|_]) this replaced (audit C28;
% probe: fold == sort-head over exhaustive tie-heavy lists). NB max_member/2
% would be wrong here - on key ties standard order falls through to comparing
% the payloads, breaking first-tie-wins.
max_key_first(K-V, K0-V0, Best) :-
    (   K @> K0
    ->  Best = K-V
    ;   Best = K0-V0
    ).

best_move([], _Placed, _GridLen, _Grid, none).
best_move([C|Cs], _Placed, GridLen, Grid, move(Answer, PW, G1)) :-
    foldl(max_key_first, Cs, C, _-best(Answer, Letters, WLen, Start, Dir)),
    % Realize the winning placement. check_word_fits/5 accepted exactly this
    % (Letters, Start, Dir) against exactly this Grid - the probe binds
    % nothing, so the grid is untouched since - and it accepts iff
    % assign_word/9 accepts (core.pl check_word_fits doc), so this call
    % cannot fail. G1 is Grid itself, mutated in place (letter cells bound,
    % boundary cells marked, undone by the trail on backtracking), not a copy.
    assign_word(Answer, Letters, WLen, Start, Dir, GridLen, Grid, PW, G1).

% Best legal placement of one word on the current grid, as the lightweight
% ground descriptor best(Answer,Letters,WLen,Start,Dir) - cut-free: legality
% (the pure probe check_word_fits/5, which binds no cell) is folded INTO the
% findall generator so only legal placements are collected (keyed by the
% density score), and the max_key_first/3 fold picks the best - no
% first-solution `!` (see spec v1b.1).
%
% This used to run assign_word/9 per legal candidate and let findall snapshot
% the mutated gs/2 bundle (2 x N^2 args) per placement - the largest copy-term
% cost in the codebase. check_word_fits/5 answers "would assign_word accept
% this candidate?" with NO side effects and the SAME accept/reject set
% (core.pl:731-749), so the collected Key list - and therefore the stable-sort
% winner - is unchanged, while nothing grid-sized is copied. The winner's
% assign_word runs once, in best_move above.
%
% Check legality before scoring: most crossing descriptors are rejected, so
% computing their full density key is wasted work. check_word_fits/5 rejects
% Start < 1 before any arg/3 read and binds no grid cell; placement_key/8 is
% likewise pure. The surviving keyed descriptor stream and first-tie-wins
% order are therefore unchanged.
word_best_placement(Entry, Placed, GridLen, Win, Grid, BBox, Score, Best) :-
    word_letters(Entry, Letters, WLen),
    Entry = [Answer|_],
    % Grid is the gs/2 bundle; the scorer reads letters only, so it gets the
    % letter grid, while the legality probe reads both grids of the bundle.
    Grid = gs(LGrid, _BGrid),
    findall(Key-(Start-Dir),
            ( crossing_placement(Letters, WLen, Placed, GridLen, Win, Start, Dir),
              check_word_fits(Letters, Start, Dir, GridLen, Grid),
              placement_key(Letters, Start, Dir, WLen, GridLen, LGrid, BBox, Key) ),
            Keyed),
    Keyed = [K0|Ks],
    foldl(max_key_first, Ks, K0, Score-(BestStart-BestDir)),
    Best = best(Answer, Letters, WLen, BestStart, BestDir).

% Density score for a candidate placement: crossings dominate, bbox-growth
% breaks ties (smaller is better).
placement_key(Letters, Start, Dir, WLen, GridLen, Grid, BBox, Key) :-
    crossing_count(Letters, Start, Dir, GridLen, Grid, Crossings),
    word_cells(Start, Dir, WLen, GridLen, Cells),
    bbox_growth(BBox, Cells, GridLen, Growth),
    crossing_weight(W),
    Key is Crossings * W - Growth.

% The crossings weight: larger than any plausible bbox area, so one extra
% crossing always outranks any bbox saving. Named after the file's own
% candidate_tau_pct/1 tunable pattern (audit C45b).
crossing_weight(10000).

% Bounding-box growth a candidate placement would cause (0 when it stays
% inside the current bbox). cell_rc/4 stays in metrics.pl (lint uses it too).
bbox_growth(bbox(MinR, MaxR, MinC, MaxC), NewCells, GridLen, Growth) :-
    OldArea is (MaxR - MinR + 1) * (MaxC - MinC + 1),
    foldl(extend_cell(GridLen), NewCells, b(MinR, MaxR, MinC, MaxC), b(R0, R1, C0, C1)),
    NewArea is (R1 - R0 + 1) * (C1 - C0 + 1),
    Growth is NewArea - OldArea.

extend_cell(GridLen, Cell, b(MinR, MaxR, MinC, MaxC), b(MinR2, MaxR2, MinC2, MaxC2)) :-
    cell_rc(Cell, GridLen, R, C),
    MinR2 is min(MinR, R), MaxR2 is max(MaxR, R),
    MinC2 is min(MinC, C), MaxC2 is max(MaxC, C).
