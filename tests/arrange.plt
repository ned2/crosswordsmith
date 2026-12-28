% tests/arrange.plt - plunit test suite for arrange.pl (Flavour-A engine).
%
% Assumes the project is loaded (via load.pl) by the runner
% (tests/run_tests.pl) before this file. arrange's white-box helpers are not
% exported — they are reached as crosswordsmith_arrange:Pred(...) (migration
% plan, Resolved Decision 3). Run via:
%
%     ./run_tests.sh        (or)        make test
%
% Covers Phase 1 (the layout_reward oracle), Phase 1.5's keeper scoring
% helpers, and Phase 2-3 (strict construct + rescore + emit, size framing,
% the 3-outcome strict contract, and emit determinism). The byte-exact emit
% regression lives in the golden files (tests/golden/arrange_*.json).

:- use_module(library(plunit)).
:- use_module(library(json)).
% lists/apply: test-body helpers; explicit so the suite also runs under
% autoload(false) (P11/C5).
:- use_module(library(lists)).
:- use_module(library(apply)).
:- use_module(library(yall)).    % test-body lambdas
:- use_module(library(debug)).   % assertion/1

arrange_bundled(Words) :- load_clues('fixtures/bundled_17_clues.pl', Words).
arrange_toc(Words)     :- load_clues('fixtures/toc_demo.pl', Words).
arrange_nav(Words)     :-
    maplist([A,[A]]>>true,
            ['ABOUT', 'CREATIONS', 'PUBLICATIONS', 'BLOG', 'CROSSWORD', 'GITHUB'], Words).
ladder_08w(Words)      :- load_clues('fixtures/ladder_09x09_08w.pl', Words).
ladder_16w(Words)      :- load_clues('fixtures/ladder_09x09_16w.pl', Words).

% statistics(inferences) delta around a deterministically-succeeding goal
% (once/1-pinned so measuring can never leave the goal's choicepoint behind).
arrange_inf_delta(Goal, Delta) :-
    statistics(inferences, I0),
    once(Goal),
    statistics(inferences, I1),
    Delta is I1 - I0.

% One greedy / one strict solve on the bundled fixture with FRESH output
% variables per call, measured (the C1 history-independence lock's probes).
greedy_inf(Words, Delta) :-
    arrange_inf_delta(
        crosswordsmith_arrange:arrange_best_effort(Words, 17, _, _, _, _),
        Delta).
strict_inf(Words, Delta) :-
    arrange_inf_delta(
        crosswordsmith_arrange:arrange_best_layout(Words, 17, _, _, _),
        Delta).


:- begin_tests(arrange).

% --- Phase 1: scoring oracle -------------------------------------------------

% check_target is ceil(L/2): the per-word checking cap.
test(check_target_odd)  :- crosswordsmith_arrange:check_target(5, 3).
test(check_target_even) :- crosswordsmith_arrange:check_target(4, 2).
test(check_target_one)  :- crosswordsmith_arrange:check_target(1, 1).
test(check_target_two)  :- crosswordsmith_arrange:check_target(2, 1).

% R8 (revamp audit): --check-target N (check_target_override/1) lowers the
% per-word target to min(ceil(L/2), N); N above ceil(L/2) is a no-op (only lowers).
% (The override is installed via the exported set_check_target/1 - the only
% sanctioned writer of the module-private dynamic; -1 clears it.)
test(check_target_override_lowers, [true(T =:= 2)]) :-
    setup_call_cleanup(set_check_target(2),
                       crosswordsmith_arrange:check_target(9, T),                 % min(ceil(9/2)=5, 2) = 2
                       set_check_target(-1)).
test(check_target_override_only_lowers, [true(T =:= 3)]) :-
    setup_call_cleanup(set_check_target(10),
                       crosswordsmith_arrange:check_target(6, T),                 % min(ceil(6/2)=3, 10) = 3
                       set_check_target(-1)).
% End to end: toc_demo's cap is inert by default (cap_binding_count 0); with
% the target lowered to 1, every interlocking placed word reaches it.
test(check_target_makes_cap_bind) :-
    arrange_toc(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 25, Numbered0, _R0, placed),
    crosswordsmith_arrange:cap_binding_count(Numbered0, CB0), CB0 =:= 0,
    setup_call_cleanup(set_check_target(1),
                       ( crosswordsmith_arrange:arrange_best_layout(Words, 25, Numbered1, _R1, placed),
                         crosswordsmith_arrange:cap_binding_count(Numbered1, CB1) ),
                       set_check_target(-1)),
    CB1 > 0.

% The carried reward equals the from-scratch oracle on the final (numbered)
% layout (AC-ARR-9): numbering adds only `num`, so layout_reward is unchanged.
test(layout_reward_matches_after_numbering) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, R, Outcome),
    Outcome == placed,
    crosswordsmith_arrange:layout_reward(5, 1, Numbered, R2),
    R =:= R2.

% Regression pin: bundled_17 on grid 17 places all 6, reward 72 (no word is
% checked beyond its target, so reward == 6*Sum-checked). Update deliberately if construction
% changes (mirror the golden update).
test(bundled_strict_reward, [true(R =:= 72)]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, _Numbered, R, placed).

% One word of bundled_17 reaches its checking target: FLOW, crossed twice.
test(bundled_cap_binding_one, [true(CB =:= 1)]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _R, placed),
    crosswordsmith_arrange:cap_binding_count(Numbered, CB).

% --- Phase 2: strict construct + rescore (place-all-or-fail) ------------------

test(strict_places_all_words) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _R, Outcome),
    Outcome == placed,
    length(Numbered, 6).

% AC-ARR-4: the emitted layout is never below one found from a single first
% word.
test(reward_ge_single_search) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, _N, RBest, placed),
    Words = [First|_],
    search_layout(Words, First, 17, inf, false, placed(P0), _Nodes),
    crosswordsmith_arrange:layout_reward(5, 1, P0, R0),
    RBest >= R0.

% The default also compares the greedy layouts that place every word (issue
% #10). Here the search alone finds 79 and the greedy layout scores 91, which is
% the proven best (benchmarks/optimality/).
test(strict_compares_greedy_layouts, [true([Search, Best] == [79, 91])]) :-
    ladder_08w(Words),
    crosswordsmith_arrange:best_layout(Words, 9, 100_000_000, search, _, Search, placed),
    crosswordsmith_arrange:arrange_best_layout(Words, 9, _, Best, placed).

% A greedy layout that drops a word never replaces a complete one: greedy drops
% one of these on 9x9, but the default still places all 16.
test(strict_ignores_greedy_layouts_with_drops) :-
    ladder_16w(Words),
    crosswordsmith_arrange:arrange_greedy(Words, 9, _, GreedyReward, 15, [_]),
    crosswordsmith_arrange:best_layout(Words, 9, 100_000_000, search, _, Search, placed),
    Search < GreedyReward,
    crosswordsmith_arrange:arrange_best_layout(Words, 9, Numbered, _, placed),
    length(Numbered, 16).

% Here the first search round finds nothing and every greedy layout drops a
% word, so the default completes the fullest one.
test(strict_completes_a_greedy_layout) :-
    maplist([A,[A]]>>true,
            ['RATTER', 'SOBERSIDED', 'CLITORISES', 'TRIBUTARY', 'DESORB', 'DEXTRAN',
             'MITICIDAL', 'SLURPS', 'WOMANIZED', 'SLIPCOVERS', 'GRINNER', 'VENDIBLE',
             'ACETONES', 'FLAVORING', 'HEIRLOOMS', 'ALUMINIZES', 'WOOLIER', 'ESCROWS',
             'ARBOURED', 'JINRIKISHA', 'PEONIES', 'ELUVIATION', 'COCKFIGHT', 'LOCUTORY',
             'DIAPHRAGM'], Words),
    \+ ( crosswordsmith_arrange:seed_candidates(Words, Seeds),
         member(Seed, Seeds),
         crosswordsmith_arrange:greedy_construct(Words, 21, Seed, _, []) ),
    crosswordsmith_arrange:arrange_best_layout(Words, 21, 20_000_000, Numbered, _, placed),
    length(Numbered, 25).

% Seeded requests are improved too, but not until most seeds give the same
% layout: this list has only a few with the best reward.
test(seeded_layouts_are_improved_and_vary) :-
    arrange_nav(Words),
    findall(R0-R-Sig,
            ( between(1, 40, Seed),
              setup_call_cleanup(
                  set_search_seed(Seed),
                  ( crosswordsmith_arrange:seeded_start(Words, 13, _, Start, _),
                    set_search_seed(Seed),
                    crosswordsmith_arrange:arrange_best_layout(Words, 13, Numbered, R, placed) ),
                  set_search_seed(-1)),
              Start = best(R0, _, _, _),
              length(Numbered, 6),
              layout_sig(Numbered, Sig) ),
            Runs),
    length(Runs, 40),
    forall(member(R0-R-_, Runs), R >= R0),
    aggregate_all(count, ( member(R0-R-_, Runs), R > R0 ), Better),
    Better >= 20,
    findall(Sig, member(_-_-Sig, Runs), Sigs),
    sort(Sigs, Distinct),
    length(Distinct, Kinds),
    Kinds >= 20.

% The first round of the search finds no layout of this list with any of these
% seeds, so it is found by improving greedy ones that lack words.
test(seeded_requests_complete_a_greedy_layout, [forall(member(Seed, [1, 2, 3]))]) :-
    maplist([A,[A]]>>true,
            ['SAUCH', 'TUCKAHOE', 'FOREDOING', 'AMBULANCES', 'HEPTAGONS', 'GLUNCHING',
             'PREACHIEST', 'GARDENING', 'RINGBARKED', 'COPYBOOK'], Words),
    setup_call_cleanup(
        set_search_seed(Seed),
        ( crosswordsmith_arrange:seeded_start(Words, 13, _, Start, _),
          arg(2, Start, none),
          crosswordsmith_arrange:arrange_best_layout(Words, 13, Numbered, _, placed) ),
        set_search_seed(-1)),
    length(Numbered, 10).

% With a seed too, a list without a layout is reported as such.
test(seeded_infeasible, [forall(member(Seed-Words-N, [1-[['ABC'], ['DEF']]-9,
                                                     2-[['ABCDEF'], ['FAB']]-5])),
                         true(Outcome == infeasible)]) :-
    setup_call_cleanup(
        set_search_seed(Seed),
        crosswordsmith_arrange:arrange_best_layout(Words, N, _, _, Outcome),
        set_search_seed(-1)).

% AC-ARR-1 outcome (b): too-small grid -> infeasible, no stdout layout.
test(strict_grid_too_small_infeasible) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 3, Numbered, _R, Outcome),
    Outcome == infeasible,
    Numbered == [].

% AC-ARR-1 outcome (c) + AC-ARR-10 (R4, revamp audit): when the operation-wide
% inference budget is exhausted before any search completes, the outcome is
% `not_proven` - DISTINCT from `infeasible`. A budget too small to finish even
% one search (1000 inferences << a 6-word grid-17 construction) forces it.
test(strict_budget_exhausted_not_proven) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, 1000, Numbered, Reward, Outcome),
    Outcome == not_proven,
    Numbered == [],
    Reward =:= -1.

% The same input completes (placed) under the real budget - so `not_proven`
% above is the budget biting, not genuine infeasibility (the (b) vs (c) split).
test(strict_budget_not_proven_is_not_infeasible) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, _N, _R, Outcome),
    Outcome == placed.

% R7 (revamp audit): everything a request tries shares ONE inference budget, so a HARD input
% (toc_demo at size 15 - the finding's repro, which the full budget cannot
% finish) costs ~Budget in total.
test(arrange_budget_shared_by_the_whole_request) :-
    arrange_toc(Words),
    B = 5_000_000,
    statistics(inferences, I0),
    crosswordsmith_arrange:arrange_best_layout(Words, 15, B, _N, _R, Outcome),
    statistics(inferences, I1),
    Used is I1 - I0,
    Outcome == not_proven,
    Used < 1.1 * B.

% AC-ARR-1 outcome (b): words sharing no letters -> infeasible, named.
test(strict_isolated_words_infeasible) :-
    crosswordsmith_arrange:arrange_best_layout([['ABC'], ['DEF']], 9, _N, _R, Outcome),
    Outcome == infeasible.

% The lists at the edges: no words, one, and words longer than the grid (which
% greedy_construct/5 can't start from).
test(strict_edge_lists,
     [ forall(member(Answers-N-Want,
                     [ []-5-placed, ['CAT']-3-placed, ['CAT']-2-infeasible,
                       ['CAT','TIGER']-4-infeasible, ['CAT','DAD']-3-placed,
                       ['TIGER','ELEPHANT']-7-infeasible ])),
       true(Outcome-Count == Want-WantCount) ]) :-
    maplist([A,[A]]>>true, Answers, Words),
    ( Want == placed -> length(Answers, WantCount) ; WantCount = 0 ),
    crosswordsmith_arrange:arrange_best_layout(Words, N, Numbered, _, Outcome),
    length(Numbered, Count).

% Words that nothing connects are recognised at once, however many there are.
test(strict_unconnected_words_need_no_search, [true(Outcome == infeasible)]) :-
    arrange_toc(Words0),
    crosswordsmith_arrange:arrange_best_layout([['ZZZ']|Words0], 25, 2_000_000, _, _, Outcome).

% An impossible list of up to 15 words is settled by the quick check, before
% any step is spent on improving.
test(strict_impossible_list_is_settled_first, [true(Outcome == infeasible)]) :-
    maplist([A,[A]]>>true, ['CD','CDE','DBB','BDF'], Words),
    crosswordsmith_arrange:quick_check([['CD']], Words, 3, exhausted),
    crosswordsmith_arrange:arrange_best_layout(Words, 3, 50_000, _, _, Outcome).

% Only the search at the end places these: the quick check is too short for them,
% and no number of steps allowed here completes a greedy layout.
test(strict_searches_to_the_end) :-
    maplist([A,[A]]>>true,
            ['BLABBY','TIMEWORN','KNELLS','SECEDERS','KYAR','LEGAL','PENTSTEMON',
             'COCKSURELY','TINAMOUS','PREORDAINS','PARTY','TENSE'], Words),
    crosswordsmith_arrange:words_longest_first(Words, [Longest|Seeds]),
    once(crosswordsmith_arrange:greedy_construct(Words, 12, Longest, Placed, Dropped)),
    crosswordsmith_arrange:quick_check(Dropped, Words, 12, node_limit),
    Best = best(-1, none, 0, none),
    crosswordsmith_arrange:improve_layouts([greedy(Placed, Dropped), seeds(Seeds)],
                                           Words, 12, Best),
    Best == best(-1, none, 0, none),
    crosswordsmith_arrange:arrange_best_layout(Words, 12, 100_000_000, Numbered, _, placed),
    length(Numbered, 12).

test(steps_grow_with_the_list,
     [true(Limits == [10, 10, 18, 70, 100, 100])]) :-
    findall(Limit, ( member(Count, [1, 4, 6, 10, 12, 40]),
                     crosswordsmith_arrange:improve_steps(Count, Limit, _) ), Limits).

% Regression for P2: arrange_best_layout/6 must NOT swallow a genuine error
% from the search and report it as a normal outcome. Running out of budget is
% reported by call_with_inference_limit/3 and infeasibility is a completed
% search, never a throw. So a real error (here a non-integer GridLen forcing
% is/2 to raise) must propagate. (construct_fragment_one/6 shares the pattern.)
test(best_layout_propagates_genuine_error,
     [throws(error(type_error(evaluable, not_an_int/0), _))]) :-
    crosswordsmith_arrange:arrange_best_layout([['CAT', _{}]], not_an_int, 1_000_000, _, _, _).

test(unplaceable_names_isolated, [true(Bad == ['ABC', 'DEF'])]) :-
    crosswordsmith_arrange:unplaceable_words([['ABC'], ['DEF']], Bad).

test(unplaceable_empty_when_interlocking, [true(Bad == [])]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:unplaceable_words(Words, Bad).

% R1 (revamp audit): a multi-word/hyphenated answer is placed by its letters
% ONLY - the separator (space or hyphen) is an enumeration marker, not a grid
% cell. WELL-BEING is a 9-cell run (not 10), no placed cell is '-', and the
% original answer atom (with the hyphen) is preserved for export enumeration.
test(hyphenated_answer_strips_separator, [nondet]) :-
    crosswordsmith_arrange:arrange_best_layout([['WELL-BEING'], ['BELOW']], 15, Numbered, _R, placed),
    member(W, Numbered), pw_answer(W, 'WELL-BEING'), !,
    pw_len(W, Len), Len =:= 9,
    pw_cells(W, Cells), length(Cells, 9),
    pw_letters(W, Ls), \+ memberchk('-', Ls), \+ memberchk(' ', Ls).

% P4 native-schema rider: apostrophes and periods are separators too, so a
% seeded display answer can never place a literal punctuation cell. DON'T is
% a 4-cell run placing D,O,N,T; DR.NO places D,R,N,O.
test(apostrophe_answer_strips_separator, [nondet]) :-
    crosswordsmith_arrange:arrange_best_layout([['DON''T'], ['NEON']], 15, Numbered, _R, placed),
    member(W, Numbered), pw_answer(W, 'DON''T'), !,
    pw_len(W, Len), Len =:= 4,
    pw_cells(W, Cells), length(Cells, 4),
    pw_letters(W, Ls), \+ memberchk('''', Ls).

test(period_answer_strips_separator, [nondet]) :-
    crosswordsmith_arrange:arrange_best_layout([['DR.NO'], ['NOSE']], 15, Numbered, _R, placed),
    member(W, Numbered), pw_answer(W, 'DR.NO'), !,
    pw_len(W, Len), Len =:= 4,
    pw_cells(W, Cells), length(Cells, 4),
    pw_letters(W, Ls), \+ memberchk('.', Ls).

% --- Phase 3: emit framing ---------------------------------------------------

% fixed: exactly N x N, all words present, valid JSON.
test(emit_fixed_is_n_by_n) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _R, placed),
    with_output_to(string(S), crosswordsmith_arrange:emit_arrange(Numbered, Words, 17, fixed)),
    atom_json_dict(S, Dict, []),
    get_dict(gridLength, Dict, 17),
    get_dict(grid, Dict, Rows), length(Rows, 17),
    get_dict(words, Dict, Ws), length(Ws, 6).

% max: cropped square (<= N), content anchored at (0,0). (On a grid too big for
% these words to span: strict search uses whatever room it is given.)
test(emit_max_shrinks_and_anchors) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 60, Numbered, _R, placed),
    with_output_to(string(S), crosswordsmith_arrange:emit_arrange(Numbered, Words, 60, max)),
    atom_json_dict(S, Dict, []),
    get_dict(gridLength, Dict, GL),
    GL < 60,                                   % shrunk from the N=60 ceiling
    get_dict(words, Dict, Ws),
    once(( member(W,  Ws), get_dict(cells, W,  Cs),  member([0, _], Cs) )),  % touches row 0
    once(( member(W2, Ws), get_dict(cells, W2, Cs2), member([_, 0], Cs2) )). % touches col 0

% The crop translation arithmetic: original (row 5, col 7) on a 17-grid,
% cropped with origin (2,3), lands at [3,4].
test(cropped_coord_translates, [true(Coord == [3, 4])]) :-
    Cell is 5 * 17 + 7 + 1,
    crosswordsmith_arrange:cropped_coord(17, 2, 3, Cell, Coord).

% AC-ARR-6: identical input -> byte-identical emit (no nondeterminism).
test(emit_is_deterministic) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _R, placed),
    with_output_to(string(S1), crosswordsmith_arrange:emit_arrange(Numbered, Words, 17, max)),
    with_output_to(string(S2), crosswordsmith_arrange:emit_arrange(Numbered, Words, 17, max)),
    S1 == S2.

% --- Phase 4: best-effort (drop) ---------------------------------------------

% When the grid fits everything, best-effort places all and drops nothing.
test(best_effort_places_all_when_fits) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_effort(Words, 17, Numbered, _R, NP, Dropped),
    NP =:= 6, Dropped == [], length(Numbered, 6).

% AC-ARR-2: best-effort succeeds where strict fails (isolated words sharing no
% letters), placing a maximal subset and reporting the dropped remainder.
test(best_effort_succeeds_on_isolated) :-
    crosswordsmith_arrange:arrange_best_effort([['ABC'], ['DEF']], 9, Numbered, _R, NP, Dropped),
    NP =:= 1, length(Dropped, 1), length(Numbered, 1).

% The greedy constructor drops a word here although all five fit, so a drop must
% be followed by a strict search.
test(best_effort_drops_nothing_that_strict_places) :-
    Words = [['CAT'], ['CAR'], ['ARC'], ['RAT'], ['TAR']],
    crosswordsmith_arrange:arrange_greedy(Words, 5, _, _, _, [_|_]),
    crosswordsmith_arrange:arrange_best_effort(Words, 5, Numbered, _R, NP, Dropped),
    assertion(NP == 5),
    assertion(Dropped == []),
    assertion(length(Numbered, 5)).

% On a too-tight grid best-effort drops, and every word is placed XOR dropped.
test(best_effort_drops_and_partitions) :-
    arrange_bundled(Words), length(Words, Total),
    crosswordsmith_arrange:arrange_best_effort(Words, 11, _N, _R, NP, Dropped),
    length(Dropped, ND),
    NP >= 1, NP < Total, NP + ND =:= Total.

% --- Phase 5: fragment-grid seeding (anchors) --------------------------------

% Two long words of bundled_17 pinned (an across + a down crossing at a 'T'),
% used by the partial-seed and best-effort tests below.
bundled_two_word_fragment(Frags) :-
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:17, words:[
            _{answer:"GNOSTIC GOSPELS", direction:"down",
              cells:[[0,3],[1,3],[2,3],[3,3],[4,3],[5,3],[6,3],[7,3],
                     [8,3],[9,3],[10,3],[11,3],[12,3],[13,3]]},
            _{answer:"ETERNAL RETURN", direction:"across",
              cells:[[4,2],[4,3],[4,4],[4,5],[4,6],[4,7],[4,8],
                     [4,9],[4,10],[4,11],[4,12],[4,13],[4,14]]} ]},
        17, Frags).

% Parse: a 4-cell across word at [0,3] on a 17-grid -> dir across, start cell 4
% (0*17+3+1), and the declared run as 1-based cell numbers.
test(fragment_parse_start_and_run,
     [true(Frags == [frag('BIAS', across, 4, [4, 5, 6, 7])])]) :-
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:17, words:[
            _{answer:"BIAS", direction:"across", cells:[[0,3],[0,4],[0,5],[0,6]]}]},
        17, Frags).

% AC-EMIT-2 / AC-ARR-3 (load-bearing): an emitted layout IS a valid fragment;
% re-ingesting it and re-emitting reproduces byte-identical JSON (all words
% pinned -> the remainder is empty, so the seed is the whole layout).
test(fragment_roundtrip_byte_identical) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _R, placed),
    with_output_to(string(S1), crosswordsmith_arrange:emit_arrange(Numbered, Words, 17, fixed)),
    atom_json_dict(S1, Dict, []),
    crosswordsmith_arrange:fragment_dict_words(Dict, GL, Frags),
    GL =:= 17,
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 17, Numbered2, _R2, placed),
    with_output_to(string(S2), crosswordsmith_arrange:emit_arrange(Numbered2, Words, 17, fixed)),
    S1 == S2.

% R3 (revamp audit): the round-trip above passes on bundled_17 only because its
% shared-start pairs happen not to flip. benchmark_08 at size 13 DOES flip (the
% strict DFS and the fragment re-solve build a start-1 across/down pair in
% opposite order), so without the canonical (number, direction) emit ordering
% the re-ingest diverges. This is the finding's exact repro.
test(fragment_roundtrip_byte_identical_reordering) :-
    load_clues('fixtures/benchmark_08_words.pl', Words),
    crosswordsmith_arrange:arrange_best_layout(Words, 13, Numbered, _R, placed),
    with_output_to(string(S1), crosswordsmith_arrange:emit_arrange(Numbered, Words, 13, fixed)),
    atom_json_dict(S1, Dict, []),
    crosswordsmith_arrange:fragment_dict_words(Dict, GL, Frags),
    GL =:= 13,
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 13, Numbered2, _R2, placed),
    with_output_to(string(S2), crosswordsmith_arrange:emit_arrange(Numbered2, Words, 13, fixed)),
    S1 == S2.

% AC-FRAG-3: pinned words appear at exactly their fragment cells; the engine
% places the remaining four around them (all six end up placed).
test(fragment_pins_preserved_partial) :-
    arrange_bundled(Words),
    bundled_two_word_fragment(Frags),
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 17, Numbered, _R, placed),
    length(Numbered, 6),
    once(( member(Wg, Numbered), pw_answer(Wg, 'GNOSTIC GOSPELS') )),
    pw_cells(Wg, Cg), maplist(cell_coord(17), Cg, RCg),
    RCg == [[0,3],[1,3],[2,3],[3,3],[4,3],[5,3],[6,3],[7,3],
            [8,3],[9,3],[10,3],[11,3],[12,3],[13,3]],
    once(( member(We, Numbered), pw_answer(We, 'ETERNAL RETURN') )),
    pw_cells(We, Ce), maplist(cell_coord(17), Ce, RCe),
    RCe == [[4,2],[4,3],[4,4],[4,5],[4,6],[4,7],[4,8],
            [4,9],[4,10],[4,11],[4,12],[4,13],[4,14]].

% AC-FRAG-1: a fragment word not present in --input is rejected up front.
test(fragment_word_not_in_input_throws,
     [throws(error(fragment_word_not_in_input('ZZZTOP'), _))]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:9, words:[
            _{answer:"ZZZTOP", direction:"across", cells:[[0,0],[0,1],[0,2],[0,3],[0,4],[0,5]]}]},
        9, Frags),
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 9, _, _, _).

% AC-FRAG-2 (overlap): two pinned words demanding different letters in a shared
% cell are reported before any search, naming the clashing cell and letters.
test(fragment_letter_clash_throws,
     [throws(error(fragment_letter_clash('FLOW', [0,0], 'B', 'F'), _))]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:9, words:[
            _{answer:"BIAS", direction:"across", cells:[[0,0],[0,1],[0,2],[0,3]]},
            _{answer:"FLOW", direction:"down",   cells:[[0,0],[1,0],[2,0],[3,0]]}]},
        9, Frags),
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 9, _, _, _).

% AC-FRAG-2 (self-inconsistent geometry): cells that are not a straight run of
% the answer's length are rejected up front.
test(fragment_cells_inconsistent_throws,
     [throws(error(fragment_cells_inconsistent('BIAS'), _))]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:9, words:[
            _{answer:"BIAS", direction:"across", cells:[[0,0],[0,1],[0,2]]}]},  % 3 cells, 4 letters
        9, Frags),
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 9, _, _, _).

% A fragment may not pin the same answer twice.
test(fragment_duplicate_answer_throws,
     [throws(error(fragment_duplicate_answer('BIAS'), _))]) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:9, words:[
            _{answer:"BIAS", direction:"across", cells:[[0,0],[0,1],[0,2],[0,3]]},
            _{answer:"BIAS", direction:"down",   cells:[[0,0],[1,0],[2,0],[3,0]]}]},
        9, Frags),
    crosswordsmith_arrange:arrange_fragment_strict(Words, Frags, 9, _, _, _).

% An off-grid cell is a parse-time error.
test(fragment_invalid_cell_throws,
     [throws(error(fragment_invalid_cell('BIAS', [0,9]), _))]) :-
    crosswordsmith_arrange:fragment_dict_words(
        _{gridLength:9, words:[
            _{answer:"BIAS", direction:"across", cells:[[0,9],[0,10],[0,11],[0,12]]}]},
        _, _).

% --- thin convenience form (§6.6, AC-FRAG-4) ---------------------------------

% AC-FRAG-4 (desugar level): the thin spelling of the bundled two-word
% fragment desugars to EXACTLY the frag/4 terms the canonical dict parses to
% (same terms in -> the same deterministic search out, INV-2). Also exercises
% the separator-stripped footprint ('GNOSTIC GOSPELS' = 14 cells, not 15).
test(fragment_thin_desugars_to_canonical, [true(GL-Frags == 17-Expected)]) :-
    bundled_two_word_fragment(Expected),
    crosswordsmith_arrange:fragment_json(
        [ _{answer:"GNOSTIC GOSPELS", row:0, col:3, dir:"down"},
          _{answer:"ETERNAL RETURN",  row:4, col:2, dir:"across"} ],
        17, GL, Frags).

% AC-FRAG-4 (solve level, through the file boundary): the thin fixture and the
% canonical fixture produce byte-identical emits on the same 17 frame. (The
% golden check pins the same identity end to end through the CLI.)
test(fragment_thin_solve_identical_to_canonical) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:load_fragment('fixtures/bundled_17_fragment.json', 17, GL, FragsC),
    crosswordsmith_arrange:load_fragment('fixtures/bundled_17_fragment_thin.json', 17, GL, FragsT),
    crosswordsmith_arrange:arrange_fragment_strict(Words, FragsC, GL, N1, _R1, placed),
    crosswordsmith_arrange:arrange_fragment_strict(Words, FragsT, GL, N2, _R2, placed),
    with_output_to(string(S1), crosswordsmith_arrange:emit_arrange(N1, Words, GL, fixed)),
    with_output_to(string(S2), crosswordsmith_arrange:emit_arrange(N2, Words, GL, fixed)),
    S1 == S2.

% No size frame given (SizeCtx = none): a thin fragment desugars on the
% default 15x15 frame, the same frame a bare invocation resolves to.
test(fragment_thin_default_frame_15,
     [true(GL-Frags == 15-[frag('BIAS', across, 1, [1,2,3,4])])]) :-
    crosswordsmith_arrange:fragment_json(
        [_{answer:"BIAS", row:0, col:0, dir:"across"}], none, GL, Frags).

% A thin entry needs the key "dir" (the canonical "direction" spelling is the
% likely authoring slip; the error names the thin key).
test(fragment_thin_direction_key_throws,
     [throws(error(fragment_thin_invalid_dir('BIAS'), _))]) :-
    crosswordsmith_arrange:fragment_json(
        [_{answer:"BIAS", row:0, col:0, direction:"across"}], 9, _, _).

% row/col must be 0-based integers within the frame.
test(fragment_thin_bad_position_throws,
     [throws(error(fragment_thin_invalid_position('BIAS', 9), _))]) :-
    crosswordsmith_arrange:fragment_json(
        [_{answer:"BIAS", row:9, col:0, dir:"across"}], 9, _, _).

% A word running off the frame from its start cell is a parse-time error
% naming the entry's own coordinates (not a downstream cells-inconsistent).
test(fragment_thin_off_grid_throws,
     [throws(error(fragment_thin_off_grid('BIAS', 0, 7, across, 9), _))]) :-
    crosswordsmith_arrange:fragment_json(
        [_{answer:"BIAS", row:0, col:7, dir:"across"}], 9, _, _).

% The top level must be an object (canonical) or a list (thin).
test(fragment_bad_toplevel_throws,
     [throws(error(fragment_bad_toplevel, _))]) :-
    crosswordsmith_arrange:fragment_json("junk", 9, _, _).

% Best-effort with a fragment: the seed is pinned, the rest greedily placed;
% on a roomy grid nothing is dropped and the pins are kept.
test(fragment_best_effort_places_all) :-
    arrange_bundled(Words),
    bundled_two_word_fragment(Frags),
    crosswordsmith_arrange:arrange_fragment_best_effort(Words, Frags, 17, Numbered, _R, NP, Dropped),
    NP =:= 6, Dropped == [], length(Numbered, 6).

% The fragment's gridLength sets N; an explicit size is redundant unless it
% disagrees, which is an error (design-spec §6.6).
test(fragment_size_reconcile) :-
    reconcile_fragment_size(17, none, 17),
    reconcile_fragment_size(17, 17, 17),
    catch(reconcile_fragment_size(17, 15, _),
          error(fragment_size_mismatch(17, 15), _), true).

% --- Phase 6: candidates (diverse layouts) -----------------------------------

% AC-ARR-7: --candidates K returns up to K layouts; bundled_17 yields 3 distinct
% full layouts.
test(candidates_returns_k_full_layouts) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_candidates(Words, 17, strict, 3, Layouts, Returned),
    Returned =:= 3,
    length(Layouts, 3),
    forall(member(L, Layouts), length(L, 6)).

% AC-ARR-7: the returned layouts are pairwise >= tau apart (translation-invariant
% placement distance).
test(candidates_pairwise_tau_apart) :-
    arrange_bundled(Words), length(Words, Total),
    crosswordsmith_arrange:candidate_tau_pct(TauPct),
    crosswordsmith_arrange:arrange_candidates(Words, 17, strict, 3, Layouts, _),
    % note the parens: (:)/2 is priority 600, ABOVE (>>)/2's 400, so an
    % unparenthesized qualified body would parse as (Lambda:Goal), not a lambda
    maplist([L, A]>>(crosswordsmith_arrange:placement_assoc(L, 17, A)), Layouts, Assocs),
    forall( ( nth0(I, Assocs, A1), nth0(J, Assocs, A2), I < J ),
            ( crosswordsmith_arrange:pos_diff_count(A1, A2, Diff), Diff * 100 >= TauPct * Total ) ).

% AC-ARR-7: fewer than K only when fewer >= tau-distinct layouts exist; on the
% 8-word benchmark the greedy breadth yields just two distinct full layouts.
test(candidates_short_return_when_fewer_distinct) :-
    load_clues('fixtures/benchmark_08_words.pl', Words),
    crosswordsmith_arrange:arrange_candidates(Words, 13, strict, 5, Layouts, Returned),
    Returned < 5, Returned >= 1, length(Layouts, Returned).

% --candidates 1 yields exactly the single best layout.
test(candidates_one_is_single_best) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_candidates(Words, 17, strict, 1, Layouts, 1),
    Layouts = [L], length(L, 6).

% AC-ARR-6 / INV-2: candidate emission is byte-identical across runs.
test(candidates_emit_deterministic) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_candidates(Words, 17, strict, 3, Layouts, _),
    with_output_to(string(S1), crosswordsmith_arrange:emit_candidates(Layouts, Words, 17, fixed)),
    with_output_to(string(S2), crosswordsmith_arrange:emit_candidates(Layouts, Words, 17, fixed)),
    S1 == S2.

% The emitted candidates form a JSON array, each element a standalone layout.
test(candidates_emit_is_json_array) :-
    arrange_bundled(Words),
    crosswordsmith_arrange:arrange_candidates(Words, 17, strict, 3, Layouts, _),
    with_output_to(string(S), crosswordsmith_arrange:emit_candidates(Layouts, Words, 17, fixed)),
    atom_json_dict(S, Arr, []),
    is_list(Arr), length(Arr, 3),
    forall(member(D, Arr),
           ( get_dict(gridLength, D, 17), get_dict(words, D, Ws), length(Ws, 6) )).

% Placement distance is translation-invariant: a layout and its one-row shift
% have distance 0 (the same crossword, just moved).
test(candidates_distance_translation_invariant) :-
    L1 = [ pw('ABC', _, [1,2,3],    across, _, 1,  _, _),
           pw('ADE', _, [1,18,35],  down,   _, 1,  _, _) ],
    L2 = [ pw('ABC', _, [18,19,20], across, _, 18, _, _),
           pw('ADE', _, [18,35,52], down,   _, 18, _, _) ],
    crosswordsmith_arrange:placement_assoc(L1, 17, A1),
    crosswordsmith_arrange:placement_assoc(L2, 17, A2),
    crosswordsmith_arrange:pos_diff_count(A1, A2, 0).

% --- Phase 7: enumerate seam -------------------------------------------------

% AC-ARR-8: --enumerate counts the different full placements. CAT and DAD can
% only cross at the A, giving a 3x3 layout and its transpose; on N x N each has
% (N-2)^2 positions.
test(enumerate_counts_every_position, [forall(member(N-Expected, [2-0, 3-2, 5-18]))]) :-
    crosswordsmith_arrange:arrange_enumerate([['CAT', _{}], ['DAD', _{}]], N, Num),
    Num =:= Expected.

test(enumerate_empty_list_is_one_empty_layout) :-
    crosswordsmith_arrange:arrange_enumerate([], 5, Num),
    Num =:= 1.

% --- greedy constructor (moved here from metrics.pl in Phase 3) ---------------

% seed_candidates/2 returns the longest words first (restart diversity). With
% fewer words than the cap K, all are returned, longest-first.
test(seed_candidates_longest_first) :-
    crosswordsmith_arrange:seed_candidates([['AAAA',_{}],['BB',_{}],['CCC',_{}]], Seeds),
    Seeds = [[S1|_], [S2|_], [S3|_]],
    S1 == 'AAAA', S2 == 'CCC', S3 == 'BB'.

% A-G2 product invariants: one directly built layout per seed word, then their
% transposes in the same order.
test(g2_product_transpose_geometry_and_fresh_clue_vars) :-
    Placed = [pw('CAT',[c,a,t],[1,2,3],across,3,1,3,SourceNum1),
              pw('CAR',[c,a,r],[1,8,15],down,3,1,15,SourceNum2)],
    crosswordsmith_arrange:transpose_placed(Placed, 7, Once),
    crosswordsmith_arrange:transpose_placed(Once, 7, Twice),
    Once = [pw('CAT',[c,a,t],[1,8,15],down,3,1,15,OnceNum1),
            pw('CAR',[c,a,r],[1,2,3],across,3,1,3,OnceNum2)],
    Twice = [pw('CAT',[c,a,t],[1,2,3],across,3,1,3,TwiceNum1),
             pw('CAR',[c,a,r],[1,8,15],down,3,1,15,TwiceNum2)],
    term_variables([SourceNum1,SourceNum2,OnceNum1,OnceNum2,
                    TwiceNum1,TwiceNum2], ClueVars),
    assertion(length(ClueVars, 6)).

test(g2_product_direct_then_transposed) :-
    Words = [['CAT', _{sample:only}]],
    crosswordsmith_arrange:greedy_constructions(Words, 7, Constructions),
    maplist(construction_seed_start_dir, Constructions, StartsDirs),
    assertion(StartsDirs == [1-across,1-down]).

test(g2_product_omits_seeds_longer_than_the_grid) :-
    Words = [['ABCDE', _{sample:long}],
             ['AXE', _{sample:short_a}],
             ['BEE', _{sample:short_b}]],
    crosswordsmith_arrange:greedy_constructions(Words, 3, Constructions),
    assertion(length(Constructions, 4)),
    maplist(construction_seed_dir, Constructions, Dirs),
    assertion(Dirs == [across,across,down,down]).

test(g2_product_preserves_dropped_terms_order_and_fresh_copies) :-
    Words = [['CAT',meta(CatTag)],['CAR',meta(CarTag)],['DOG',meta(DogTag)]],
    crosswordsmith_arrange:greedy_constructions(Words, 7, Constructions),
    Constructions = [gc(_,DroppedSource),gc(_,_)|_],
    length(Constructions, 6),
    nth0(3, Constructions, gc(_,DroppedPartner)),
    assertion(DroppedSource =@= [['DOG',meta(_)] ]),
    assertion(DroppedPartner =@= [['DOG',meta(_)] ]),
    DroppedSource = [['DOG',meta(SourceTag)]],
    DroppedPartner = [['DOG',meta(PartnerTag)]],
    assertion(SourceTag \== PartnerTag),
    assertion(SourceTag \== DogTag),
    assertion(PartnerTag \== DogTag),
    assertion(var(CatTag)), assertion(var(CarTag)).

construction_seed_start_dir(gc(Placed, _Dropped), Start-Dir) :-
    last(Placed, PW),
    pw_start(PW, Start),
    pw_dir(PW, Dir).

construction_seed_dir(Construction, Dir) :-
    construction_seed_start_dir(Construction, _-Dir).

% --- --seed: opt-in pseudo-random search perturbation -----------------------
% Design contract: a fully deterministic default path alongside a reproducible
% seeded path, with the seed NEVER on the deterministic flow. set_search_seed/1
% (exported by core) is the sole writer; -1 clears it. The byte-exact
% deterministic emit is pinned by the golden (tests/golden/arrange_*.json);
% these cover reproducibility, quality preservation, and — critically — that a
% cleared seed restores the deterministic result even after the RNG was used.

% The PRNG is module-OWNED (portable splitmix64), so its output sequence is
% part of the reproducibility contract: same seed => same layout on EVERY
% build (native GMP, wasm LibBF — the VM RNG diverges between those backends,
% which is why we own the algorithm). Known-answer locks: the seed-0 values
% are the published splitmix64 test vectors; a refactor that shifts any draw
% silently re-maps every kept seed, and only these tests would notice.
test(splitmix64_known_answer) :-
    crosswordsmith_core:splitmix64(0, V1, S1),
    V1 =:= 16294208416658607535,
    crosswordsmith_core:splitmix64(S1, V2, S2),
    V2 =:= 7960286522194355700,
    crosswordsmith_core:splitmix64(S2, V3, _),
    V3 =:= 487617019471545679.

% ...and the full draw discipline (destructive state advance + V mod N
% selection shuffle), locked end-to-end through set_search_seed/1. Reference
% permutation computed with an independent Python implementation.
test(seeded_permutation_known_answer,
     [ setup(set_search_seed(42)), cleanup(set_search_seed(-1)) ]) :-
    crosswordsmith_core:seeded_permutation([a,b,c,d,e,f,g], P),
    P == [f,b,e,a,d,c,g].

% Independent oracle for A2-KS: this is the pre-optimisation survivor-list
% walk. Comparing the next draw too locks both the selected positions and the
% exact one-draw-per-survivor discipline (including the empty no-draw case).
reference_seeded_permutation([], []) :- !.
reference_seeded_permutation(List, [X|Perm]) :-
    length(List, N),
    prng_draw(V),
    I is V mod N,
    reference_nth0_rest(I, List, X, Rest),
    reference_seeded_permutation(Rest, Perm).

reference_nth0_rest(0, [X|Rest], X, Rest) :- !.
reference_nth0_rest(I, [H|T], X, [H|Rest]) :-
    I > 0,
    I1 is I - 1,
    reference_nth0_rest(I1, T, X, Rest).

seeded_test_list(0, []) :- !.
seeded_test_list(N, List) :-
    Last is N - 1,
    numlist(0, Last, List).

test(seeded_permutation_matches_selection_walk,
     [cleanup(set_search_seed(-1))]) :-
    Seeds = [0, 1, 7, 42, 0xFFFFFFFFFFFFFFFF],
    forall(( member(Seed, Seeds), between(0, 256, N) ),
           ( seeded_test_list(N, List),
             set_search_seed(Seed),
             reference_seeded_permutation(List, Reference),
             prng_draw(ReferenceNext),
             set_search_seed(Seed),
             crosswordsmith_core:seeded_permutation(List, Actual),
             prng_draw(ActualNext),
             assertion(Actual == Reference),
             assertion(ActualNext =:= ReferenceNext) )).

test(seeded_permutation_is_deterministic,
     [ setup(set_search_seed(7)), cleanup(set_search_seed(-1)) ]) :-
    crosswordsmith_core:seeded_permutation([a,b,c,d], _),
    deterministic(Det),
    Det == true.

test(seeded_permutation_empty_draw_free,
     [ setup(set_search_seed(7)), cleanup(set_search_seed(-1)) ]) :-
    crosswordsmith_core:seeded_permutation([], []),
    prng_draw(V),
    crosswordsmith_core:splitmix64(7, V, _).

test(seeded_permutation_output_mismatch_draw_free,
     [ setup(set_search_seed(7)), cleanup(set_search_seed(-1)) ]) :-
    \+ crosswordsmith_core:seeded_permutation([a], []),
    prng_draw(V),
    crosswordsmith_core:splitmix64(7, V, _).

test(seeded_permutation_improper_list_error,
     [ error(type_error(list, not_a_list)) ]) :-
    crosswordsmith_core:seeded_permutation(not_a_list, _).

test(seeded_permutation_unseeded_error,
     [ setup(set_search_seed(-1)),
       error(existence_error(prng_state, unseeded)) ]) :-
    crosswordsmith_core:seeded_permutation([a], _).

% Placement fingerprint: the sorted (answer, start, dir) triples of a layout.
layout_sig(Numbered, Sig) :-
    findall(A-S-D,
            ( member(W, Numbered),
              pw_answer(W, A), pw_start(W, S), pw_dir(W, D) ),
            Sig0),
    sort(Sig0, Sig).

% Same seed => identical layout (reproducible). The seed is re-installed before
% the second run so the PRNG stream (module-owned splitmix64) restarts from the
% same point.
test(seed_reproducible) :-
    arrange_bundled(Words),
    setup_call_cleanup(
        set_search_seed(7),
        ( crosswordsmith_arrange:arrange_best_layout(Words, 17, N1, _, placed),
          set_search_seed(7),
          crosswordsmith_arrange:arrange_best_layout(Words, 17, N2, _, placed) ),
        set_search_seed(-1)),
    layout_sig(N1, S1), layout_sig(N2, S2),
    S1 == S2.

% A seeded search preserves completeness/quality: still a full placement.
test(seed_places_all_words) :-
    arrange_bundled(Words),
    setup_call_cleanup(
        set_search_seed(1),
        crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _R, Outcome),
        set_search_seed(-1)),
    Outcome == placed,
    length(Numbered, 6).

% At least one seed actually perturbs the layout away from the deterministic one
% (robust to RNG-impl detail: it suffices that some seed in the set differs).
test(seed_can_perturb_layout) :-
    arrange_bundled(Words),
    set_search_seed(-1),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, DetN, _, placed),
    layout_sig(DetN, DetSig),
    once(( member(Seed, [0, 1, 2, 3, 7, 42]),
           setup_call_cleanup(
               set_search_seed(Seed),
               crosswordsmith_arrange:arrange_best_layout(Words, 17, SeedN, _, placed),
               set_search_seed(-1)),
           layout_sig(SeedN, SeedSig),
           SeedSig \== DetSig )).

% The seed is OFF the deterministic path: after running a seeded search (which
% advances the PRNG state) and then clearing the seed, the deterministic layout
% is byte-for-byte (fingerprint) identical to the pre-seed run.
test(seed_cleared_restores_deterministic) :-
    arrange_bundled(Words),
    set_search_seed(-1),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Before, _, placed),
    layout_sig(Before, SigBefore),
    setup_call_cleanup(
        set_search_seed(5),
        crosswordsmith_arrange:arrange_best_layout(Words, 17, _, _, placed),
        set_search_seed(-1)),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, After, _, placed),
    layout_sig(After, SigAfter),
    SigAfter == SigBefore.

% --- C1: in-process inference counts are history-independent ------------------
% reset_search_memos/0 (core.pl) runs ONCE at every top-level search entry, so
% a search's inference count cannot inherit table work from whatever ran before
% it in the same process. Pre-fix, only the strict path abolished: a greedy
% run left warm pair_crossings/3 memos and later counts drifted by THOUSANDS
% of inferences (audit C1: 11,454 cold vs 4,237 warm on this very fixture).
% Locked here with statistics(inferences) deltas. Two irrelevant residuals are
% probe-documented (see reset_search_memos/0): first calls carry one-time
% JIT/autoload cost (absorbed by the warmup pair), and the reset's flush of
% the PREVIOUS entry's residue costs a few inferences more or less depending on
% how many tables it holds - so identical (entry, predecessor-type) pairs must agree
% EXACTLY, and cross-history comparisons must agree within 10 inferences
% (~0.02%; the pre-fix defect was ~3 orders of magnitude larger).
test(inference_counts_history_independent) :-
    arrange_bundled(Words),
    % warmup: one-time JIT/autoload, discarded (fresh output vars per call -
    % a reused goal term would carry the first run's bindings forward)
    greedy_inf(Words, _),
    strict_inf(Words, _),
    % measured sequence (predecessor type annotated)
    greedy_inf(Words, G1),   % greedy after strict
    strict_inf(Words, S1),   % strict after greedy
    greedy_inf(Words, G2),   % greedy after strict
    strict_inf(Words, S2),   % strict after greedy
    strict_inf(Words, S3),   % strict after strict ("cold": no greedy warmth)
    strict_inf(Words, S4),   % strict after strict
    greedy_inf(Words, G3),   % greedy after strict
    greedy_inf(Words, G4),   % greedy after greedy (pre-fix: warm memo, cheap)
    greedy_inf(Words, G5),   % greedy after greedy
    % identical in-process solves yield IDENTICAL deltas
    assertion(G1 =:= G2),
    assertion(G1 =:= G3),
    assertion(S1 =:= S2),
    assertion(S3 =:= S4),
    assertion(G4 =:= G5),
    % cross-history: strict-after-greedy == strict-cold, greedy-after-greedy ==
    % greedy-after-strict, up to the residue-flush walk
    assertion(abs(S1 - S3) =< 10),
    assertion(abs(G4 - G1) =< 10).

% --shuffle draws a fresh seed from OS entropy but stays RECOVERABLE: it picks a
% concrete integer N, and re-running with --seed N reproduces the same layout.
% (We assert recoverability, not that two shuffles differ — that is inherently
% probabilistic, and on a tiny word set only a few distinct layouts exist.)
test(shuffle_seed_is_recoverable) :-
    arrange_bundled(Words),
    setup_call_cleanup(
        set_shuffle_seed(N),
        crosswordsmith_arrange:arrange_best_layout(Words, 17, ShufN, _, placed),
        set_search_seed(-1)),
    integer(N), N >= 0,
    setup_call_cleanup(
        set_search_seed(N),
        crosswordsmith_arrange:arrange_best_layout(Words, 17, RepeatN, _, placed),
        set_search_seed(-1)),
    layout_sig(ShufN, S1), layout_sig(RepeatN, S2),
    S1 == S2.

% Provenance: a perturbed layout records its seed in diagnostics.arrange.seed,
% so the JSON artifact is self-documenting (reproduce with --seed N).
test(seed_recorded_in_diagnostics, [true(S == 7)]) :-
    arrange_bundled(Words),
    setup_call_cleanup(
        set_search_seed(7),
        ( crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _, placed),
          crosswordsmith_arrange:arrange_diag_dict(Numbered, Words, Diag) ),
        set_search_seed(-1)),
    get_dict(seed, Diag, S).

% The deterministic default omits the seed key entirely (missing = default),
% so its emitted diagnostics — and thus the golden — are byte-unchanged.
test(no_seed_absent_from_diagnostics) :-
    arrange_bundled(Words),
    set_search_seed(-1),
    crosswordsmith_arrange:arrange_best_layout(Words, 17, Numbered, _, placed),
    crosswordsmith_arrange:arrange_diag_dict(Numbered, Words, Diag),
    \+ get_dict(seed, Diag, _).

:- end_tests(arrange).
