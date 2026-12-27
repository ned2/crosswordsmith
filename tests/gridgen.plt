% tests/gridgen.plt - plunit suite for gridgen.pl (the scored grid generator,
% design-spec §8.3a). Assumes load.pl has been consulted by the runner.
%
% The rules, features and variety are re-derived here from the emitted mask by
% plain list code (slots/2, checked/3, ...), not by calling gridgen's own bit
% arithmetic, so the two have to agree.

:- use_module(library(plunit)).
:- use_module(library(aggregate)).
:- use_module(library(apply)).
:- use_module(library(json)).
:- use_module(library(lists)).
:- use_module(library(ugraphs)).

read_rubric(File, Dict) :-
    setup_call_cleanup(open(File, read, S), json_read_dict(S, Dict), close(S)).

small_rubric(Checking, R) :-
    R = _{name:"small", size:11, rules:_{checking:Checking},
          score:[_{feature:"slots", weight:1}]}.

run_small(Checking, Opts, Result) :-
    small_rubric(Checking, R),
    gridgen_run(R, Opts, outcome(Result, _)).

% --- independent reading of a mask -------------------------------------------
white(Mask, R-C) :- nth0(R, Mask, Row), string_chars(Row, Cs), nth0(C, Cs, '.').

whites(Mask, Set) :- findall(P, white(Mask, P), Ps), sort(Ps, Set).

% Slots as lists of cells, across then down.
slots(Mask, Slots) :-
    whites(Mask, W),
    findall(Cells, ( member(Step, [0-1, 1-0]), member(P, W),
                     back(Step, P, Q), \+ memberchk(Q, W),
                     run_from(P, Step, W, Cells), Cells = [_,_|_] ), Slots).
back(DR-DC, R-C, R1-C1) :- R1 is R - DR, C1 is C - DC.
run_from(P, DR-DC, W, [P|Ps]) :-
    P = R-C, R1 is R + DR, C1 is C + DC,
    ( memberchk(R1-C1, W) -> run_from(R1-C1, DR-DC, W, Ps) ; Ps = [] ).

checked(Slots, Slot, N) :-
    aggregate_all(count, ( member(P, Slot),
                           aggregate_all(count, ( member(S, Slots), memberchk(P, S) ), 2) ),
                  N).

enough(full, L, N) :- N =:= L.
enough(half, L, N) :- 2 * N >= L.
enough('half-rounded-down', L, N) :- 2 * N + 1 >= L.

rotated(Mask, Rot) :-
    maplist([S,T]>>( string_chars(S, A), reverse(A, B), string_chars(T, B) ), Mask, M1),
    reverse(M1, Rot).

transposed(Mask, T) :-
    length(Mask, N), Last is N - 1,
    findall(S, ( between(0, Last, C),
                 findall(Ch, ( member(Row, Mask), sub_atom(Row, C, 1, _, Ch) ), Chs),
                 atomics_to_string(Chs, S) ), T).
atomics_to_string(As, S) :- atomic_list_concat(As, A), atom_string(A, S).

neighbours(W, Edges) :-
    findall((R-C)-Q, ( member(R-C, W), member(DR-DC, [0-1,1-0,0-(-1),(-1)-0]),
                       R1 is R + DR, C1 is C + DC, Q = R1-C1, memberchk(Q, W) ), Edges).

one_piece(Cells, Edges) :-
    vertices_edges_to_ugraph(Cells, Edges, G),
    Cells = [P|_], reachable(P, G, Reached), length(Reached, L), length(Cells, L).

legal_mask(Checking, MinLen, Mask) :-
    rotated(Mask, Mask),
    whites(Mask, W), neighbours(W, Edges), one_piece(W, Edges),
    slots(Mask, Slots),
    append(Slots, InSlots), sort(InSlots, W),            % no isolated cells
    forall(member(S, Slots),
           ( length(S, L), L >= MinLen, checked(Slots, S, N), enough(Checking, L, N) )).

difference(A, B, D) :-
    atomic_list_concat(A, X), atomic_list_concat(B, Y),
    atom_chars(X, Xs), atom_chars(Y, Ys),
    foldl([P,Q,D0,D1]>>( P == Q -> D1 = D0 ; D1 is D0 + 1 ), Xs, Ys, 0, D).

% A feature's value, the slow and obvious way.
slow_value(F, Mask, V) :-
    slots(Mask, Slots), maplist(length, Slots, Ls),
    slow_value(F.feature, F, Mask, Slots, Ls, V).
slow_value("slots", F, _, _, Ls, V) :-
    ( get_dict(minLength, F, Lo) -> true ; Lo = 0 ),
    ( get_dict(maxLength, F, Hi) -> true ; Hi = 99 ),
    aggregate_all(count, ( member(L, Ls), between(Lo, Hi, L) ), V).
slow_value("blocks", _, Mask, _, _, V) :-
    whites(Mask, W), length(W, NW), length(Mask, N), V is N * N - NW.
slow_value("distinctLengths", _, _, _, Ls, V) :- sort(Ls, D), length(D, V).
slow_value("mostOfOneLength", _, _, _, Ls, V) :-
    aggregate_all(max(N), ( member(L, Ls), aggregate_all(count, member(L, Ls), N) ), V).
slow_value("largestBlockGroup", _, Mask, _, _, V) :-
    length(Mask, N), Last is N - 1, whites(Mask, W),
    findall(R-C, ( between(0, Last, R), between(0, Last, C), \+ memberchk(R-C, W) ), Bs),
    neighbours(Bs, Es), vertices_edges_to_ugraph(Bs, Es, G),
    aggregate_all(max(L), ( member(B, Bs), reachable(B, G, Rs), length(Rs, L) ), V).
slow_value("weakLinks", _, _, Slots, _, V) :-
    findall(I, nth1(I, Slots, _), Is),
    findall(I-J, ( nth1(I, Slots, A), nth1(J, Slots, B), I \== J,
                   once(( member(P, A), memberchk(P, B) )) ), Es),
    aggregate_all(count, ( select(I, Is, Rest),
                           exclude(touches(I), Es, Es1),
                           \+ one_piece(Rest, Es1) ), V).
touches(I, I-_).
touches(I, _-I).

shaped_points(F, P) :-
    (   get_dict(target, F, T) -> P is F.weight * abs(F.value - T)
    ;   get_dict(above, F, T)  -> P is F.weight * max(0, F.value - T)
    ;   P is F.weight * F.value ).


:- begin_tests(gridgen).

% --- AC-GRID-1: every grid obeys the rules, for each checking level ----------
test(whole_pool_is_legal, [forall(member(C, ["full", "half", "half-rounded-down"]))]) :-
    run_small(C, [count(40), pool(40)], Res),
    length(Res.grids, 40),
    atom_string(Checking, C),
    forall(member(G, Res.grids), legal_mask(Checking, 3, G.mask)).

% The search alone, with lint kept out of it: lint must have nothing to reject.
test(search_needs_no_help_from_lint,
     [forall(member(C, [full, half, 'half-rounded-down']))]) :-
    prng(3),
    crosswordsmith_gridgen:search_pool(13, rules(C, 3, 0, inf, inf), 60,
                                       2_000_000_000, Pool, pool),
    forall(member(Rows, Pool), crosswordsmith_gridgen:legal(C, 13, Rows)).

test(limits_are_obeyed) :-
    R = _{name:"lim", size:13,
          rules:_{checking:"half", minLength:4, minSlots:18, maxSlots:22, maxBlocks:60},
          score:[_{feature:"blocks", weight: -1}]},
    gridgen_run(R, [count(20), pool(20)], outcome(Res, pool)),
    length(Res.grids, 20),
    forall(member(G, Res.grids),
           ( legal_mask(half, 4, G.mask), slots(G.mask, Ss), length(Ss, NS),
             between(18, 22, NS), slow_value("blocks", _, G.mask, _, _, B), B =< 60 )).

test(all_three_lattices_are_used) :-
    run_small("half", [count(30), pool(30)], Res),
    findall(R-C, ( member(G, Res.grids), member(R-C, [1-1, 1-0, 0-0]),
                   \+ ( white(G.mask, X-Y), X mod 2 =:= R, Y mod 2 =:= C ) ), Ls),
    sort(Ls, [0-0, 1-0, 1-1]).

% --- AC-GRID-2: repeatable ----------------------------------------------------
test(same_seed_same_result) :-
    run_small("half", [count(5), pool(20), seed(1)], A),
    run_small("half", [count(5), pool(20)], B),
    A =@= B.
test(other_seed_other_grids) :-
    run_small("half", [count(5), pool(20), seed(1)], A),
    run_small("half", [count(5), pool(20), seed(2)], B),
    A.grids \== B.grids, B.seed == 2.

% --- AC-GRID-3: scores and features ------------------------------------------
test(scores_match_an_independent_count,
     [forall(member(F, ['rubrics/cryptic-13.json', 'rubrics/american-15.json']))]) :-
    read_rubric(F, R),
    gridgen_run(R, [count(6), pool(12)], outcome(Res, _)),
    forall(( member(G, Res.grids), member(T, G.features) ),
           ( slow_value(T, G.mask, T.value), shaped_points(T, T.points) )),
    forall(member(G, Res.grids),
           ( aggregate_all(sum(P), ( member(T, G.features), P = T.points ), G.score) )),
    findall(S, ( member(G, Res.grids), S = G.score ), Ss),
    msort(Ss, Up), reverse(Up, Ss).

test(weak_links_on_a_known_grid) :-
    % Two across slots joined only by one down slot (three rows are enough).
    Rows = [0b11111, 0b00100, 0b11111],
    crosswordsmith_gridgen:score_grid(5, [term(weakLinks, 0-5, plain, 1, _{}),
                                          term(largestBlockGroup, 0-5, plain, 1, _{})],
                                      Rows, scored(_, _, _, [W, _])),
    W.value == 1.

% --- AC-GRID-4: distinct, and as varied as asked ------------------------------
test(no_copies_or_transposes) :-
    run_small("half", [count(60), pool(60)], Res),
    findall(K, ( member(G, Res.grids), transposed(G.mask, T), msort([G.mask, T], [K|_]) ), Ks),
    sort(Ks, Us), length(Us, 60).

test(variety_is_enforced) :-
    small_rubric("half", R0),
    R = R0.put(variety, _{minCellDifference:14, maxSameLengths:1}),
    gridgen_run(R, [count(8), pool(80)], outcome(Res, _)),
    findall(M, ( member(G, Res.grids), M = G.mask ), Ms), Ms = [_,_|_],
    forall(( nth1(I, Ms, A), nth1(J, Ms, B), I < J ),
           ( difference(A, B, D1), D1 >= 14, transposed(B, T), difference(A, T, D2), D2 >= 14 )),
    findall(L, ( member(M, Ms), slots(M, S), maplist(length, S, L0), msort(L0, L) ), Ls),
    sort(Ls, Distinct), length(Ls, NL), length(Distinct, NL).

% --- AC-GRID-5: a grid goes straight into fill --------------------------------
test(grid_entry_loads_as_a_stock_grid) :-
    run_small("half", [count(1), pool(5)], Res),
    Res.grids = [G],
    setup_call_cleanup(tmp_file_stream(File, S, [encoding(utf8), extension(json)]),
                       ( json_write_dict(S, G), close(S),
                         stockgrid_load(File, Grid), stockgrid_validate(Grid, V, Fails) ),
                       delete_file(File)),
    V \== 'FAIL', Fails == [].

% --- AC-GRID-6: stopping early -------------------------------------------------
test(budget_stop_keeps_what_was_found) :-
    small_rubric("half", R),
    gridgen_run(R, [count(10), pool(100000), budget(3_000_000)], outcome(Res, Stop)),
    Stop == budget, Res.pool > 0, Res.pool < 100000.
test(impossible_rules_find_nothing) :-
    R = _{name:"no", size:9, rules:_{checking:"half", minSlots:70},
          score:[_{feature:"slots", weight:1}]},
    gridgen_run(R, [budget(2_000_000)], outcome(Res, budget)),
    Res.grids == [], Res.pool == 0.

% --- AC-GRID-7: a bad rubric is refused, naming the place ----------------------
bad_rubric(_{}, rubric).
bad_rubric(_{name:"x", size:10}, size).
bad_rubric(_{name:"x", size:25}, size).
bad_rubric(_{name:"", size:15}, name).
bad_rubric(_{name:"x", size:15, sise:1}, rubric).
bad_rubric(_{name:"x", size:15, rules:_{}}, rules).
bad_rubric(_{name:"x", size:15, rules:_{checking:"most"}}, 'rules.checking').
bad_rubric(_{name:"x", size:15, rules:_{checking:"half", minLength:2}}, 'rules.minLength').
bad_rubric(_{name:"x", size:15, rules:_{checking:"half", maxSlot:3}}, rules).
bad_rubric(_{name:"x", size:15, rules:_{checking:"half", minSlots:9, maxSlots:3}}, 'rules.minSlots').
bad_rubric(_{name:"x", size:15, rules:_{checking:"half"}, score:[]}, score).
bad_rubric(D, Where) :-
    bad_term(T, Where),
    D = _{name:"x", size:15, rules:_{checking:"half"}, score:[T]}.
bad_rubric(_{name:"x", size:15, rules:_{checking:"half"}, score:[_{feature:"slots", weight:1}],
             variety:_{maxSameLengths:0}}, 'variety.maxSameLengths').
bad_term(_{feature:"words", weight:1}, 'score.feature').
bad_term(_{feature:"slots", weight:0.5}, 'score.weight').
bad_term(_{feature:"slots"}, score).
bad_term(_{feature:"slots", weight:1, target:3, above:2}, score).
bad_term(_{feature:"slots", weight:1, minLength:9, maxLength:4}, 'score.minLength').
bad_term(_{feature:"blocks", weight:1, minLength:9}, 'score.minLength/maxLength').

test(bad_rubrics_are_refused, [forall(bad_rubric(D, Where)),
                               throws(error(gridgen_rubric(Where, _), _))]) :-
    gridgen_run(D, [], _).

test(not_json, [throws(error(gridgen_not_json('README.md'), _))]) :-
    gridgen_solve('README.md', []).

% --- AC-GRID-8 (american-15, the slow one, is checked in run_tests.sh) ---------
test(shipped_rubric_gives_ten, [forall(member(F, ['rubrics/cryptic-13.json',
                                                  'rubrics/cryptic-15.json']))]) :-
    read_rubric(F, R),
    gridgen_run(R, [], outcome(Res, pool)),
    length(Res.grids, 10).

% --- determinism tags -----------------------------------------------------------
test(gridgen_run_is_det) :-
    small_rubric("half", R),
    call_cleanup(gridgen_run(R, [count(2), pool(4)], _), Det = true),
    Det == true.
test(gridgen_solve_is_semidet) :-
    with_output_to(string(S),
        ( call_cleanup(gridgen_solve('rubrics/cryptic-13.json', [count(1), pool(2)]), Det = true),
          Det == true )),
    S \== "".
test(gridgen_solve_fails_quietly_on_stdout) :-
    with_output_to(string(S),
        \+ gridgen_solve('rubrics/cryptic-13.json', [count(1), pool(2), budget(1)])),
    S == "".

prng(Seed) :- crosswordsmith_core:prng_seed_state(Seed).

:- end_tests(gridgen).
