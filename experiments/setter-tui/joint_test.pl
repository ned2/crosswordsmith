% swipl joint_test.pl [GRIDS] - does the narrowing ever reject a grid that works?
% Needs the pool, about 3 minutes once: swipl build_pool.pl ../../rubrics/cryptic-15.json 6000
%
% A wrong rejection never shows in the output, so replay finished grids that the
% joint search did not make: fill a pool grid, place its own answers in random
% order, and check after each that the grid's own pattern for every line survives.
% Then again with four of the answers struck from the dictionary, which only pass
% if wanted/4 gives them bits of their own. Limits are set to what each grid has.
:- set_prolog_flag(verbose_load, silent).
:- set_prolog_flag(stack_limit, 4_000_000_000).
:- prolog_load_context(directory, D), atom_concat(D, '/../../load.pl', L), consult(L),
   assertz(here(D)).
:- use_module(joint). :- use_module(match). :- use_module(warm).
:- load_files('data/pool_15', [imports([])]).
:- initialization(( catch(main, E, ( print_message(error, E), halt(1) )) -> halt ; halt(1) )).

main :-
    current_prolog_flag(argv, A), ( A = [X|_], atom_number(X, K) -> true ; K = 60 ),
    here(Dir), atom_concat(Dir, '/data/brit.txt', DF), set_random(seed(4242)),
    warm_dict(DF, Dict), dict_masks(Dict, DM),
    joint_tables(15, [blocks(true)], TabsAny), joint_tables(15, [], TabsNo2x2),
    aggregate_all(max(R), pool_15:pool_grid(R, _, _, _, _), Max),
    findall(Rs, ( between(1, K, I), one_grid(I, Max, Dict, DM, TabsAny, TabsNo2x2, Rs) ), Rss),
    append(Rss, Rs), length(Rss, Used),
    msort(Rs, Sorted), clumped_counts(Sorted, Counts),
    format("~w grids replayed: ~w~n", [Used, Counts]),
    \+ ( member(Name-lost, Rs), Name \== struck_without_bits ).
clumped_counts(L, Cs) :- findall(X-1, member(X, L), Ps), clump(Ps, Cs).
clump([], []).
clump([X-N, X-M|T], Cs) :- !, K is N + M, clump([X-K|T], Cs).
clump([P|T], [P|Cs]) :- clump(T, Cs).

one_grid(I, Max, Dict, DM, TabsAny, TabsNo2x2, Results) :-
    random_between(1, Max, R), pool_15:pool_grid(R, _, Mask, _, _),
    warm_fill(Dict, Mask, [], [budget(20_000_000), seed(I)], filled, Words),
    member(DR-DC, [1-1, 1-0, 0-0]), lattice_black(Mask, DR, DC), !,
    ( solid(Mask) -> Tabs = TabsAny ; Tabs = TabsNo2x2 ),
    touching(15, Mask, T), length(Words, NS), Lim = lim(T, NS, NS, ticks(0)),
    joint:new_state(Tabs, DM, Lim, DR-DC, St0),
    own_patterns(St0, Words, Own),
    \+ memberchk(outside, Own),                       % over N//3 blacks in a column: not in the tables
    findall(W, member(word(_, _, _, W), Words), Texts),
    random_permutation(Texts, Shuf), length(Struck, 4), append(Struck, _, Shuf),
    strike(Struck, DM, DMs),
    findall(N-O, ( member(N-DM1-Tx, [plain-DM-[], struck_with_bits-DMs-Struck]), between(1, 3, _),
                   joint:wanted(Tx, DM1, DM2, _), replay(Tabs, DM2, Lim, DR-DC, Words, Own, O) ), Rs1),
    ( replay_free(Tabs, DMs, Lim, DR-DC, Words, Struck, Own, O2) -> true ; O2 = lost ),
    Results = [struck_without_bits-O2|Rs1].

replay(Tabs, DM, Lim, Lat, Words, Own, Outcome) :-
    joint:new_state(Tabs, DM, Lim, Lat, St), random_permutation(Words, Order),
    ( joint:within_limits(St), survive(Own, St), steps(Order, St, Own) -> Outcome = kept ; Outcome = lost ).
% The same without own bits: only the answers still in the dictionary are placed.
replay_free(Tabs, DM, Lim, Lat, Words, Struck, Own, Outcome) :-
    exclude(is_struck(Struck), Words, Rest), replay(Tabs, DM, Lim, Lat, Rest, Own, Outcome).
is_struck(S, word(_, _, _, W)) :- memberchk(W, S).

steps([], _, _).
steps([word(D, R, C, T)|Ws], St, Own) :-
    arg(10, St, DM), joint:wanted([T], DM, _, [W]),
    joint:side(D, St, _, _, Tab, _, _), arg(2, Tab, Segs), atom_length(T, L),
    ( D == across -> I = R, S0 = C ; I = C, S0 = R ), once(arg(S, Segs, S0-L)),
    joint:places(St, W, Os), memberchk(o(D, I, S), Os),
    joint:place(St, W, o(D, I, S)), joint:within_limits(St), survive(Own, St),
    steps(Ws, St, Own).
survive(Own, St) :- \+ ( member(D-V-Bit, Own), joint:side(D, St, _, _, _, Doms, _), V1 is V + 1, arg(V1, Doms, Dom), Dom /\ Bit =:= 0 ).

own_patterns(St, Words, Own) :-
    findall(X, ( member(D, [across, down]), joint:side(D, St, _, _, Tab, Doms, _), between(0, 7, V), V1 is V + 1,
                 arg(V1, Doms, Dom), Dom \== dead,
                 findall(S-L, ( member(word(D, R, C, T), Words), ( D == across -> R = V, S = C ; C = V, S = R ),
                                atom_length(T, L) ), P0), sort(P0, P),
                 arg(1, Tab, Pats), ( arg(A, Pats, P) -> Bit is 1 << (A - 1), X = D-V-Bit ; X = outside ) ), Own).
lattice_black(Mask, DR, DC) :-
    \+ ( nth0(R, Mask, S), R mod 2 =:= DR, string_chars(S, Cs), nth0(C, Cs, '.'), C mod 2 =:= DC ).
solid(Mask) :- maplist(string_chars, Mask, Rs), nth0(R, Rs, A), R1 is R + 1, nth0(R1, Rs, B), nth0(C, A, '#'), C1 is C + 1,
    nth0(C1, A, '#'), nth0(C, B, '#'), nth0(C1, B, '#'), !.
strike([], DM, DM).
strike([T|Ts], DM0, DM) :-
    word_info(T, w(_, L, Ls, _)), joint:word_bit(L, Ls, DM0, M),
    DM0 =.. [F|Ls0], nth1(L, Ls0, len(All, Pos), Rest), All1 is All /\ \M,
    Pos =.. [G|Ps], maplist(strike_pos(M), Ps, Ps1), Pos1 =.. [G|Ps1],
    nth1(L, Ls1, len(All1, Pos1), Rest), DM1 =.. [F|Ls1], strike(Ts, DM1, DM).
strike_pos(M, P, P1) :- P =.. [F|Ms], findall(X, ( member(Y, Ms), X is Y /\ \M ), Xs), P1 =.. [F|Xs].
