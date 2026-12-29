% joint.pl - SPIKE: build grids around the wanted words (see JOINT-DESIGN.md).
%
% A 15x15 line that holds answers has at most 246 legal patterns of black
% squares, and symmetry pairs the lines up. So the search keeps, for each pair of
% lines, a bitmask of the patterns still possible, and for each slot a bitmask of
% the dictionary words that still match its letters. Placing a word narrows both.
% The wanted words go in first, then the open lines are drawn, then warm.pl fills.
%
% Looks are hard limits as well as preferences:
%   touching   side-by-side pairs of black squares, at most `touch` in a grid
%   2x2        a solid 2x2 of black is never made (unless blocks(true))
% Slots of 3 or 4 are only discouraged, since a wanted word of 10 or 11 letters often
% leaves room for nothing else beside it on a 15-wide line.
% A grid that cannot hold every word within those limits leaves words out instead.
%
% Names used throughout: D is across|down; a line pair is numbered V = 0..Mid by
% its upper/left line; a line I below the middle is pair N-1-I read backwards
% (Flip = 1). DR/DC are the parities of the dead rows/columns, whose crossings are
% the always-black lattice.

:- module(joint, [ joint_tables/3, joint_search/7, choose_grids/6, touching/3 ]).

:- use_module(library(aggregate)).
:- use_module(library(apply)).
:- use_module(library(lists)).
:- use_module(library(option)).
:- use_module(library(pairs)).
:- use_module(library(random)).
:- use_module(library(json)).
:- use_module(match).
:- use_module(warm).

% --- tables: one per size and dead parity, built once ------------------------
% tab(Pats, Segs, Use, Mirror, Cover, Black, Heavy, Full, Pal, Looks, Touches, Counts)
%   Pats     p(..)  each a list of Start-Len
%   Segs     s(..)  every Start-Len used by some pattern; a slot is an index here
%   Use      u(..)  slot -> patterns using it
%   Mirror   m(..)  slot -> the slot it becomes when the line is read backwards
%   Cover    c(..)  position+1 -> slots covering it
%   Black    b(..)  position+1 -> patterns black there
%   Heavy    h(..)  position+1 -> patterns black there and at a dead neighbour
%   Full/Pal        all patterns / the ones equal to their own mirror image
%   Looks    k(Edge, Inner), each w(..): pattern -> weight
%   Touches  k(Edge, Inner), each [Touch-Patterns, ..] ascending
%   Counts          [SlotCount-Patterns, ..] ascending
% Edge is for the outermost line, which has a lattice on one side only.

%   joint_tables(+N, +Options, -Tables): touch_cost(C), short_cost(C), blocks(Bool),
%   checking(K).
joint_tables(N, Options, tables(N, T0, T1)) :-
    line_table(N, 0, Options, T0),
    line_table(N, 1, Options, T1).

line_table(N, Dead, Options, tab(PatsT, SegsT, UseT, MirT, CovT, BlkT, HvyT, Full, Pal,
                                 k(LookE, LookI), k(TouchE, TouchI), Counts)) :-
    option(checking(Chk), Options, half),
    option(touch_cost(TC), Options, 5), option(short_cost(SC), Options, 16),
    option(blocks(Blocks), Options, false),
    MaxBlack is N // 3,
    findall(P, line_pattern(N, Dead, Chk, MaxBlack, 0, 0, P), Ps0), sort(Ps0, Ps),
    append(Ps, Ss0), sort(Ss0, Ss),
    N1 is N - 1, numlist(0, N1, Qs),
    maplist(mask_where(uses, Ps), Ss, Use),
    maplist(mirror_slot(N, Ss), Ss, Mir),
    maplist(covering(Ss), Qs, Cov),
    maplist(mask_where(black_at, Ps), Qs, Blk),
    (   Blocks == true -> same_length(Qs, Hvy), maplist(=(0), Hvy)
    ;   maplist(mask_where(heavy_at(N, Dead), Ps), Qs, Hvy) ),
    length(Ps, NP), Full is (1 << NP) - 1,
    mask_where(palindrome, Ps, N, Pal),
    maplist(look(N, Dead, 1, TC, SC), Ps, LE), LookE =.. [w|LE],
    maplist(look(N, Dead, 2, TC, SC), Ps, LI), LookI =.. [w|LI],
    maplist(pattern_touching(N, Dead, 1), Ps, TE), by_value(TE, TouchE),
    maplist(pattern_touching(N, Dead, 2), Ps, TI), by_value(TI, TouchI),
    maplist(length, Ps, Ls), by_value(Ls, Counts),
    PatsT =.. [p|Ps], SegsT =.. [s|Ss], UseT =.. [u|Use], MirT =.. [m|Mir],
    CovT =.. [c|Cov], BlkT =.. [b|Blk], HvyT =.. [h|Hvy].

% From position I with K blacks so far: a slot and the black after it, or a black.
line_pattern(N, _, _, Max, I, K, []) :- I >= N, !, K =< Max.
line_pattern(N, Dead, Chk, Max, I, K, Out) :-
    K =< Max, K1 is K + 1,
    (   between(1, N, L), E is I + L, E =< N,
        crosswordsmith_gridgen:slot_ok(Dead, Chk, 3, I, L),
        Out = [I-L|T],
        ( E =:= N -> T = [] ; E1 is E + 1, line_pattern(N, Dead, Chk, Max, E1, K1, T) )
    ;   I1 is I + 1, line_pattern(N, Dead, Chk, Max, I1, K1, Out) ).

%   mask_where(:Test, +Items, +Arg, -Mask): bit I is set if call(Test, ItemI, Arg).
mask_where(Test, Items, Arg, Mask) :-
    aggregate_all(sum(1 << I), ( nth0(I, Items, X), call(Test, X, Arg) ), Mask).
uses(P, S) :- memberchk(S, P).
mirror_slot(N, Ss, S-L, M) :- S1 is N - S - L, ( nth1(M, Ss, S1-L) -> true ; M = 0 ).
covering(Ss, Q, Is) :- findall(I, ( nth1(I, Ss, S-L), S =< Q, Q < S + L ), Is).
black_at(P, Q) :- \+ ( member(S-L, P), S =< Q, Q < S + L ).
heavy_at(N, Dead, P, Q) :-
    Q mod 2 =\= Dead, black_at(P, Q),
    once(( member(X, [-1, 1]), Q1 is Q + X, Q1 >= 0, Q1 < N, black_at(P, Q1) )).
palindrome(P, N) :- findall(S1-L, ( member(S-L, P), S1 is N - S - L ), M0), msort(M0, P).
by_value(Vs, Pairs) :-
    sort(Vs, Us),
    maplist(mask_where(=:=, Vs), Us, Ms), pairs_keys_values(Pairs, Us, Ms).

% The pairs of touching blacks this pattern accounts for: those inside the line,
% and each black at a dead position against the Sides lattice squares beside it.
% Every touching pair in a grid belongs to exactly one line this way.
pattern_touching(N, Dead, Sides, P, T) :-
    N1 is N - 1,
    findall(Q, ( between(0, N1, Q), black_at(P, Q) ), Bs),
    aggregate_all(count, ( member(Q, Bs), Q1 is Q + 1, memberchk(Q1, Bs) ), Inner),
    aggregate_all(count, ( member(Q, Bs), Q mod 2 =:= Dead ), DeadBlacks),
    T is Inner + Sides * DeadBlacks.

% The parts of the rubric that add up line by line, and charges for touching blacks
% and for slots of 3 or 4.
look(N, Dead, Sides, TC, SC, P, W) :-
    length(P, C),
    aggregate_all(count, member(_-3, P), Threes),
    aggregate_all(count, ( member(_-L, P), L =< 4 ), Shorts),
    aggregate_all(count, ( member(_-L, P), L >= 13 ), Longs),
    aggregate_all(count, ( member(_-L, P), L >= 5, L =< 10 ), Good),
    aggregate_all(sum(L), member(_-L, P), White),
    pattern_touching(N, Dead, Sides, P, T),
    W is 5*Good - 15*Threes - 10*Longs - 8*abs(C - 1.9) - 10*(N - White - C + 1) - TC*T - SC*Shorts.

% --- state -------------------------------------------------------------------
% st(N, DR, DC, RowTab, ColTab, RowDoms, ColDoms, RowWords, ColWords, DM, Lim)
%   RowDoms  d(..): pair V+1 -> patterns still possible, or `dead`
%   RowWords m(..): row+1 -> l(..): slot -> dictionary words still matching
%   Lim      lim(MaxTouch, MinSlots, MaxSlots, Ticks)
% Doms and words are changed with setarg/3, so backtracking restores them.

new_state(tables(N, T0, T1), DM, Lim, DR-DC, St) :-
    Mid is N // 2,
    parity_table(DC, T0, T1, RT), parity_table(DR, T0, T1, CT),
    doms(Mid, DR, RT, RD), doms(Mid, DC, CT, CD),
    word_masks(N, RT, DM, RW), word_masks(N, CT, DM, CW),
    St = st(N, DR, DC, RT, CT, RD, CD, RW, CW, DM, Lim).
parity_table(0, T, _, T).
parity_table(1, _, T, T).

doms(Mid, Dead, T, Doms) :-
    arg(8, T, Full), arg(9, T, Pal),
    findall(X, ( between(0, Mid, V),
                 ( V mod 2 =:= Dead -> X = dead ; V =:= Mid -> X = Pal ; X = Full ) ), Xs),
    Doms =.. [d|Xs].
word_masks(N, T, DM, Ms) :-
    arg(2, T, Segs), Segs =.. [_|Ss],
    maplist(all_words(DM), Ss, As),
    findall(X, ( between(1, N, _), X =.. [l|As] ), Xs),
    Ms =.. [m|Xs].

all_words(DM, _-L, A) :- arg(L, DM, len(A, _)).

%   side(D, St, DeadLines, DeadPositions, Tab, Doms, Words)
side(across, st(_, DR, DC, T, _, D, _, W, _, _, _), DR, DC, T, D, W).
side(down,   st(_, DR, DC, _, T, _, D, _, W, _, _), DC, DR, T, D, W).
other(across, down).
other(down, across).

pair_of(I, N, V, Flip) :- Mid is N // 2, ( I =< Mid -> V = I, Flip = 0 ; V is N - 1 - I, Flip = 1 ).
as_pair_slot(0, _, S, S).
as_pair_slot(1, T, S, P) :- arg(4, T, M), arg(S, M, P).
edge_arg(0, Dead, 1) :- Dead =\= 0, !.
edge_arg(_, _, 2).

% --- narrowing ---------------------------------------------------------------

%   narrow(+D, +V, +Keep, +St): only the patterns in Keep remain for the pair.
%   Fails when none does; passes on every square that this settles.
narrow(D, V, Keep, St) :-
    side(D, St, _, Dead, T, Doms, _), A is V + 1,
    arg(A, Doms, X), Y is X /\ Keep,
    (   Y =:= X -> true
    ;   Y =\= 0, setarg(A, Doms, Y),
        arg(1, St, N), arg(6, T, Black), arg(7, T, Heavy), other(D, O), Q is 1 - Dead,
        settled(Q, N, Black, Heavy, X, Y, O, V, St) ).

settled(Q, N, _, _, _, _, _, _, _) :- Q >= N, !.
settled(Q, N, Black, Heavy, X, Y, O, V, St) :-
    A is Q + 1, arg(A, Black, B), YB is Y /\ B,
    (   YB =:= 0
    ->  ( X /\ B =\= 0 -> tell(O, Q, V, white, St) ; true )
    ;   YB =:= Y
    ->  ( X /\ B =\= X -> tell(O, Q, V, black, St) ; true ),
        arg(A, Heavy, H),
        (   Y /\ H =:= Y, X /\ H =\= X
        ->  tell(O, Q, V, light, St)               % both heavy here would make a 2x2
        ;   true )
    ;   true ),
    Q2 is Q + 2,
    settled(Q2, N, Black, Heavy, X, Y, O, V, St).

tell(D, I, P, What, St) :-
    arg(1, St, N), side(D, St, _, _, T, _, _), pair_of(I, N, V, Flip),
    ( Flip =:= 0 -> Q = P ; Q is N - 1 - P ), A is Q + 1,
    allowed(What, A, T, Keep),
    narrow(D, V, Keep, St).
allowed(black, A, T, K) :- arg(6, T, Bs), arg(A, Bs, K).
allowed(white, A, T, K) :- arg(6, T, Bs), arg(A, Bs, B), arg(8, T, F), K is F xor B.
allowed(light, A, T, K) :- arg(7, T, Hs), arg(A, Hs, H), arg(8, T, F), K is F xor H.

%   letter(+D, +I, +Q, +Ch, +St): letter number Ch stands at position Q of line I.
%   Patterns with a slot that no dictionary word can fill any more are dropped.
letter(D, I, Q, Ch, St) :-
    arg(1, St, N), arg(10, St, DM), side(D, St, _, _, T, Doms, Ws),
    pair_of(I, N, V, Flip), V1 is V + 1, arg(V1, Doms, Dom),
    A is Q + 1, arg(5, T, Cov), arg(A, Cov, Slots),
    I1 is I + 1, arg(I1, Ws, W),
    letter_slots(Slots, Q, Ch, Flip, T, Dom, W, DM, 0, Kill),
    ( Kill =:= 0 -> true ; arg(8, T, Full), Keep is Full /\ \Kill, narrow(D, V, Keep, St) ).

letter_slots([], _, _, _, _, _, _, _, K, K).
letter_slots([S|Ss], Q, Ch, Flip, T, Dom, W, DM, K0, K) :-
    as_pair_slot(Flip, T, S, P), arg(3, T, Use), arg(P, Use, U),
    (   Dom /\ U =:= 0 -> K1 = K0
    ;   arg(2, T, Segs), arg(S, Segs, Start-L), arg(S, W, M0),
        Q1 is Q - Start + 1, letter_mask(DM, L, Q1, Ch, M), M1 is M0 /\ M,
        setarg(S, W, M1),
        ( M1 =:= 0 -> K1 is K0 \/ U ; K1 = K0 ) ),
    letter_slots(Ss, Q, Ch, Flip, T, Dom, W, DM, K1, K).
letter_mask(DM, L, Q1, Ch, M) :- arg(L, DM, len(_, Pos)), arg(Q1, Pos, P), arg(Ch, P, M).

%   within_limits(+St): the least touching still possible is allowed; patterns
%   that would break the limit even with every other line at its best are dropped.
within_limits(St) :-
    St = st(N, _, _, _, _, _, _, _, _, _, lim(MaxT, MinS, MaxS, _)),
    findall(b(D, V, Mult, T0, Ts, S0, S1),
            open_or_settled(St, N, D, V, Mult, T0, Ts, S0, S1), Bs),
    add_bounds(Bs, 0, 0, 0, Low, SLo, SHi),
    Slack is MaxT - Low, Slack >= 0, SLo =< MaxS, SHi >= MinS,
    keep_within(Bs, Slack, St).
open_or_settled(St, N, D, V, Mult, T0, Ts, S0, S1) :-
    Mid is N // 2, member(D, [across, down]),
    side(D, St, DeadLines, _, T, Doms, _), between(0, Mid, V), V1 is V + 1,
    arg(V1, Doms, Dom), Dom \== dead,
    ( V =:= Mid -> Mult = 1 ; Mult = 2 ),
    edge_arg(V, DeadLines, E), arg(11, T, K), arg(E, K, TPs),
    findall(X-M, ( member(X-M, TPs), M /\ Dom =\= 0 ), Ts), Ts = [T0-_|_],
    arg(12, T, Cs), findall(C, ( member(C-M, Cs), M /\ Dom =\= 0 ), Os),
    Os = [S0|_], last(Os, S1).
add_bounds([], T, Lo, Hi, T, Lo, Hi).
add_bounds([b(_, _, M, T, _, L, H)|Bs], T0, L0, H0, TS, LS, HS) :-
    T1 is T0 + M*T, L1 is L0 + M*L, H1 is H0 + M*H, add_bounds(Bs, T1, L1, H1, TS, LS, HS).

keep_within([], _, _).
keep_within([b(D, V, Mult, T0, Ts, _, _)|Bs], Slack, St) :-
    (   last(Ts, Tm-_), Mult*(Tm - T0) =< Slack -> true
    ;   aggregate_all(bag(M), ( member(T-M, Ts), Mult*(T - T0) =< Slack ), Ms),
        foldl(or, Ms, 0, Keep),
        narrow(D, V, Keep, St) ),
    keep_within(Bs, Slack, St).

% --- wanted words ------------------------------------------------------------
% wd(Text, Len, Letters, Mask): Mask is the word's own bit in its length's masks.

%   wanted(+Texts, +DM0, -DM, -Words): a word the dictionary lacks gets a new bit.
wanted([], DM, DM, []).
wanted([T|Ts], DM0, DM, [wd(T, L, Ls, M)|Ws]) :-
    word_info(T, w(_, L, Ls, _)),
    word_bit(L, Ls, DM0, M0),
    ( M0 =\= 0 -> M = M0, DM1 = DM0 ; add_bit(L, Ls, DM0, M, DM1) ),
    wanted(Ts, DM1, DM, Ws).
word_bit(L, Ls, DM, M) :-
    arg(L, DM, len(All, _)), Ls =.. [_|Cs],
    foldl(and_letter(DM, L), Cs, 1-All, _-M).
and_letter(DM, L, C, I-A, I1-B) :- letter_mask(DM, L, I, C, X), B is A /\ X, I1 is I + 1.
add_bit(L, Ls, DM0, Bit, DM) :-
    DM0 =.. [F|Lens0], nth1(L, Lens0, len(All, Pos), Rest),
    ( All =:= 0 -> Bit = 1 ; Bit is 1 << (msb(All) + 1) ), All1 is All \/ Bit,
    Pos =.. [G|Ps], Ls =.. [_|Cs],
    maplist(add_letter(Bit), Ps, Cs, Ps1),
    Pos1 =.. [G|Ps1], nth1(L, Lens, len(All1, Pos1), Rest), DM =.. [F|Lens].
add_letter(Bit, P, C, P1) :-
    P =.. [F|Ms], nth1(C, Ms, X, Rest), Y is X \/ Bit, nth1(C, Ms1, Y, Rest), P1 =.. [F|Ms1].

places(St, wd(_, L, _, M), Os) :- findall(o(D, I, S), place_for(St, L, M, D, I, S), Os).
place_for(St, L, M, D, I, S) :-
    arg(1, St, N), N1 is N - 1, member(D, [across, down]),
    side(D, St, DeadLines, _, T, Doms, Ws), arg(2, T, Segs), arg(3, T, Use), arg(4, T, Mir),
    findall(X-Y, ( arg(X, Segs, _-L), arg(X, Mir, Y) ), Ss), Ss \== [],
    between(0, N1, I), I mod 2 =\= DeadLines,
    pair_of(I, N, V, Flip), V1 is V + 1, arg(V1, Doms, Dom), I1 is I + 1, arg(I1, Ws, W),
    member(S-SM, Ss), ( Flip =:= 0 -> P = S ; P = SM ),
    arg(P, Use, U), Dom /\ U =\= 0, arg(S, W, WM), WM /\ M =\= 0.

place(St, wd(_, L, Ls, M), o(D, I, S)) :-
    arg(1, St, N), side(D, St, _, DeadPos, T, _, Ws), pair_of(I, N, V, Flip),
    as_pair_slot(Flip, T, S, P), arg(3, T, Use), arg(P, Use, U),
    I1 is I + 1, arg(I1, Ws, W), setarg(S, W, M),
    narrow(D, V, U, St),
    arg(2, T, Segs), arg(S, Segs, Start-_), other(D, O),
    cross_letters(1, L, Start, DeadPos, O, I, Ls, St).
cross_letters(K, L, _, _, _, _, _, _) :- K > L, !.
cross_letters(K, L, Start, Dead, O, I, Ls, St) :-
    C is Start + K - 1,
    ( C mod 2 =\= Dead -> arg(K, Ls, Ch), letter(O, C, I, Ch, St) ; true ),
    K1 is K + 1, cross_letters(K1, L, Start, Dead, O, I, Ls, St).

tick(St) :- arg(11, St, Lim), arg(4, Lim, Ticks), arg(1, Ticks, T), T > 0, T1 is T - 1, nb_setarg(1, Ticks, T1).
set_ticks(St, T) :- arg(11, St, Lim), arg(4, Lim, Ticks), nb_setarg(1, Ticks, T).

%   place_all(+Words, +St, -Placed): the word with fewest places first; its places
%   are sampled, and tried in order of how good the rest of the grid can still look.
place_all([], _, []) :- !.
place_all(Words, St, [W-O|Placed]) :-
    findall(C-W1-Os, ( member(W1, Words), places(St, W1, Os), length(Os, C) ), Cs),
    \+ memberchk(0-_-_, Cs),
    msort(Cs, [_-W-All|_]), selectchk(W, Words, Rest),
    random_permutation(All, Shuffled),
    ( length(Try, 12), append(Try, _, Shuffled) -> true ; Try = Shuffled ),
    findall(Neg-O1, ( member(O1, Try), room_after(St, W, O1, R), Neg is -R ), Rs0),
    keysort(Rs0, Rs), member(_-O, Rs),
    tick(St), place(St, W, O), within_limits(St),
    place_all(Rest, St, Placed).

% How good the remaining patterns are: log-sum of their weights, over the lines.
room_after(St, W, O, R) :-
    copy_result(( place(St, W, O), within_limits(St), room(St, R0) ), R0, R).
copy_result(Goal, X0, X) :- findall(X0, once(Goal), [X]).
room(St, R) :-
    aggregate_all(sum(X), ( member(D, [across, down]), side(D, St, DeadLines, DeadPos, T, Doms, _),
                            arg(V1, Doms, Dom), Dom \== dead, V is V1 - 1,
                            edge_arg(V, DeadLines, E), soft(T, DeadPos, E, Dom, X) ), R).

:- thread_local soft_cache/4.
temperature(12).
soft(_, Dead, E, Dom, X) :-
    term_hash(Dom, H), Key is (H << 2) \/ (Dead << 1) \/ (E - 1),
    soft_cache(Key, Dom, _, X0), !, X = X0.
soft(T, Dead, E, Dom, X) :-
    arg(10, T, K), arg(E, K, Looks), temperature(Tm),
    soft_sum(Dom, Looks, Tm, 0.0, S), X is log(S),
    term_hash(Dom, H), Key is (H << 2) \/ (Dead << 1) \/ (E - 1),
    assertz(soft_cache(Key, Dom, x, X)).
soft_sum(0, _, _, S, S) :- !.
soft_sum(B, Looks, Tm, S0, S) :-
    P is lsb(B), P1 is P + 1, arg(P1, Looks, W), S1 is S0 + exp(W / Tm),
    B1 is B xor (1 << P), soft_sum(B1, Looks, Tm, S1, S).

% --- completing the lines ----------------------------------------------------

%   complete(+St): settle every open line, fewest patterns first, drawing each at
%   random by looks and by how many words its slots still allow.
complete(St) :-
    findall(C-D-V, ( member(D, [across, down]), side(D, St, _, _, _, Doms, _),
                     arg(V1, Doms, Dom), Dom \== dead, C is popcount(Dom), C > 1, V is V1 - 1 ), Cs),
    (   Cs == [] -> within_limits(St)          % again: its own narrowing may have settled lines
    ;   msort(Cs, [_-D-V|_]), drawable(D, V, St, WPs),
        between(1, 3, _), tick(St), draw(WPs, P), Keep is 1 << P,
        narrow(D, V, Keep, St), within_limits(St), complete(St) ).

drawable(D, V, St, WPs) :-
    arg(1, St, N), side(D, St, DeadLines, _, T, Doms, Ws), V1 is V + 1, arg(V1, Doms, Dom),
    arg(1, T, Pats), arg(2, T, Segs), arg(4, T, Mir), arg(10, T, K),
    edge_arg(V, DeadLines, E), arg(E, K, Looks), temperature(Tm),
    arg(V1, Ws, L1), I2 is N - V, arg(I2, Ws, L2), functor(Segs, _, NS),
    findall(C, ( between(1, NS, S), arg(S, L1, M1), arg(S, Mir, S2),
                 ( S2 =:= 0 -> M2 = M1 ; arg(S2, L2, M2) ),
                 scarcity(M1, C1), scarcity(M2, C2), C is C1 + C2 ), Costs),
    CostT =.. [v|Costs],
    findall(X-P, ( bit_of(Dom, P), P1 is P + 1, arg(P1, Pats, Pat), arg(P1, Looks, Lk),
                   aggregate_all(sum(C), ( member(Seg, Pat), arg(S, Segs, Seg), arg(S, CostT, C) ), Cost),
                   X is Lk / Tm - Cost ), XPs),
    aggregate_all(max(X), member(X-_, XPs), Mx),
    findall(W-P, ( member(X-P, XPs), W is exp(X - Mx) ), WPs).
scarcity(0, 99) :- !.
scarcity(M, C) :- C is 3 / sqrt(popcount(M)).
bit_of(B, P) :- B =\= 0, L is lsb(B), ( P = L ; B1 is B xor (1 << L), bit_of(B1, P) ).
draw(WPs, P) :- aggregate_all(sum(W), member(W-_, WPs), T), X is random_float * T, draw(WPs, X, P).
draw([_-P], _, P) :- !.
draw([W-P0|R], X, P) :- ( X < W -> P = P0 ; X1 is X - W, draw(R, X1, P) ).

% --- a finished grid ---------------------------------------------------------

grid_mask(St, Mask) :-
    arg(1, St, N), N1 is N - 1,
    findall(S, ( between(0, N1, R),
                 findall(Ch, ( between(0, N1, C), ( white(St, R, C) -> Ch = '.' ; Ch = '#' ) ), Cs),
                 string_chars(S, Cs) ), Mask).
white(St, R, C) :- ( white_in(across, R, C, St) -> true ; white_in(down, C, R, St) ).
white_in(D, I, Q, St) :-
    arg(1, St, N), side(D, St, DeadLines, _, T, Doms, _), I mod 2 =\= DeadLines,
    pair_of(I, N, V, Flip), ( Flip =:= 0 -> P = Q ; P is N - 1 - Q ),
    V1 is V + 1, arg(V1, Doms, Dom), P1 is P + 1, arg(6, T, Bs), arg(P1, Bs, B), Dom /\ B =:= 0.

%   touching(+N, +Mask, -T): counted afresh from the squares, not from the tables.
touching(N, Mask, T) :-
    maplist(string_chars, Mask, Rows), N1 is N - 1,
    findall(R-C, ( nth0(R, Rows, Row), nth0(C, Row, '#') ), Bs),
    aggregate_all(count, ( member(R-C, Bs), ( C < N1, R2 = R, C2 is C + 1 ; R < N1, R2 is R + 1, C2 = C ),
                           memberchk(R2-C2, Bs) ), T).

% --- the search --------------------------------------------------------------

%   joint_search(+Dict, +DM, +Tables, +Texts, +Options, -Grids, -Stats) is det.
%   Searches for seconds(CPU), or until(Time) by the clock, and returns up to
%   want(K) varied, filled grids, best first (see choose_grids/6).
%     grid(Held, Touching, Score, Mask, Fill)
%   Half the attempts ask for every word (one in six, over 11 words, unless that has
%   worked). The others leave out as few as works; must(Texts) are never left out. rubric(File) scores and spaces them.
%   on_found(Goal) is called with each found/6 as it is made.
joint_search(Dict, DM, Tables, Texts, Options, Grids, Stats) :-
    call_cleanup(search_all(Dict, DM, Tables, Texts, Options, Grids, Stats), forget).

forget :-
    retractall(found(_, _, _, _, _, _)), retractall(seen(_)), retractall(soft_cache(_, _, _, _)).

search_all(Dict, DM0, Tables, Texts, Options, Grids, Stats) :-
    Tables = tables(N, _, _), Usual is 34*N*N // 225,       % 34 touching at 15x15
    option(want(Want), Options, 18),
    option(touch(MaxT), Options, Usual), option(must(Must), Options, []),
    option(seed(Seed), Options, 1), option(rubric(File), Options),
    option(on_found(OnFound), Options, true),
    set_random(seed(Seed)), forget,
    read_rubric(File, Rubric), Rubric = rubric(_, _, rules(Chk, _, MinS, MaxS, _), Terms, _),
    wanted(Texts, DM0, DM, Words),
    partition(must_have(Must), Words, MustW, Free),
    Run = run(Dict, DM, Tables, MustW, Free, lim(MaxT, MinS, MaxS, ticks(0)), Chk, Terms, Texts, OnFound),
    statistics(cputime, T0),
    ( option(until(Clock), Options) -> End = wall(Clock)
    ; option(seconds(Secs), Options, 6), CpuEnd is T0 + Secs, End = cpu(CpuEnd) ),
    ( many(Free) -> length(Free, NFree), K0 is NFree - 9 ; K0 = 1 ),
    Acc = acc([], K0, 0, none, 0),          % see one_attempt/4
    attempts(0, End, T0, Run, Acc),
    findall(found(K, Sc, H, T, M, F), found(K, Sc, H, T, M, F), Found),
    choose_grids(Rubric, Found, Want, [], NF, Grids),
    arg(4, Acc, First), statistics(cputime, T1), Used is T1 - T0,
    nb_getval(joint_tries, Tries),
    Stats = stats(Tries, NF, First, Used).

%   choose_grids(+Rubric, +Found, +Want, +Shown, -Count, -Grids) is det.
%   The best Want of the found/6 terms: most words, then fewest touching pairs
%   and short answers (see blemishes/3), then the rubric's score. Each differs from the ones before it, and from the masks in
%   Shown, by as much as the rubric asks. Count is the number of found/6 terms.
choose_grids(rubric(_, N, rules(Chk, _, _, _, _), Terms, Variety), Found, Want, Shown, Count, Grids) :-
    length(Found, Count),
    findall(K-Sc, member(found(K, Sc, _, _, _, _), Found), Ks0), keysort(Ks0, Ks), pairs_values(Ks, Scored),
    maplist(taken(N, Terms), Shown, Taken),
    crosswordsmith_gridgen:choose_varied(Scored, Want, N, Chk, Variety, Taken, Chosen),
    findall(grid(H, T, S, Mask, Fill),
            ( member(Sc, Chosen), Sc = scored(Neg, _, _, _), S is -Neg,
              memberchk(found(_, Sc, H, T, Mask, Fill), Found) ), Grids).
taken(N, Terms, Mask, taken(Rows, Cols, Lengths)) :-
    mask_rows(Mask, Rows), crosswordsmith_gridgen:transpose_rows(N, Rows, Cols),
    crosswordsmith_gridgen:score_grid(N, Terms, Rows, scored(_, _, Lengths, _)).

must_have(Must, wd(T, _, _, _)) :- memberchk(T, Must).
or(M, A, B) :- B is A \/ M.

read_rubric(File, Rubric) :-
    setup_call_cleanup(open(File, read, S), json:json_read_dict(S, D), close(S)),
    crosswordsmith_gridgen:parse_rubric(D, Rubric).

attempts(I, End, T0, Run, Acc) :-
    nb_setval(joint_tries, I),
    (   time_up(End) -> true
    ;   ( one_attempt(I, T0, Run, Acc) -> true ; true ),
        I1 is I + 1, attempts(I1, End, T0, Run, Acc) ).

time_up(cpu(End)) :- statistics(cputime, T), T >= End.
time_up(wall(End)) :- get_time(T), T >= End.

%   Acc = acc(Log, K, Fails, First, Full): Log is the words left out of grids that
%   worked. K is how many words to leave out, with Fails failures in a row there,
%   or `works`. First is the time of the first grid, Full the full grids so far.
one_attempt(I, T0, Run, Acc) :-
    Run = run(_, DM, Tables, Must, Free, Lim, _, _, _, OnFound),
    Acc = acc(_, K, Fails, _, Full),
    (   ( ( Full > 0 ; \+ many(Free) ) -> I mod 2 =:= 0 ; I mod 6 =:= 0 ) -> Omit = 0
    ;   Fails == works, K > 1, maybe(0.3) -> Omit is K - 1        % can one more word go in?
    ;   Omit = K ),
    leave_out(Omit, Free, Acc, Out),
    subtract(Free, Out, In), append(Must, In, Words),
    findall(F, attempt(Tables, DM, Lim, Words, Run, F), Fs),
    maplist(assertz, Fs),
    ( OnFound == true -> true ; forall(member(F1, Fs), call(OnFound, F1)) ),
    ( Fs = [_|_], arg(4, Acc, none) -> statistics(cputime, T), First is T - T0, nb_setarg(4, Acc, First) ; true ),
    note(Fs, Omit, Out, Free, Acc).

:- thread_local found/6, seen/1.

% Omit words at random, but favour the omissions that have led to grids.
leave_out(0, _, _, []) :- !.
leave_out(K, Free, Acc, [W|Ws]) :-
    Free \== [], arg(1, Acc, Log),
    findall(X-W1, ( member(W1, Free), W1 = wd(T, L, _, _),
                    aggregate_all(count, member(T, Log), C),
                    ( L >= 12 -> Long = 4 ; Long = 0 ), X is 1 + 2*min(C, 10) + Long ), WPs),
    draw(WPs, W), selectchk(W, Free, Rest), K1 is K - 1, leave_out(K1, Rest, Acc, Ws).
many(Free) :- length(Free, L), L > 11.              % holding them all is then out of reach

note([], 0, _, _, _) :- !.
note([_|_], 0, _, _, Acc) :- !, arg(5, Acc, C), C1 is C + 1, nb_setarg(5, Acc, C1).
note([_|_], Omit, Out, _, Acc) :- !,
    arg(1, Acc, L0), findall(T, member(wd(T, _, _, _), Out), Ts), append(Ts, L0, L),
    nb_setarg(1, Acc, L), nb_setarg(2, Acc, Omit), nb_setarg(3, Acc, works).
note([], Omit, _, Free, Acc) :-
    arg(2, Acc, K), arg(3, Acc, C),
    (   ( Omit < K ; C == works ) -> true
    ;   ( many(Free) -> C < 3 ; C < 9 ) -> C1 is C + 1, nb_setarg(3, Acc, C1)
    ;   length(Free, Mx), K1 is min(Mx, K + 1),
        nb_setarg(2, Acc, K1), nb_setarg(3, Acc, 0) ).

%   attempt(..., -Found) is nondet: one placement of Words, several completions.
attempt(Tables, DM, Lim, Words, Run, Found) :-
    Tables = tables(N, _, _),
    random_member(Lattice, [1-1, 1-1, 1-1, 1-1, 1-0, 0-0]),
    new_state(Tables, DM, Lim, Lattice, St), set_ticks(St, 60),
    once(( within_limits(St), place_all(Words, St, Placed) )),
    between(1, 5, _),
    set_ticks(St, 40),
    copy_result(( complete(St), grid_mask(St, M) ), M, Mask),
    mask_rows(Mask, Rows),
    crosswordsmith_gridgen:canonical(N, Rows, Key), \+ seen(Key), assertz(seen(Key)),
    Run = run(Dict, _, _, _, _, _, Chk, Terms, Texts, _),
    crosswordsmith_gridgen:connected(N, Rows),
    crosswordsmith_gridgen:score_grid(N, Terms, Rows, Scored),
    crosswordsmith_gridgen:legal(Chk, N, Rows),
    maplist(lock(St), Placed, Locks),
    warm_fill(Dict, Mask, Locks, [budget(5_000_000)], filled, Fill),
    aggregate_all(count, ( member(word(_, _, _, X), Fill), memberchk(X, Texts) ), Held),  % the fill may add one
    touching(N, Mask, T), blemishes(T, Fill, B), Scored = scored(Neg, _, _, _),
    Found = found(k(LessHeld, B, Neg), Scored, Held, T, Mask, Fill), LessHeld is -Held.

%   An answer of 3 or 4 letters counts as much as three touching pairs.
blemishes(T, Fill, B) :-
    aggregate_all(count, ( member(word(_, _, _, X), Fill), atom_length(X, L), L =< 4 ), Shorts),
    B is T + 3*Shorts.

lock(St, wd(T, _, _, _)-o(D, I, S), word(D, R, C, T)) :-
    side(D, St, _, _, Tab, _, _), arg(2, Tab, Segs), arg(S, Segs, Start-_),
    ( D == across -> R = I, C = Start ; R = Start, C = I ).

% gridgen's rows: bit C is set where column C is white.
mask_rows(Mask, Rows) :- maplist(row_bits, Mask, Rows).
row_bits(S, W) :-
    string_chars(S, Cs), aggregate_all(sum(1 << C), nth0(C, Cs, '.'), W).
