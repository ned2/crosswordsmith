% match.pl - SPIKE: which blank grids can hold the words a setter wants?
%
% A grid holds a set of words if each can go in its own slot of the right
% length with every crossing agreeing. best_match/6 finds, for one grid, a
% placement of as many words as possible.
%
% One word's possible slots are a bitmask. Placing word W in slot S cuts the
% others down at once (forward checking): a word V may keep a slot T that
% crosses S only if its letter there equals W's. Words with the fewest slots
% go first, so most dead ends are cut early.
%
% Holding the words is not enough: a slot between two of them may be left with a
% pattern no dictionary word matches (measured: most grids that hold 8 words
% cannot be filled). So each slot also keeps the set of dictionary words that
% still match its letters, and a placement that empties one is refused, unless a
% wanted word could still go there. With `none` for the dictionary this is off.
%
% A grid is precompiled by grid_shape/3 into
%   shape(NSlots, ByLen, Cross)
%     ByLen   bylen(M1, .., M23): bitmask of the slots of each length
%     Cross   cross(X0, ..): XS = x(Mask, [c(PosInS, T, PosInT), ...]), the
%             slots that cross slot S and where
% and a word by word_info/2 into w(Text, Len, Letters, LetterMasks).

:- module(match, [ grid_shape/3, word_info/2, best_match/6, upper_bound/3, dict_masks/2 ]).

:- use_module(library(aggregate)).
:- use_module(library(apply)).
:- use_module(library(lists)).
:- use_module(library(assoc)).

max_len(23).

%   grid_shape(+Mask, -Shape, -Slots): Slots is [slot(Dir, Row, Col, Len), ...]
%   in slot-number order (0-based rows and columns).
grid_shape(Mask, shape(NS, ByLen, Cross), Slots) :-
    maplist(string_chars, Mask, Rows),
    clpfd_free_transpose(Rows, Cols),
    findall(slot(across, R, C, L), ( nth0(R, Rows, Row), line_slot(Row, C, L) ), As),
    findall(slot(down, R, C, L), ( nth0(C, Cols, Col), line_slot(Col, R, L) ), Ds),
    append(As, Ds, Slots),
    length(Slots, NS),
    max_len(Max),
    findall(M, ( between(1, Max, L),
                 aggregate_all(sum(1 << I), nth0(I, Slots, slot(_, _, _, L)), M) ), Ms),
    compound_name_arguments(ByLen, bylen, Ms),
    findall(x(XM, Cs),
            ( member(S, Slots),
              findall(c(P, T, Q), ( nth0(T, Slots, S2), crosses(S, S2, P, Q) ), Cs),
              foldl([c(_, T1, _), A, B]>>( B is A \/ (1 << T1) ), Cs, 0, XM) ),
            Xs),
    compound_name_arguments(Cross, cross, Xs).

clpfd_free_transpose([[]|_], []) :- !.
clpfd_free_transpose(Rows, [Col|Cols]) :-
    maplist([[H|T], H, T]>>true, Rows, Col, Rest),
    clpfd_free_transpose(Rest, Cols).

line_slot(Line, Start, Len) :-
    append(Before, ['.'|Rest], Line),
    ( Before == [] -> true ; last(Before, '#') ),
    length(Before, Start),
    run_length(Rest, 1, Len),
    Len >= 2.
run_length(['.'|T], N0, N) :- !, N1 is N0 + 1, run_length(T, N1, N).
run_length(_, N, N).

crosses(slot(across, R, C, L), slot(down, R2, C2, L2), P, Q) :-
    P is C2 - C, P >= 0, P < L, Q is R - R2, Q >= 0, Q < L2.
crosses(slot(down, R, C, L), slot(across, R2, C2, L2), P, Q) :-
    crosses(slot(across, R2, C2, L2), slot(down, R, C, L), Q, P).

%   word_info(+Text, -Info): Text is letters A-Z only.
word_info(Text, w(Text, Len, Letters, Masks)) :-
    atom_codes(Text, Codes),
    maplist([Code, I]>>( I is Code - 64 ), Codes, Is),
    length(Is, Len),
    compound_name_arguments(Letters, l, Is),
    findall(M, ( between(1, 26, Ch), aggregate_all(sum(1 << P), nth0(P, Is, Ch), M) ), Ms),
    compound_name_arguments(Masks, m, Ms).

%   upper_bound(+Shape, +Words, -N): no grid can hold more than this, because
%   there are only so many slots of each length. Cheap enough to sort a pool by.
upper_bound(shape(_, ByLen, _), Words, N) :-
    findall(L, member(w(_, L, _, _), Words), Ls0),
    msort(Ls0, Ls),
    clumped(Ls, Counts),
    foldl(bound_len(ByLen), Counts, 0, N).
bound_len(ByLen, L-C, N0, N) :-
    ( arg(L, ByLen, M) -> N is N0 + min(C, popcount(M)) ; N = N0 ).

%   dict_masks(+Dict, -DM): warm.pl's letter masks as nested compounds,
%   DM = dm(len(All, pos(M_A, .., M_Z), ...), ...), so a lookup is three arg/3s.
dict_masks(dict(ByLen, Masks, _), DM) :-
    max_len(Max),
    findall(L, between(1, Max, L), Ls),
    maplist(len_masks(ByLen, Masks), Ls, Args),
    compound_name_arguments(DM, dm, Args).

len_masks(ByLen, Masks, L, len(All, Pos)) :-
    ( get_assoc(L, ByLen, Ws) -> length(Ws, N) ; N = 0 ),
    All is (1 << N) - 1,
    findall(P, ( between(1, L, I),
                 findall(M, ( between(0'A, 0'Z, C), char_code(Ch, C), I0 is I - 1,
                              letter_mask(Masks, L, I0, Ch, M) ), Ms),
                 compound_name_arguments(P, p, Ms) ), Ps),
    compound_name_arguments(Pos, pos, Ps).
letter_mask(Masks, L, I, Ch, M) :-
    ( get_assoc(k(L, I, Ch), Masks, M0) -> M = M0 ; M = 0 ).

%   best_match(+Shape, +Words, +DM, +NodeCap, -Placed, -Count) is det.
%   Placed is [WordIndex-SlotNumber, ...]. The search stops after NodeCap
%   placements, so Count is a lower bound on a hard grid, never an overclaim.
best_match(Shape, Words, DM, Cap, Placed, Count) :-
    Shape = shape(NS, ByLen, Cross),
    findall(v(I, Len, Ls, Ms, D),
            ( nth0(I, Words, w(_, Len, Ls, Ms)), ( arg(Len, ByLen, D) -> true ; D = 0 ) ),
            Vars),
    upper_bound(Shape, Words, Max),
    slot_domains(DM, ByLen, NS, Doms),
    Best = best(0, [], 0),
    ( Max =:= 0 -> true ; search(Vars, ctx(Cross, DM, Doms), [], 0, Max, Cap, Best) -> true ; true ),
    Best = best(Count, Placed, _).

% Doms = doms(L-Dom, ..): slot length and the dictionary words that still fit.
slot_domains(none, _, _, none) :- !.
slot_domains(DM, ByLen, NS, Doms) :-
    functor(Doms, doms, NS),
    forall_len(1, ByLen, DM, Doms).
forall_len(L, ByLen, DM, Doms) :-
    (   arg(L, ByLen, M)
    ->  arg(L, DM, len(All, _)), set_doms(M, L-All, Doms),
        L1 is L + 1, forall_len(L1, ByLen, DM, Doms)
    ;   true ).
set_doms(0, _, _) :- !.
set_doms(M, D, Doms) :-
    S is lsb(M), A is S + 1, arg(A, Doms, D),
    M1 is M xor (1 << S), set_doms(M1, D, Doms).

% Fails when the search space or the cap is used up, succeeds when Max is met.
% Either way the answer is in Best (destructively updated).
search(Vars0, Ctx, Acc, N, Max, Cap, Best) :-
    exclude(no_slot_left, Vars0, Vars),
    arg(1, Best, B0),
    ( N > B0 -> nb_setarg(1, Best, N), nb_setarg(2, Best, Acc) ; true ),
    arg(1, Best, B1),
    (   B1 >= Max -> true
    ;   length(Vars, Left), N + Left > B1,
        fewest(Vars, V, Rest),
        V = v(I, _, Ls, _, D),
        (   slot_in(D, S),
            arg(3, Best, K0), K is K0 + 1, nb_setarg(3, Best, K),
            ( K > Cap -> !, fail ; true ),
            Ctx = ctx(Cross, DM, Doms),
            A is S + 1, arg(A, Cross, X),
            cut_down(Rest, S, X, Ls, Rest1),
            X = x(_, Cs),
            still_fillable(DM, Cs, Ls, Doms, Rest1, Acc),
            N1 is N + 1,
            search(Rest1, Ctx, [I-S|Acc], N1, Max, Cap, Best)
        ;   arg(3, Best, K1), K1 =< Cap,
            search(Rest, Ctx, Acc, N, Max, Cap, Best)      % leave V out
        )
    ).

no_slot_left(v(_, _, _, _, 0)).

% Narrow the dictionary words of every slot crossing the new word (undone on
% backtracking). An empty one is fine only if a wanted word is or may go there.
still_fillable(none, _, _, _, _, _) :- !.
still_fillable(DM, Cs, Ls, Doms, Rest, Acc) :- narrow(Cs, Ls, DM, Doms, Rest, Acc).
narrow([], _, _, _, _, _).
narrow([c(P, T, Q)|Cs], Ls, DM, Doms, Rest, Acc) :-
    A is T + 1, arg(A, Doms, L-D0),
    A1 is P + 1, arg(A1, Ls, Ch),
    arg(L, DM, len(_, Pos)), Q1 is Q + 1, arg(Q1, Pos, PM), arg(Ch, PM, M),
    D is D0 /\ M,
    (   D =\= 0 -> true
    ;   memberchk(_-T, Acc) -> true
    ;   member(v(_, _, _, _, VD), Rest), VD /\ (1 << T) =\= 0 -> true ),
    setarg(A, Doms, L-D),
    narrow(Cs, Ls, DM, Doms, Rest, Acc).

fewest([V|Vs], Best, Rest) :-
    V = v(_, _, _, _, D), C is popcount(D),
    fewest(Vs, V, C, Best, Rest).
fewest([], V, _, V, []).
fewest([V|Vs], B0, C0, Best, [Out|Rest]) :-
    V = v(_, _, _, _, D), C is popcount(D),
    (   C < C0 -> Out = B0, fewest(Vs, V, C, Best, Rest)
    ;   Out = V, fewest(Vs, B0, C0, Best, Rest) ).

slot_in(D, S) :-
    D =\= 0, L is lsb(D),
    ( S = L ; D1 is D xor (1 << L), slot_in(D1, S) ).

cut_down([], _, _, _, []).
cut_down([v(I, Len, Ls, Ms, D0)|Vs], S, X, WLs, [v(I, Len, Ls, Ms, D)|Out]) :-
    X = x(XM, Cs),
    Bit is 1 << S,
    Touch is D0 /\ XM,
    D1 is (D0 \/ Bit) xor Bit,                      % S itself is taken
    (   Touch =:= 0 -> D = D1
    ;   D2 is D1 xor Touch,
        agreeing(Cs, D0, WLs, Ms, D2, D) ),
    cut_down(Vs, S, X, WLs, Out).

agreeing([], _, _, _, D, D).
agreeing([c(P, T, Q)|Cs], D0, WLs, Ms, D1, D) :-
    (   D0 /\ (1 << T) =\= 0,
        A is P + 1, arg(A, WLs, Ch), arg(Ch, Ms, M), M /\ (1 << Q) =\= 0
    ->  D2 is D1 \/ (1 << T)
    ;   D2 = D1 ),
    agreeing(Cs, D0, WLs, Ms, D2, D).
