% c1.pl - swap three calls in the loaded engine for the C versions in place.c.
% Loaded by prolog/p0.pl when C1 is set in the environment. No engine file changes.
:- prolog_load_context(directory, D), atom_concat(D, '/../../bin/place.so', So),
   crosswordsmith_layout_search:load_foreign_library(So).

swap(PI, Clauses) :-
    M = crosswordsmith_layout_search,
    abolish(M:PI),
    forall(member(C, Clauses), assertz(M:C)),
    M:compile_predicates([PI]).

:- swap(recount/5, [
    (recount(word(ID, _, Letters, Len), Sources, Win, LS, Count) :-
        LS = ls(_, W, GS, Counts, Bans, _, _),
        arg(ID, Bans, Banned),
        legal_count(Letters, Len, Sources, W, Win, GS, Banned, Count),
        setarg(ID, Counts, Count))]).
:- swap(try_words/6, [
    (try_words([], Words, Placed, Win, LS, Out) :-
        close_ring(Words, Placed, Win, LS, Out)),
    (try_words([T|Ts], Words, Placed, Win, LS, Out) :-
        T = word(ID, _, Letters, Len),
        LS = ls(_, W, GS, _, Bans, _, _),
        arg(ID, Bans, Banned),
        legal_placements(Letters, Len, Placed, W, Win, GS, Banned, Placements),
        try_placements(Placements, T, Ts, Words, Placed, Win, LS, Out))]).
:- swap(place_loosely/6, [
    (place_loosely([], [], Placed, _Win, _LS, Placed)),
    (place_loosely([T|Ts], [], Placed, Win, LS, Out) :-
        Words = [T|Ts],
        LS = ls(_, W, GS, _, Bans, _, _),
        loose_placements(Words, Placed, W, Win, GS, Bans, Placements),
        try_loosely(Placements, Words, Placed, Win, LS, Out)),
    (place_loosely([T|Ts], [Debt|Debts], Placed, Win, LS, Out) :-
        Words = [T|Ts],
        LS = ls(_, W, GS, _, Bans, _, _),
        member(Tagged, Words),
        Tagged = word(ID, _, Letters, Len),
        covering_placement(Debt, Letters, Len, W, Win, GS, Start, Dir),
        arg(ID, Bans, Banned),
        \+ memberchk(Start-Dir, Banned),
        put_loosely(Tagged, Start, Dir, [Debt|Debts], Words, Placed, Win, LS, Out))]).
