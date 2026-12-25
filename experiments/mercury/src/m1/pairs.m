% pairs.m - where two words can cross (pair_crossings/3 in core.pl), computed once
% per pair of words and request. One term per crossing, as in Prolog.
:- module pairs.
:- interface.
:- import_module char, list.
:- type memo.
:- type crossing ---> x(int, int).              % position in placed word, in new word
:- func new_memo(int) = memo.
    % crossings(Memo, New, NewLetters, Placed, PlacedLetters): for each distinct
    % shared letter in the new word's order, placed position ascending, then new
    % position ascending.
:- func crossings(memo, int, list(char), int, list(char)) = list(crossing).

:- implementation.
:- import_module array, int, maybe.
:- type memo ---> memo(int, array(maybe(list(crossing)))).

    % The table is filled in place, so each request must get its own: the foreign
    % copy keeps the compiler from sharing one.
new_memo(K) = memo(K, fresh(T)) :- array.init((K + 1) * (K + 1), no, T).

:- pragma foreign_decl("C", "#include ""mercury_library_types.h""").
:- func fresh(array(T)::array_di) = (array(T)::out) is det.
:- pragma foreign_proc("C", fresh(A::array_di) = (B::out),
    [promise_pure, will_not_call_mercury, thread_safe], "B = A;").
:- semipure pred peek(array(T)::in, int::in, T::out) is det.
:- pragma foreign_proc("C", peek(A::in, I::in, X::out),
    [promise_semipure, will_not_call_mercury, thread_safe, will_not_modify_trail],
    "X = ((MR_ArrayType *) A)->elements[I];").
:- impure pred poke(array(T)::in, int::in, T::in) is det.
:- pragma foreign_proc("C", poke(A::in, I::in, X::in),
    [will_not_call_mercury, thread_safe, will_not_modify_trail],
    "((MR_ArrayType *) A)->elements[I] = X;").

crossings(memo(K, Table), New, NewLs, Placed, PlacedLs) = Xs :-
    promise_pure (
        Slot = New * (K + 1) + Placed,
        semipure peek(Table, Slot, Old),
        (
            Old = yes(Xs)
        ;
            Old = no,
            compute_crossings(NewLs, PlacedLs, Xs),
            impure poke(Table, Slot, yes(Xs))
        )
    ).

:- pred compute_crossings(list(char)::in, list(char)::in, list(crossing)::out) is det.
compute_crossings(NewLs, PlacedLs, Xs) :-
    Vals = list.remove_dups(list.filter((pred(L::in) is semidet :- list.member(L, PlacedLs)), NewLs)),
    Xs = list.condense(list.map((func(V) = Ys :-
        PPs = positions(V, PlacedLs, 1),
        Ps = positions(V, NewLs, 1),
        Ys = list.condense(list.map((func(PP) = list.map((func(P) = x(PP, P)), Ps)), PPs))), Vals)).

:- func positions(char, list(char), int) = list(int).
positions(_, [], _) = [].
positions(V, [L | Ls], I) = Is :-
    Is0 = positions(V, Ls, I + 1),
    ( if L = V then Is = [I | Is0] else Is = Is0 ).
