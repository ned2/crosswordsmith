% search.m (M1) - layout_search.pl, predicate for predicate, as nondeterministic
% Mercury. Prolog's logic-variable grid becomes a `store`, whose implementation
% (persistent tree, copied array, trailed array) is chosen at link time.
:- module search.
:- interface.
:- import_module base.
:- import_module bool, io, list.

:- type layout.
:- type outcome ---> placed(layout) ; node_limit ; exhausted.

:- pred search_layout(problem::in, int::in, int::in, max_nodes::in, bool::in,
    outcome::out, int::out, io::di, io::uo) is det.
    % Every layout (first word first): how many, and how many placements on the grid.
:- pred enumerate(problem::in, int::in, int::out, int::out, io::di, io::uo) is det.

:- func triples(layout) = list(triple).
:- func reward(problem, int, layout) = int.
:- implementation.
:- import_module cells, pairs.
:- import_module char, exception, int, maybe, require, solutions, univ.

:- type layout == list(pw).
:- type pw ---> pw(pw_id :: int, pw_letters :: list(char), pw_cells :: list(int),
                   pw_dir :: dir, pw_len :: int, pw_start :: int, pw_end :: int).
:- type word ---> word(w_id :: int, w_letters :: list(char), w_len :: int).
:- type win ---> win(int, int, int, int).
:- type at ---> at(int, dir).
:- type loose ---> loose(int, int, dir).
:- type debt ---> debt(int, int).

    % What ls/7 holds that never changes, and what the search updates.
:- type ls ---> ls(ls_n :: int, ls_w :: int, ls_limit :: max_nodes, ls_shuffle :: bool, ls_memo :: memo).
:- type st ---> st(st_lg :: store(int), st_bg :: store(int),
                   st_counts :: store(int), st_bans :: store(list(at))).
    % Cells: 0 = empty, else the letter. Boundary cells: 0 = no, 1 = yes.
    % Counts: -1 = not counted yet.

:- type stop ---> stop.

%---------------------------------------------------------------------------%

search_layout(Prob, First, N, Limit, Shuffle, Res, Nodes, !IO) :-
    promise_pure (
        impure reset_nodes,
        promise_equivalent_solutions [R] (
            try((pred(Out::out) is det :-
                promise_pure ( promise_equivalent_solutions [Out] (
                    if impure layout_from(Prob, First, N, Limit, Shuffle, L)
                    then Out = placed(L) else Out = exhausted
                ))), R)
        ),
        ( R = succeeded(Res)
        ; R = exception(E),
          ( if univ_to_type(E, stop) then Res = node_limit else rethrow(R) )
        ),
        semipure get_nodes(Nodes)
    ).

enumerate(Prob, N, Layouts, Placements, !IO) :-
    promise_pure (
        impure reset_nodes,
        promise_equivalent_solutions [Layouts, Placements] (
            unsorted_aggregate2(
                (pred(L::out) is nondet :- promise_pure (impure layout_from(Prob, 1, N, unlimited, no, L))),
                (pred(L::in, A0::in, A0 + 1::out, P0::in, P::out) is det :-
                    P = P0 + placement_count(L, N),
                    trace [compile_time(flag("digest")), io(!TIO)] hash_layout(triples(L), !TIO)),
                0, Layouts, 0, Placements)
        )
    ).

:- impure pred layout_from(problem::in, int::in, int::in, max_nodes::in, bool::in, layout::out) is nondet.
layout_from(problem(Entries, Memo), First, N, Limit, Shuffle, OnGrid) :-
    list.det_index1(Entries, First, entry(_, Letters, Len)),
    Len =< N,
    W = 2*N + 1,
    Start = N*W + N + 1,
    fill(Letters, Start, across, W, new(W*W, 0), LG, new(W*W, 0), BG, Cells, End),
    PW = pw(First, Letters, Cells, across, Len, Start, End),
    Win = win(W + 1, 2*N*W, Len, 2*N - 1),
    K = list.length(Entries),
    St = st(LG, BG, new(K, -1), new(K, [])),
    Rest = list.filter_map((func(entry(I, Ls, Ln)) = word(I, Ls, Ln) is semidet :- I \= First), Entries),
    impure place_all(Rest, [PW], Win, St, ls(N, W, Limit, Shuffle, Memo), Placed),
    OnGrid = layout_on_grid(Placed, W, N).

%---------------------------------------------------------------------------%
% The search.

:- impure pred place_all(list(word)::in, list(pw)::in, win::in, st::in, ls::in, list(pw)::out) is nondet.
place_all([], Placed, _, _, _, Placed).
place_all(Words @ [_ | _], Placed, Win, St0, LS, Out) :-
    impure count_node(LS ^ ls_limit),
    fork(St0 ^ st_counts, Counts0),
    refresh_counts(Words, Placed, Win, St0, LS, Counts0, Counts, Ones, Twos),
    trace [compile_time(flag("digest")), io(!IO)] hash_node(ids(Ones), ids(Twos), !IO),
    impure order_words(LS ^ ls_shuffle, Ones, Twos, Ordered),
    impure try_words(Ordered, Words, Placed, Win, (St0 ^ st_counts := Counts), LS, Out).

:- impure pred count_node(max_nodes::in) is det.
count_node(Limit) :-
    semipure get_nodes(N0),
    ( if Limit = nodes(Max), N0 >= Max then throw(stop) else impure add_node ).

:- impure pred order_words(bool::in, list(word)::in, list(word)::in, list(word)::out) is det.
order_words(no, Ones, Twos, Ones ++ Twos).
order_words(yes, Ones0, Twos0, Ordered) :-
    impure seeded_permutation(Ones0, Ones),
    impure seeded_permutation(Twos0, Twos),
    Ordered = Ones ++ Twos.

:- impure pred try_words(list(word)::in, list(word)::in, list(pw)::in, win::in, st::in, ls::in,
    list(pw)::out) is nondet.
try_words([], Words, Placed, Win, St, LS, Out) :-
    impure close_ring(Words, Placed, Win, St, LS, Out).
try_words([T | Ts], Words, Placed, Win, St, LS, Out) :-
    find_all(legal_placement(T, Placed, Win, St, LS), Placements),
    impure try_placements(Placements, T, Ts, Words, Placed, Win, St, LS, Out).

:- impure pred try_placements(list(at)::in, word::in, list(word)::in, list(word)::in, list(pw)::in,
    win::in, st::in, ls::in, list(pw)::out) is nondet.
try_placements([], _, Ts, Words, Placed, Win, St, LS, Out) :-
    impure try_words(Ts, Words, Placed, Win, St, LS, Out).
try_placements([At | Rest], T, Ts, Words, Placed, Win, St, LS, Out) :-
    T = word(ID, Letters, Len),
    (
        At = at(Start, Dir),
        place(ID, Letters, Len, Start, Dir, LS, St, St1, Win, Win1, PW),
        impure place_all(remove_word(Words, ID), [PW | Placed], Win1, St1, LS, Out)
    ;
        impure try_placements(Rest, T, Ts, Words, Placed, Win, ban(ID, At, St), LS, Out)
    ).

:- pred place(int::in, list(char)::in, int::in, int::in, dir::in, ls::in, st::in, st::out,
    win::in, win::out, pw::out) is det.
place(ID, Letters, Len, Start, Dir, LS, St, St1, Win, Win1,
        pw(ID, Letters, Cells, Dir, Len, Start, End)) :-
    LS = ls(N, W, _, _, _),
    fork(St ^ st_lg, LG0),
    fork(St ^ st_bg, BG0),
    fill(Letters, Start, Dir, W, LG0, LG, BG0, BG, Cells, End),
    St1 = st(LG, BG, St ^ st_counts, St ^ st_bans),
    narrow_window(Dir, Start, Len, N, W, Win, Win1),
    trace [compile_time(flag("digest")), io(!IO)] hash_place(ID, Start, Dir, !IO).

:- func ban(int, at, st) = st.
ban(ID, At, St) = (St ^ st_bans := Bans) :-
    fork(St ^ st_bans, Bans0),
    put(ID, [At | get(Bans0, ID)], Bans0, Bans).

:- func remove_word(list(word), int) = list(word).
remove_word([], _) = [].
remove_word([T | Ts], ID) = ( if T ^ w_id = ID then Ts else [T | remove_word(Ts, ID)] ).

:- func ids(list(word)) = list(int).
ids(Ts) = list.map((func(T) = T ^ w_id), Ts).

    % findall/3 then list_to_set/2: solutions/2 would sort them.
:- pred find_all(pred(T)::in(pred(out) is nondet), list(T)::out) is det.
find_all(P, Xs) :-
    promise_equivalent_solutions [Rev] unsorted_aggregate(P, list.cons, [], Rev),
    list.remove_dups(list.reverse(Rev), Xs).

%---------------------------------------------------------------------------%
% Placements and counts.

:- pred legal_placement(word::in, list(pw)::in, win::in, st::in, ls::in, at::out) is nondet.
legal_placement(T, Sources, Win, St, LS, at(Start, Dir)) :-
    crossing_placement(T, Sources, Win, LS, Start, Dir),
    not list.member(at(Start, Dir), get(St ^ st_bans, T ^ w_id)),
    check_word_fits(T ^ w_letters, Start, Dir, LS ^ ls_w, St ^ st_lg, St ^ st_bg).

:- pred crossing_placement(word::in, list(pw)::in, win::in, ls::in, int::out, dir::out) is nondet.
crossing_placement(word(ID, Letters, Len), Sources, Win, LS, Start, Dir) :-
    list.member(PW, Sources),
    list.member(x(PPos, Pos), crossings(LS ^ ls_memo, ID, Letters, PW ^ pw_id, PW ^ pw_letters)),
    crossing_start(PW ^ pw_dir, PW ^ pw_start, PPos, Pos, Len, LS ^ ls_w, Win, Start, Dir).

:- pred crossing_start(dir::in, int::in, int::in, int::in, int::in, int::in, win::in, int::out, dir::out) is semidet.
crossing_start(across, PStart, PPos, Pos, Len, W, Win, Start, down) :-
    Start = PStart + PPos - 1 - W*(Pos - 1),
    in_window(down, Start, Len, W, Win).
crossing_start(down, PStart, PPos, Pos, Len, W, Win, Start, across) :-
    Start = PStart + W*(PPos - 1) - (Pos - 1),
    in_window(across, Start, Len, W, Win).

:- pred in_window(dir::in, int::in, int::in, int::in, win::in) is semidet.
in_window(across, Start, Len, W, win(_, _, Left, Right)) :-
    Col = (Start - 1) mod W,
    Col >= Left,
    Col + Len - 1 =< Right.
in_window(down, Start, Len, W, win(Top, Bottom, _, _)) :-
    Start >= Top,
    Start + W*(Len - 1) =< Bottom.

:- pred narrow_window(dir::in, int::in, int::in, int::in, int::in, win::in, win::out) is det.
narrow_window(across, Start, Len, N, W, win(T, B, L0, R0), win(T, B, L, R)) :-
    Col = (Start - 1) mod W,
    L = int.max(L0, Col + Len - N),
    R = int.min(R0, Col + N - 1).
narrow_window(down, Start, Len, N, W, win(T0, B0, L, R), win(T, B, L, R)) :-
    Row = (Start - 1) // W,
    T = int.max(T0, (Row + Len - N)*W + 1),
    B = int.min(B0, (Row + N)*W).

:- pred check_word_fits(list(char)::in, int::in, dir::in, int::in, store(int)::in, store(int)::in) is semidet.
check_word_fits(Letters, Start, Dir, W, LG, BG) :-
    steps(Dir, W, Step, Side),
    get(LG, Start - Step) = 0,
    check_letters(Letters, Start, Step, Side, LG, BG).

:- pred check_letters(list(char)::in, int::in, int::in, int::in, store(int)::in, store(int)::in) is semidet.
check_letters([], Num, _, _, LG, _) :- get(LG, Num) = 0.
check_letters([L | Ls], Num, Step, Side, LG, BG) :-
    get(BG, Num) = 0,
    Cell = get(LG, Num),
    ( if Cell = 0 then
        get(LG, Num - Side) = 0,
        get(LG, Num + Side) = 0
    else
        Cell = char.to_int(L)
    ),
    check_letters(Ls, Num + Step, Step, Side, LG, BG).

:- pred steps(dir::in, int::in, int::out, int::out) is det.
steps(across, W, 1, W).
steps(down, W, W, 1).

    % Write the letters and mark the cells before and after the word.
:- pred fill(list(char)::in, int::in, dir::in, int::in, store(int)::in, store(int)::out,
    store(int)::in, store(int)::out, list(int)::out, int::out) is det.
fill(Letters, Start, Dir, W, !LG, !BG, Cells, End) :-
    steps(Dir, W, Step, _),
    put(Start - Step, 1, !BG),
    fill_cells(Letters, Start, Step, !LG, Cells, After),
    End = After - Step,
    put(After, 1, !BG).

:- pred fill_cells(list(char)::in, int::in, int::in, store(int)::in, store(int)::out, list(int)::out, int::out) is det.
fill_cells([], Num, _, !LG, [], Num).
fill_cells([L | Ls], Num, Step, !LG, [Num | Cells], After) :-
    put(Num, char.to_int(L), !LG),
    fill_cells(Ls, Num + Step, Step, !LG, Cells, After).

:- pred refresh_counts(list(word)::in, list(pw)::in, win::in, st::in, ls::in,
    store(int)::in, store(int)::out, list(word)::out, list(word)::out) is det.
refresh_counts([], _, _, _, _, !Counts, [], []).
refresh_counts([T | Ts], Placed, Win, St, LS, !Counts, Ones, Twos) :-
    Newest = list.det_head(Placed),
    Old = get(!.Counts, T ^ w_id),
    ( if Old = -1 then
        recount(T, Placed, Win, St, LS, Count, !Counts)
    else if shares_letter(T ^ w_letters, Newest ^ pw_letters) then
        ( if Old = 0 then recount(T, [Newest], Win, St, LS, Count, !Counts)
        else recount(T, Placed, Win, St, LS, Count, !Counts) )
    else
        Count = Old
    ),
    refresh_counts(Ts, Placed, Win, St, LS, !Counts, Ones1, Twos1),
    ( if Count = 0 then Ones = Ones1, Twos = Twos1
    else if Count = 1 then Ones = [T | Ones1], Twos = Twos1
    else Ones = Ones1, Twos = [T | Twos1] ).

:- pred recount(word::in, list(pw)::in, win::in, st::in, ls::in, int::out, store(int)::in, store(int)::out) is det.
recount(T, Sources, Win, St, LS, Count, !Counts) :-
    % count_upto2/2: crossings, not distinct placements.
    promise_equivalent_solutions [Count] (
        do_while(legal_placement(T, Sources, Win, St, LS),
            (pred(_::in, More::out, C0::in, C0 + 1::out) is det :- More = ( if C0 = 0 then yes else no )),
            0, Count)
    ),
    put(T ^ w_id, Count, !Counts).

%---------------------------------------------------------------------------%
% Closing a ring.

:- impure pred close_ring(list(word)::in, list(pw)::in, win::in, st::in, ls::in, list(pw)::out) is nondet.
close_ring(Words, Placed, Win, St, LS, Out) :-
    Words = [_, _ | _],
    impure place_loosely(Words, [], Placed, Win, St, LS, Out),
    impure has_legal_order(Out, LS ^ ls_w).

:- impure pred place_loosely(list(word)::in, list(debt)::in, list(pw)::in, win::in, st::in, ls::in,
    list(pw)::out) is nondet.
place_loosely([], [], Placed, _, _, _, Placed).
place_loosely(Words @ [_ | _], [], Placed, Win, St, LS, Out) :-
    find_all(loose_placement(Words, Placed, Win, St, LS), Placements),
    impure try_loosely(Placements, Words, Placed, Win, St, LS, Out).
place_loosely(Words @ [_ | _], Debts @ [Debt | _], Placed, Win, St, LS, Out) :-
    list.member(T, Words),
    covering_placement(Debt, T, LS ^ ls_w, Win, St ^ st_lg, Start, Dir),
    not list.member(at(Start, Dir), get(St ^ st_bans, T ^ w_id)),
    impure put_loosely(T, Start, Dir, Debts, Words, Placed, Win, St, LS, Out).

:- pred loose_placement(list(word)::in, list(pw)::in, win::in, st::in, ls::in, loose::out) is nondet.
loose_placement(Words, Placed, Win, St, LS, loose(ID, Start, Dir)) :-
    list.member(T, Words),
    T = word(ID, Letters, _),
    crossing_placement(T, Placed, Win, LS, Start, Dir),
    not list.member(at(Start, Dir), get(St ^ st_bans, ID)),
    fits_loosely(Letters, Start, Dir, LS ^ ls_w, St, _, _).

:- impure pred try_loosely(list(loose)::in, list(word)::in, list(pw)::in, win::in, st::in, ls::in,
    list(pw)::out) is nondet.
try_loosely([loose(ID, Start, Dir) | Rest], Words, Placed, Win, St, LS, Out) :-
    (
        T = list.det_head(list.filter((pred(X::in) is semidet :- X ^ w_id = ID), Words)),
        impure put_loosely(T, Start, Dir, [], Words, Placed, Win, St, LS, Out)
    ;
        impure try_loosely(Rest, Words, Placed, Win, ban(ID, at(Start, Dir), St), LS, Out)
    ).

:- impure pred put_loosely(word::in, int::in, dir::in, list(debt)::in, list(word)::in, list(pw)::in,
    win::in, st::in, ls::in, list(pw)::out) is nondet.
put_loosely(word(ID, Letters, Len), Start, Dir, Debts0, Words, Placed, Win, St, LS, Out) :-
    impure count_node(LS ^ ls_limit),
    fits_loosely(Letters, Start, Dir, LS ^ ls_w, St, Cells, NewDebts),
    place(ID, Letters, Len, Start, Dir, LS, St, St1, Win, Win1, PW),
    Debts1 = list.filter((pred(debt(A, B)::in) is semidet :-
        not (list.member(A, Cells), list.member(B, Cells))), Debts0),
    impure place_loosely(remove_word(Words, ID), NewDebts ++ Debts1, [PW | Placed], Win1, St1, LS, Out).

:- pred covering_placement(debt::in, word::in, int::in, win::in, store(int)::in, int::out, dir::out) is nondet.
covering_placement(debt(Cell1, Cell2), word(_, Letters, Len), W, Win, LG, Start, Dir) :-
    Step = Cell2 - Cell1,
    Dir = ( if Step = 1 then across else down ),
    pair_offset(Letters, get(LG, Cell1), get(LG, Cell2), 0, Offset),
    Start = Cell1 - Offset*Step,
    in_window(Dir, Start, Len, W, Win).

:- pred pair_offset(list(char)::in, int::in, int::in, int::in, int::out) is nondet.
pair_offset([A | Ls], L1, L2, I, Offset) :-
    Ls = [B | _],
    (
        char.to_int(A) = L1, char.to_int(B) = L2, Offset = I
    ;
        pair_offset(Ls, L1, L2, I + 1, Offset)
    ).

:- pred fits_loosely(list(char)::in, int::in, dir::in, int::in, st::in, list(int)::out, list(debt)::out) is semidet.
fits_loosely(Letters, Start, Dir, W, St, Cells, Debts) :-
    steps(Dir, W, Step, Side),
    get(St ^ st_lg, Start - Step) = 0,
    loose_cells(Letters, Start, Step, Side, St ^ st_lg, St ^ st_bg, Cells, Debts).

:- pred loose_cells(list(char)::in, int::in, int::in, int::in, store(int)::in, store(int)::in,
    list(int)::out, list(debt)::out) is semidet.
loose_cells([], After, _, _, LG, _, [], []) :- get(LG, After) = 0.
loose_cells([L | Ls], Num, Step, Side, LG, BG, [Num | Cells], Debts) :-
    get(BG, Num) = 0,
    Cell = get(LG, Num),
    ( if Cell = 0 then
        B1 = Num - Side, B2 = Num + Side,
        loose_cells(Ls, Num + Step, Step, Side, LG, BG, Cells, Debts2),
        Debts1 = ( if get(LG, B2) = 0 then Debts2 else [debt(Num, B2) | Debts2] ),
        Debts = ( if get(LG, B1) = 0 then Debts1 else [debt(B1, Num) | Debts1] )
    else
        Cell = char.to_int(L),
        loose_cells(Ls, Num + Step, Step, Side, LG, BG, Cells, Debts)
    ).

    % Sets of leftover words already found to have no legal order. nb_setarg/3 in
    % Prolog, so untrailed here.
:- mutable(seen, list(list(int)), [], ground, [untrailed]).

:- impure pred has_legal_order(list(pw)::in, int::in) is semidet.
has_legal_order(Placed, W) :-
    impure set_seen([]),
    impure legal_order(Placed, yes, W, new(W*W, 0), new(W*W, 0)).

:- impure pred legal_order(list(pw)::in, bool::in, int::in, store(int)::in, store(int)::in) is semidet.
legal_order([], _, _, _, _).
legal_order(Left @ [_ | _], IsFirst, W, LG, BG) :-
    Key = list.map((func(P) = P ^ pw_id), Left),
    semipure get_seen(Dead),
    not list.member(Key, Dead),
    promise_equivalent_solutions [Ok] (
        if
            list.delete(Left, pw(_, Letters, Cells, Dir, _, Start, _), Left1),
            ( IsFirst = yes ; IsFirst = no, crosses(Cells, LG) ),
            check_word_fits(Letters, Start, Dir, W, LG, BG),
            fork(LG, LG0), fork(BG, BG0),
            fill(Letters, Start, Dir, W, LG0, LG1, BG0, BG1, _, _),
            impure legal_order(Left1, no, W, LG1, BG1)
        then Ok = yes
        else Ok = no
    ),
    (
        Ok = yes
    ;
        Ok = no,
        semipure get_seen(Dead1),
        impure set_seen([Key | Dead1]),
        fail
    ).

:- pred crosses(list(int)::in, store(int)::in) is semidet.
crosses([C | Cs], LG) :- ( if get(LG, C) = 0 then crosses(Cs, LG) else true ).

%---------------------------------------------------------------------------%
% Finished layouts.

:- func layout_on_grid(list(pw), int, int) = list(pw).
layout_on_grid(Placed, W, N) = list.map(Move, Placed) :-
    MinR = list.foldl((func(P, M) = int.min(M, (P ^ pw_start - 1) // W)), Placed, W),
    MinC = list.foldl((func(P, M) = int.min(M, (P ^ pw_start - 1) mod W)), Placed, W),
    Cell = (func(C) = ((C - 1) // W - MinR)*N + ((C - 1) mod W - MinC) + 1),
    Move = (func(pw(I, Ls, Cs, D, L, S, E)) = pw(I, Ls, list.map(Cell, Cs), D, L, Cell(S), Cell(E))).

triples(Ps) = list.map((func(P) = t(P ^ pw_id, P ^ pw_start, P ^ pw_dir)), Ps).

reward(_, _, Ps) = list.foldl((func(P, R) = R + word_reward(P ^ pw_len, checked(P, Ps))), Ps, 0).

:- func checked(pw, list(pw)) = int.
checked(P, Ps) = list.length(list.filter((pred(C::in) is semidet :-
    some [Q] ( list.member(Q, Ps), Q ^ pw_id \= P ^ pw_id, list.member(C, Q ^ pw_cells) )), P ^ pw_cells)).

:- func placement_count(layout, int) = int.
placement_count(Ps, N) = 2 * (N - (MaxR - MinR)) * (N - (MaxC - MinC)) :-
    Row = (func(C) = (C - 1) // N), Col = (func(C) = (C - 1) mod N),
    MinR = list.foldl((func(P, M) = int.min(M, Row(P ^ pw_start))), Ps, N),
    MinC = list.foldl((func(P, M) = int.min(M, Col(P ^ pw_start))), Ps, N),
    MaxR = list.foldl((func(P, M) = int.max(M, Row(P ^ pw_end))), Ps, 0),
    MaxC = list.foldl((func(P, M) = int.max(M, Col(P ^ pw_end))), Ps, 0).
