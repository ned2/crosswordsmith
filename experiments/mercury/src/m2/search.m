% search.m (M2) - the same search as deterministic Mercury: backtracking is a
% return value, and one unique array is updated in place and undone by hand.
%
% The array S:  S[0]            nodes so far
%               S[1..W*W]       cells: > 0 a letter; 0 empty; -k empty, and next to
%                               the end of k words, so nothing may be written there
%               S[W*W + ID]     cached count of a word's placements, -1 = none yet
% A placement or a placed word is packed as Start*2 + direction (0 across, 1 down).
:- module search.
:- interface.
:- import_module base.
:- import_module bool, io, list.

:- type layout.
:- type outcome ---> placed(layout) ; node_limit ; exhausted.

:- pred search_layout(problem::in, int::in, int::in, max_nodes::in, bool::in,
    outcome::out, int::out, io::di, io::uo) is det.
:- pred enumerate(problem::in, int::in, int::out, int::out, io::di, io::uo) is det.
:- func triples(layout) = list(triple).
:- func reward(problem, int, layout) = int.

:- implementation.
:- import_module pairs.
:- import_module array, char, int, require.

:- type layout == list(pw).                     % At relative to the grid, newest first
:- type pw ---> pw(pw_word :: word, pw_at :: int).
:- type word ---> word(w_id :: int, w_letters :: list(char), w_codes :: list(int), w_len :: int).
:- type win ---> win(int, int, int, int).
:- type ls ---> ls(ls_n :: int, ls_w :: int, ls_limit :: int, ls_shuffle :: bool, ls_memo :: memo).
:- type debt ---> debt(int, int).
:- type loose ---> loose(word, int).

:- type status ---> go_on ; done ; limit.
:- type acc ---> first(list(pw)) ; all(int, int).

    % array.lookup and array.set without the bounds check. Placements are kept
    % inside the canvas by the window, which leaves a free ring of cells around it.
:- func get(array(int)::in, int::in) = (int::out) is det.
:- pragma inline(func(get/2)).
get(S, I) = X :- array.unsafe_lookup(S, I, X).
:- pred put(int::in, int::in, array(int)::array_di, array(int)::array_uo) is det.
:- pragma inline(pred(put/4)).
put(I, X, !S) :- array.unsafe_set(I, X, !S).

%---------------------------------------------------------------------------%

search_layout(Prob, First, N, Limit, Shuffle, Outcome, Nodes, !IO) :-
    ( Limit = unlimited, Max = int.max_int ; Limit = nodes(Max) ),
    start(Prob, First, N, Max, Shuffle, S, first([]), Acc, Res),
    Nodes = get(S, 0),
    ( if Res = limit then Outcome = node_limit
    else if Acc = first(Placed), Placed = [_ | _] then Outcome = placed(on_grid(Placed, 2*N + 1, N))
    else Outcome = exhausted ).

enumerate(Prob, N, Layouts, Placements, !IO) :-
    start(Prob, 1, N, int.max_int, no, _, all(0, 0), Acc, _),
    ( Acc = all(Layouts, Placements) ; Acc = first(_), unexpected($pred, "first") ).

:- pred start(problem::in, int::in, int::in, int::in, bool::in, array(int)::array_uo, acc::in, acc::out, status::out) is det.
:- pragma no_inline(pred(start/9)).
start(problem(Entries, Memo), First, N, Max, Shuffle, !:S, !Acc, Res) :-
    W = 2*N + 1,
    K = list.length(Entries),
    array.init(W*W + K + 1, 0, !:S),
    array.init(K + 1, [], Bans),
    no_counts(W*W + 1, W*W + K, !S),
    Words = list.map((func(entry(I, Ls, Ln)) = word(I, Ls, list.map(char.to_int, Ls), Ln)), Entries),
    T = list.det_index1(Words, First),
    Len = T ^ w_len,
    ( if Len =< N then
        At = (N*W + N + 1) * 2,
        write(T ^ w_codes, At, W, _, !S),
        LS = ls(N, W, Max, Shuffle, Memo),
        place_all(list.filter((pred(X::in) is semidet :- X ^ w_id \= First), Words), [pw(T, At)],
            win(W + 1, 2*N*W, Len, 2*N - 1), LS, !S, Bans, _, !Acc, Res)
    else
        Res = go_on
    ).

:- pred no_counts(int::in, int::in, array(int)::array_di, array(int)::array_uo) is det.
no_counts(I, Last, !S) :- ( if I =< Last then put(I, -1, !S), no_counts(I + 1, Last, !S) else true ).

    % A complete layout: stop there, or count it and carry on.
:- pred complete(list(pw)::in, ls::in, acc::in, acc::out, status::out) is det.
complete(Placed, _, first(_), first(Placed), done).
complete(Placed, LS, all(L, P), all(L + 1, P + placement_count(Placed, LS ^ ls_w, LS ^ ls_n)), go_on) :-
    trace [compile_time(flag("digest")), io(!IO)]
        hash_layout(triples(on_grid(Placed, LS ^ ls_w, LS ^ ls_n)), !IO).

%---------------------------------------------------------------------------%
% The search. Each predicate leaves S and Bans as it found them when its result
% is go_on; otherwise the search is over and they no longer matter.

:- type bans == array(list(int)).

:- pred place_all(list(word)::in, list(pw)::in, win::in, ls::in, array(int)::array_di, array(int)::array_uo,
    bans::array_di, bans::array_uo, acc::in, acc::out, status::out) is det.
place_all([], Placed, _, LS, !S, !B, !Acc, Res) :- complete(Placed, LS, !Acc, Res).
place_all(Words @ [_ | _], Placed, Win, LS, !S, !B, !Acc, Res) :-
    Nodes = get(!.S, 0),
    ( if Nodes >= LS ^ ls_limit then
        Res = limit
    else
        put(0, Nodes + 1, !S),
        refresh_counts(Words, Placed, Win, LS, !.B, !S, Ones, Twos, none, Undo),
        trace [compile_time(flag("digest")), io(!IO)] hash_node(ids(Ones), ids(Twos), !IO),
        order_words(LS ^ ls_shuffle, Ones, Twos, Ordered),
        try_words(Ordered, Words, Placed, Win, LS, !S, !B, !Acc, Res),
        ( if Res = go_on then restore_counts(Undo, !S) else true )
    ).

:- pred order_words(bool::in, list(word)::in, list(word)::in, list(word)::out) is det.
order_words(no, Ones, Twos, Ones ++ Twos).
order_words(yes, Ones0, Twos0, Ordered) :-
    promise_pure (
        impure seeded_permutation(Ones0, Ones),
        impure seeded_permutation(Twos0, Twos)
    ),
    Ordered = Ones ++ Twos.

:- pred try_words(list(word)::in, list(word)::in, list(pw)::in, win::in, ls::in, array(int)::array_di,
    array(int)::array_uo, bans::array_di, bans::array_uo, acc::in, acc::out, status::out) is det.
try_words([], Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    ( if Words = [_, _ | _] then place_loosely(Words, [], Placed, Win, LS, !S, !B, !Acc, Res)
    else Res = go_on ).
try_words([T | Ts], Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    array.lookup(!.B, T ^ w_id, Banned),
    collect(Placed, T, Win, LS, Banned, !.S, Ats),
    try_placements(Ats, T, Ts, Words, Placed, Win, LS, !S, !B, !Acc, Res),
    ( if Res = go_on, Ats = [_ | _] then array.set(T ^ w_id, Banned, !B) else true ).

:- pred try_placements(list(int)::in, word::in, list(word)::in, list(word)::in, list(pw)::in, win::in, ls::in,
    array(int)::array_di, array(int)::array_uo, bans::array_di, bans::array_uo, acc::in, acc::out, status::out) is det.
try_placements([], _, Ts, Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    try_words(Ts, Words, Placed, Win, LS, !S, !B, !Acc, Res).
try_placements([At | Ats], T, Ts, Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    trace [compile_time(flag("digest")), io(!IO)] hash_at(T, At, !IO),
    write(T ^ w_codes, At, LS ^ ls_w, Written, !S),
    place_all(remove_word(Words, T ^ w_id), [pw(T, At) | Placed], narrow(At, T ^ w_len, LS, Win), LS,
        !S, !B, !Acc, Res0),
    ( if Res0 = go_on then
        unwrite(Written, At, T ^ w_len, LS ^ ls_w, !S),
        ban(T ^ w_id, At, !B),
        try_placements(Ats, T, Ts, Words, Placed, Win, LS, !S, !B, !Acc, Res)
    else
        Res = Res0
    ).

:- pred ban(int::in, int::in, bans::array_di, bans::array_uo) is det.
ban(ID, At, !B) :- array.lookup(!.B, ID, Old), array.set(ID, [At | Old], !B).

:- func remove_word(list(word), int) = list(word).
remove_word([], _) = [].
remove_word([T | Ts], ID) = ( if T ^ w_id = ID then Ts else [T | remove_word(Ts, ID)] ).

:- func ids(list(word)) = list(int).
ids(Ts) = list.map((func(T) = T ^ w_id), Ts).

:- pred hash_at(word::in, int::in, io::di, io::uo) is det.
hash_at(T, At, !IO) :- hash_place(T ^ w_id, At >> 1, ( if At /\ 1 = 0 then across else down ), !IO).

%---------------------------------------------------------------------------%
% Writing words.

:- pred steps(int::in, int::in, int::out, int::out) is det.
:- pragma inline(pred(steps/4)).
steps(At, W, Step, Side) :- ( if At /\ 1 = 0 then Step = 1, Side = W else Step = W, Side = 1 ).

    % Written: the cells that were empty.
:- pred write(list(int)::in, int::in, int::in, list(int)::out, array(int)::array_di, array(int)::array_uo) is det.
write(Codes, At, W, Written, !S) :-
    steps(At, W, Step, _),
    Before = (At >> 1) - Step,
    put(Before, get(!.S, Before) - 1, !S),
    write_cells(Codes, At >> 1, Step, [], Written, !S).

:- pred write_cells(list(int)::in, int::in, int::in, list(int)::in, list(int)::out,
    array(int)::array_di, array(int)::array_uo) is det.
write_cells([], After, _, !Written, !S) :- put(After, get(!.S, After) - 1, !S).
write_cells([L | Ls], Num, Step, !Written, !S) :-
    ( if get(!.S, Num) = 0 then put(Num, L, !S), !:Written = [Num | !.Written] else true ),
    write_cells(Ls, Num + Step, Step, !Written, !S).

:- pred unwrite(list(int)::in, int::in, int::in, int::in, array(int)::array_di, array(int)::array_uo) is det.
unwrite(Written, At, Len, W, !S) :-
    steps(At, W, Step, _),
    Before = (At >> 1) - Step,
    After = (At >> 1) + Len*Step,
    put(Before, get(!.S, Before) + 1, !S),
    put(After, get(!.S, After) + 1, !S),
    clear(Written, !S).

:- pred clear(list(int)::in, array(int)::array_di, array(int)::array_uo) is det.
clear([], !S).
clear([C | Cs], !S) :- put(C, 0, !S), clear(Cs, !S).

%---------------------------------------------------------------------------%
% Placements and counts.

    % Where a crossing puts the new word, if that is inside the window.
:- pred crossing_at(int::in, int::in, int::in, int::in, win::in, int::out) is semidet.
:- pragma inline(pred(crossing_at/6)).
crossing_at(PAt, X, Len, W, win(Top, Bottom, Left, Right), At) :-
    PP = X >> 16, P = X /\ 0xffff,
    ( if PAt /\ 1 = 0 then
        Start = (PAt >> 1) + PP - W*P,
        Start >= Top,
        Start + W*(Len - 1) =< Bottom,
        At = Start*2 + 1
    else
        Start = (PAt >> 1) + W*PP - P,
        Col = (Start - 1) `unchecked_rem` W,
        Col >= Left,
        Col + Len - 1 =< Right,
        At = Start*2
    ).

:- pred legal(word::in, int::in, int::in, win::in, int::in, list(int)::in, array(int)::in, int::out) is semidet.
:- pragma inline(pred(legal/8)).
legal(T, PAt, X, Win, W, Banned, S, At) :-
    crossing_at(PAt, X, T ^ w_len, W, Win, At),
    not_in(Banned, At),
    steps(At, W, Step, Side),
    get(S, (At >> 1) - Step) =< 0,
    check_letters(T ^ w_codes, At >> 1, Step, Side, S).

:- pred check_letters(list(int)::in, int::in, int::in, int::in, array(int)::in) is semidet.
check_letters([], Num, _, _, S) :- get(S, Num) =< 0.
check_letters([L | Ls], Num, Step, Side, S) :-
    Cell = get(S, Num),
    ( if Cell = 0 then
        get(S, Num - Side) =< 0,
        get(S, Num + Side) =< 0
    else
        Cell = L
    ),
    check_letters(Ls, Num + Step, Step, Side, S).

:- pred not_in(list(int)::in, int::in) is semidet.
not_in([], _).
not_in([X | Xs], Y) :- X \= Y, not_in(Xs, Y).

    % All legal placements, without repeats, first occurrence first.
:- pred collect(list(pw)::in, word::in, win::in, ls::in, list(int)::in, array(int)::in, list(int)::out) is det.
collect(Placed, T, Win, LS, Banned, S, Ats) :-
    collect_pws(Placed, T, Win, LS, Banned, S, [], Rev),
    list.reverse(Rev, Ats).

:- pred collect_pws(list(pw)::in, word::in, win::in, ls::in, list(int)::in, array(int)::in,
    list(int)::in, list(int)::out) is det.
collect_pws([], _, _, _, _, _, !Rev).
collect_pws([pw(P, PAt) | Ps], T, Win, LS, Banned, S, !Rev) :-
    Xs = crossings(LS ^ ls_memo, T ^ w_id, T ^ w_letters, P ^ w_id, P ^ w_letters),
    collect_xs(Xs, PAt, T, Win, LS ^ ls_w, Banned, S, !Rev),
    collect_pws(Ps, T, Win, LS, Banned, S, !Rev).

:- pred collect_xs(list(int)::in, int::in, word::in, win::in, int::in, list(int)::in, array(int)::in,
    list(int)::in, list(int)::out) is det.
collect_xs([], _, _, _, _, _, _, !Rev).
collect_xs([X | Xs], PAt, T, Win, W, Banned, S, !Rev) :-
    ( if legal(T, PAt, X, Win, W, Banned, S, At), not_in(!.Rev, At) then !:Rev = [At | !.Rev] else true ),
    collect_xs(Xs, PAt, T, Win, W, Banned, S, !Rev).

:- type undo ---> none ; old(int, int, undo).   % slot in S, old count

:- pred restore_counts(undo::in, array(int)::array_di, array(int)::array_uo) is det.
restore_counts(none, !S).
restore_counts(old(Slot, Old, Undo), !S) :- put(Slot, Old, !S), restore_counts(Undo, !S).

:- pred refresh_counts(list(word)::in, list(pw)::in, win::in, ls::in, bans::in,
    array(int)::array_di, array(int)::array_uo, list(word)::out, list(word)::out, undo::in, undo::out) is det.
refresh_counts([], _, _, _, _, !S, [], [], !Undo).
refresh_counts([T | Ts], Placed, Win, LS, B, !S, Ones, Twos, !Undo) :-
    W = LS ^ ls_w,
    Slot = W*W + T ^ w_id,
    Old = get(!.S, Slot),
    Newest = list.det_head(Placed),
    P = Newest ^ pw_word,
    ( if Old = -1 then
        count_pws(Placed, T, Win, LS, B, !.S, 0, Count)
    else
        Xs = crossings(LS ^ ls_memo, T ^ w_id, T ^ w_letters, P ^ w_id, P ^ w_letters),
        ( if Xs = [] then
            Count = Old                         % shares no letter with the newest word
        else if Old = 0 then
            array.lookup(B, T ^ w_id, Banned),
            count_xs(Xs, Newest ^ pw_at, T, Win, W, Banned, !.S, 0, Count)
        else
            count_pws(Placed, T, Win, LS, B, !.S, 0, Count)
        )
    ),
    ( if Count = Old then true else put(Slot, Count, !S), !:Undo = old(Slot, Old, !.Undo) ),
    refresh_counts(Ts, Placed, Win, LS, B, !S, Ones1, Twos1, !Undo),
    ( if Count = 0 then Ones = Ones1, Twos = Twos1
    else if Count = 1 then Ones = [T | Ones1], Twos = Twos1
    else Ones = Ones1, Twos = [T | Twos1] ).

    % Crossings with a legal placement, at most 2.
:- pred count_pws(list(pw)::in, word::in, win::in, ls::in, bans::in, array(int)::in, int::in, int::out) is det.
count_pws([], _, _, _, _, _, !Count).
count_pws([pw(P, PAt) | Ps], T, Win, LS, B, S, !Count) :-
    Xs = crossings(LS ^ ls_memo, T ^ w_id, T ^ w_letters, P ^ w_id, P ^ w_letters),
    array.lookup(B, T ^ w_id, Banned),
    count_xs(Xs, PAt, T, Win, LS ^ ls_w, Banned, S, !Count),
    ( if !.Count >= 2 then true else count_pws(Ps, T, Win, LS, B, S, !Count) ).

:- pred count_xs(list(int)::in, int::in, word::in, win::in, int::in, list(int)::in, array(int)::in,
    int::in, int::out) is det.
count_xs([], _, _, _, _, _, _, !Count).
count_xs([X | Xs], PAt, T, Win, W, Banned, S, !Count) :-
    ( if legal(T, PAt, X, Win, W, Banned, S, _) then
        ( if !.Count = 0 then count_xs(Xs, PAt, T, Win, W, Banned, S, 1, !:Count) else !:Count = 2 )
    else
        count_xs(Xs, PAt, T, Win, W, Banned, S, !Count)
    ).

:- func narrow(int, int, ls, win) = win.
narrow(At, Len, ls(N, W, _, _, _), win(T, B, L, R)) = Win :-
    Start = At >> 1,
    ( if At /\ 1 = 0 then
        Col = (Start - 1) `unchecked_rem` W,
        Win = win(T, B, int.max(L, Col + Len - N), int.min(R, Col + N - 1))
    else
        Row = (Start - 1) `unchecked_quotient` W,
        Win = win(int.max(T, (Row + Len - N)*W + 1), int.min(B, (Row + N)*W), L, R)
    ).

%---------------------------------------------------------------------------%
% Closing a ring.

:- pred place_loosely(list(word)::in, list(debt)::in, list(pw)::in, win::in, ls::in, array(int)::array_di,
    array(int)::array_uo, bans::array_di, bans::array_uo, acc::in, acc::out, status::out) is det.
place_loosely([], [_ | _], _, _, _, !S, !B, !Acc, go_on).
place_loosely([], [], Placed, _, LS, !S, !B, !Acc, Res) :-
    ( if has_legal_order(Placed, LS ^ ls_w) then complete(Placed, LS, !Acc, Res) else Res = go_on ).
place_loosely(Words @ [_ | _], [], Placed, Win, LS, !S, !B, !Acc, Res) :-
    loose_words(Words, Placed, Win, LS, !.B, !.S, Loose),
    try_loosely(Loose, Words, Placed, Win, LS, !S, !B, !Acc, Res).
place_loosely(Words @ [_ | _], Debts @ [Debt | _], Placed, Win, LS, !S, !B, !Acc, Res) :-
    Debt = debt(Cell1, Cell2),
    pay(Words, Cell1, Cell2 - Cell1, get(!.S, Cell1), get(!.S, Cell2), Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res).

    % Placements of every word, words in order.
:- pred loose_words(list(word)::in, list(pw)::in, win::in, ls::in, bans::in, array(int)::in, list(loose)::out) is det.
loose_words([], _, _, _, _, _, []).
loose_words([T | Ts], Placed, Win, LS, B, S, Loose) :-
    array.lookup(B, T ^ w_id, Banned),
    loose_pws(Placed, T, Win, LS, Banned, S, [], Rev),
    loose_words(Ts, Placed, Win, LS, B, S, Loose1),
    Loose = list.foldl((func(At, L) = [loose(T, At) | L]), Rev, Loose1).

:- pred loose_pws(list(pw)::in, word::in, win::in, ls::in, list(int)::in, array(int)::in,
    list(int)::in, list(int)::out) is det.
loose_pws([], _, _, _, _, _, !Rev).
loose_pws([pw(P, PAt) | Ps], T, Win, LS, Banned, S, !Rev) :-
    Xs = crossings(LS ^ ls_memo, T ^ w_id, T ^ w_letters, P ^ w_id, P ^ w_letters),
    loose_xs(Xs, PAt, T, Win, LS ^ ls_w, Banned, S, !Rev),
    loose_pws(Ps, T, Win, LS, Banned, S, !Rev).

:- pred loose_xs(list(int)::in, int::in, word::in, win::in, int::in, list(int)::in, array(int)::in,
    list(int)::in, list(int)::out) is det.
loose_xs([], _, _, _, _, _, _, !Rev).
loose_xs([X | Xs], PAt, T, Win, W, Banned, S, !Rev) :-
    ( if
        crossing_at(PAt, X, T ^ w_len, W, Win, At),
        not_in(Banned, At), not_in(!.Rev, At),
        fits_loosely(T, At, W, S)
    then !:Rev = [At | !.Rev] else true ),
    loose_xs(Xs, PAt, T, Win, W, Banned, S, !Rev).

:- pred fits_loosely(word::in, int::in, int::in, array(int)::in) is semidet.
fits_loosely(T, At, W, S) :-
    steps(At, W, Step, _),
    get(S, (At >> 1) - Step) =< 0,
    loose_cells(T ^ w_codes, At >> 1, Step, S).

:- pred loose_cells(list(int)::in, int::in, int::in, array(int)::in) is semidet.
loose_cells([], Num, _, S) :- get(S, Num) =< 0.
loose_cells([L | Ls], Num, Step, S) :-
    Cell = get(S, Num),
    ( Cell = 0 ; Cell = L ),
    loose_cells(Ls, Num + Step, Step, S).

:- pred new_debts(list(int)::in, int::in, int::in, int::in, array(int)::in, list(debt)::in, list(debt)::out) is det.
new_debts([], _, _, _, _, !Debts).
new_debts([_ | Ls], Num, Step, Side, S, !Debts) :-
    new_debts(Ls, Num + Step, Step, Side, S, !Debts),
    ( if get(S, Num) = 0 then
        ( if get(S, Num + Side) > 0 then !:Debts = [debt(Num, Num + Side) | !.Debts] else true ),
        ( if get(S, Num - Side) > 0 then !:Debts = [debt(Num - Side, Num) | !.Debts] else true )
    else true ).

:- pred try_loosely(list(loose)::in, list(word)::in, list(pw)::in, win::in, ls::in, array(int)::array_di,
    array(int)::array_uo, bans::array_di, bans::array_uo, acc::in, acc::out, status::out) is det.
try_loosely([], _, _, _, _, !S, !B, !Acc, go_on).
try_loosely([loose(T, At) | Rest], Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    put_loosely(T, At, [], Words, Placed, Win, LS, !S, !B, !Acc, Res0),
    ( if Res0 = go_on then
        array.lookup(!.B, T ^ w_id, Old),
        array.set(T ^ w_id, [At | Old], !B),
        try_loosely(Rest, Words, Placed, Win, LS, !S, !B, !Acc, Res),
        ( if Res = go_on then array.set(T ^ w_id, Old, !B) else true )
    else
        Res = Res0
    ).

    % Cover the pair of cells with each word at each offset that matches.
:- pred pay(list(word)::in, int::in, int::in, int::in, int::in, list(debt)::in, list(word)::in, list(pw)::in,
    win::in, ls::in, array(int)::array_di, array(int)::array_uo, bans::array_di, bans::array_uo,
    acc::in, acc::out, status::out) is det.
pay([], _, _, _, _, _, _, _, _, _, !S, !B, !Acc, go_on).
pay([T | Ts], Cell1, Step, L1, L2, Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    pay_at(T ^ w_codes, Cell1, T, Step, L1, L2, Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res0),
    ( if Res0 = go_on then pay(Ts, Cell1, Step, L1, L2, Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res)
    else Res = Res0 ).

:- pred pay_at(list(int)::in, int::in, word::in, int::in, int::in, int::in, list(debt)::in, list(word)::in,
    list(pw)::in, win::in, ls::in, array(int)::array_di, array(int)::array_uo, bans::array_di, bans::array_uo,
    acc::in, acc::out, status::out) is det.
pay_at([], _, _, _, _, _, _, _, _, _, _, !S, !B, !Acc, go_on).
pay_at([A | Ls], Start, T, Step, L1, L2, Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    ( if
        A = L1, Ls = [L2 | _],
        W = LS ^ ls_w,
        Win = win(Top, Bottom, Left, Right),
        ( if Step = 1 then
            Col = (Start - 1) `unchecked_rem` W,
            Col >= Left, Col + T ^ w_len - 1 =< Right,
            At = Start*2
        else
            Start >= Top, Start + W*(T ^ w_len - 1) =< Bottom,
            At = Start*2 + 1
        ),
        array.lookup(!.B, T ^ w_id, Banned),
        not_in(Banned, At)
    then
        put_loosely(T, At, Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res0)
    else
        Res0 = go_on
    ),
    ( if Res0 = go_on then pay_at(Ls, Start - Step, T, Step, L1, L2, Debts, Words, Placed, Win, LS, !S, !B, !Acc, Res)
    else Res = Res0 ).

:- pred put_loosely(word::in, int::in, list(debt)::in, list(word)::in, list(pw)::in, win::in, ls::in,
    array(int)::array_di, array(int)::array_uo, bans::array_di, bans::array_uo, acc::in, acc::out, status::out) is det.
put_loosely(T, At, Debts0, Words, Placed, Win, LS, !S, !B, !Acc, Res) :-
    Nodes = get(!.S, 0),
    ( if Nodes >= LS ^ ls_limit then
        Res = limit
    else
        put(0, Nodes + 1, !S),
        W = LS ^ ls_w,
        ( if fits_loosely(T, At, W, !.S) then
            trace [compile_time(flag("digest")), io(!IO)] hash_at(T, At, !IO),
            steps(At, W, Step, Side),
            uncovered(Debts0, At, T ^ w_len, W, Debts1),
            new_debts(T ^ w_codes, At >> 1, Step, Side, !.S, Debts1, Debts),
            write(T ^ w_codes, At, W, Written, !S),
            place_loosely(remove_word(Words, T ^ w_id), Debts, [pw(T, At) | Placed], narrow(At, T ^ w_len, LS, Win),
                LS, !S, !B, !Acc, Res),
            ( if Res = go_on then unwrite(Written, At, T ^ w_len, W, !S) else true )
        else
            Res = go_on
        )
    ).

:- pred uncovered(list(debt)::in, int::in, int::in, int::in, list(debt)::out) is det.
uncovered([], _, _, _, []).
uncovered([D | Ds], At, Len, W, Debts) :-
    uncovered(Ds, At, Len, W, Debts1),
    D = debt(C1, C2),
    ( if covers(At, Len, W, C1), covers(At, Len, W, C2) then Debts = Debts1 else Debts = [D | Debts1] ).

:- pred covers(int::in, int::in, int::in, int::in) is semidet.
covers(At, Len, W, Cell) :-
    Off = Cell - (At >> 1),
    Off >= 0,
    ( if At /\ 1 = 0 then Off < Len else Off `unchecked_rem` W = 0, Off < Len*W ).

    % Is there an order in which each word crosses an earlier one and fits?
:- pred has_legal_order(list(pw)::in, int::in) is semidet.
has_legal_order(Placed, W) :-
    array.init(W*W + 1, 0, S),
    legal_order(Placed, yes, W, S, _, [], _, yes).

:- pred legal_order(list(pw)::in, bool::in, int::in, array(int)::array_di, array(int)::array_uo,
    list(list(int))::in, list(list(int))::out, bool::out) is det.
legal_order([], _, _, !S, !Dead, yes).
legal_order(Left @ [_ | _], IsFirst, W, !S, !Dead, Ok) :-
    Key = list.map((func(P) = P ^ pw_word ^ w_id), Left),
    ( if is_dead(!.Dead, Key) then
        Ok = no
    else
        next_word([], Left, IsFirst, W, !S, !Dead, Ok),
        ( Ok = yes ; Ok = no, !:Dead = [Key | !.Dead] )
    ).

    % list.member/2 would compare through the generic unify, 9 times slower.
:- pred is_dead(list(list(int))::in, list(int)::in) is semidet.
is_dead([K | Ks], Key) :- ( if same(K, Key) then true else is_dead(Ks, Key) ).
:- pred same(list(int)::in, list(int)::in) is semidet.
same([], []).
same([X | Xs], [X | Ys]) :- same(Xs, Ys).

:- pred next_word(list(pw)::in, list(pw)::in, bool::in, int::in, array(int)::array_di, array(int)::array_uo,
    list(list(int))::in, list(list(int))::out, bool::out) is det.
next_word(_, [], _, _, !S, !Dead, no).
next_word(RevSkipped, [P | Ps], IsFirst, W, !S, !Dead, Ok) :-
    P = pw(T, At),
    steps(At, W, Step, Side),
    ( if
        ( IsFirst = yes ; IsFirst = no, crosses(T ^ w_codes, At >> 1, Step, !.S) ),
        get(!.S, (At >> 1) - Step) =< 0,
        check_letters(T ^ w_codes, At >> 1, Step, Side, !.S)
    then
        write(T ^ w_codes, At, W, Written, !S),
        legal_order(list.reverse(RevSkipped) ++ Ps, no, W, !S, !Dead, Ok0),
        ( Ok0 = yes, Ok = yes
        ; Ok0 = no,
          unwrite(Written, At, T ^ w_len, W, !S),
          next_word([P | RevSkipped], Ps, IsFirst, W, !S, !Dead, Ok) )
    else
        next_word([P | RevSkipped], Ps, IsFirst, W, !S, !Dead, Ok)
    ).

:- pred crosses(list(int)::in, int::in, int::in, array(int)::in) is semidet.
crosses([_ | Ls], Num, Step, S) :- ( if get(S, Num) > 0 then true else crosses(Ls, Num + Step, Step, S) ).

%---------------------------------------------------------------------------%
% Finished layouts.

:- pred corner(list(pw)::in, int::in, int::out, int::out) is det.
corner(Placed, W, MinR, MinC) :-
    MinR = list.foldl((func(P, M) = int.min(M, (P ^ pw_at // 2 - 1) // W)), Placed, W),
    MinC = list.foldl((func(P, M) = int.min(M, (P ^ pw_at // 2 - 1) mod W)), Placed, W).

:- func on_grid(list(pw), int, int) = list(pw).
on_grid(Placed, W, N) = list.map(Move, Placed) :-
    corner(Placed, W, MinR, MinC),
    Move = (func(pw(T, At)) = pw(T, (((At // 2 - 1) // W - MinR)*N + ((At // 2 - 1) mod W - MinC) + 1)*2 + (At /\ 1))).

triples(Ps) = list.map((func(pw(T, At)) = t(T ^ w_id, At // 2, ( if At /\ 1 = 0 then across else down ))), Ps).

reward(_, N, Ps) = Reward :-
    % Words through each cell, then the shared cells of each word.
    array.init(N*N + N + 1, 0, C0),
    bump_all(Ps, N, C0, C),
    Reward = list.foldl((func(pw(T, At), R) = R + word_reward(T ^ w_len, Checked) :-
        steps(At, N, Step, _), shared(T ^ w_len, At // 2, Step, C, 0, Checked)), Ps, 0).

:- pred bump_all(list(pw)::in, int::in, array(int)::array_di, array(int)::array_uo) is det.
bump_all([], _, !C).
bump_all([pw(T, At) | Ps], N, !C) :-
    steps(At, N, Step, _),
    bump(T ^ w_len, At // 2, Step, !C),
    bump_all(Ps, N, !C).

:- pred bump(int::in, int::in, int::in, array(int)::array_di, array(int)::array_uo) is det.
bump(Len, Num, Step, !C) :-
    ( if Len > 0 then put(Num, get(!.C, Num) + 1, !C), bump(Len - 1, Num + Step, Step, !C) else true ).
:- pred shared(int::in, int::in, int::in, array(int)::in, int::in, int::out) is det.
shared(Len, Num, Step, C, !Checked) :-
    ( if Len > 0 then
        ( if get(C, Num) > 1 then !:Checked = !.Checked + 1 else true ),
        shared(Len - 1, Num + Step, Step, C, !Checked)
    else true ).

:- func placement_count(list(pw), int, int) = int.
placement_count(Ps, W, N) = 2 * (N - (MaxR - MinR)) * (N - (MaxC - MinC)) :-
    corner(Ps, W, MinR, MinC),
    End = (func(pw(T, At)) = At // 2 + (T ^ w_len - 1)*Step :- steps(At, W, Step, _)),
    MaxR = list.foldl((func(P, M) = int.max(M, (End(P) - 1) // W)), Ps, 0),
    MaxC = list.foldl((func(P, M) = int.max(M, (End(P) - 1) mod W)), Ps, 0).
