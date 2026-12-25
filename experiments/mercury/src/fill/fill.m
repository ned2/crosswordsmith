% fill.m - the search in prolog/crosswordsmith/fill.pl (mac_restart_loop/11 on down)
% as deterministic Mercury. A slot's domain is a bit mask over the words of its
% length: a big integer in Prolog, an array of uint64 here.
%   fill INPUT REPS        INPUT from prolog/fill_p0.pl export
:- module fill.
:- interface.
:- import_module io.
:- pred main(io::di, io::uo) is det.
:- implementation.
:- import_module masks.
:- import_module pairs, base.               % for the random generator only
:- import_module array, bool, char, float, int, list, map, maybe, require, string, time, uint64.

:- type dom ---> dom(d_count :: int, d_bits :: bits) ; placed.
:- type edge ---> edge(e_pos :: int, e_to :: int, e_to_pos :: int, e_id :: int).
:- type table ---> table(                       % what never changes during a search
        t_len :: array(int),                    % per slot
        t_edges :: array(list(edge)),
        t_letters :: array(array(bits)),        % per length*32 + position: one mask per letter
        t_words :: array(array(string)),        % per length, best word first
        t_codes :: array(array(array(int)))).   % the same words as letter numbers
:- type pick ---> greedy ; top3.
:- type chosen ---> chosen(int, int).           % slot, word number
:- type status ---> found(list(chosen)) ; none ; capped.
:- type weights == array(float).

%---------------------------------------------------------------------------%
% mac_restart_loop

:- pred restarts(int::in, int::in, table::in, list(int)::in, array(dom)::in, weights::array_di, weights::array_uo,
    list(int)::in, list(int)::out, maybe(list(chosen))::out) is det.
restarts(Attempt, Cap, Tb, Ids, Doms, !W, RevNodes0, RevNodes, Result) :-
    Pick = ( if Attempt = 1 then greedy else top3 ),
    search(Ids, Doms, Tb, Pick, Cap, [], !W, 0, Nodes, Res),
    RevNodes1 = [Nodes | RevNodes0],
    ( Res = found(As), Result = yes(As), RevNodes = RevNodes1
    ; Res = none, Result = no, RevNodes = RevNodes1
    ; Res = capped,
      age(0, !W),
      ( if Attempt = 1 then promise_pure (impure reseed) else true ),
      restarts(Attempt + 1, (Cap * 3 + 1) // 2, Tb, Ids, Doms, !W, RevNodes1, RevNodes, Result) ).

:- pred age(int::in, weights::array_di, weights::array_uo) is det.
age(I, !W) :-
    ( if I < array.size(!.W) then array.lookup(!.W, I, V), array.set(I, V * 0.99, !W), age(I + 1, !W) else true ).

:- pred search(list(int)::in, array(dom)::in, table::in, pick::in, int::in, list(chosen)::in,
    weights::array_di, weights::array_uo, int::in, int::out, status::out) is det.
search([], _, _, _, _, _, !W, !Nodes, found([])).
search(Unfilled @ [Id | Ids], Doms, Tb, Pick, Cap, Used, !W, !Nodes, Res) :-
    key(Id, Doms, Tb, !.W, C, Wd),
    select(Ids, Doms, Tb, !.W, Id, C, Wd, Best),
    Rest = list.delete_all(Unfilled, Best),
    Dom = array.lookup(Doms, Best),
    ( Dom = placed, unexpected($pred, "placed")
    ; Dom = dom(_, Bits),
      ( Pick = greedy, First = [], From = 0
      ; Pick = top3, first3(3, Bits, 0, First0, From), promise_pure (impure promote(First0, First)) ),
      candidates(First, From, Bits, Best, Rest, Doms, Tb, Pick, Cap, Used, !W, !Nodes, Res) ).

    % Word numbers in First, then the set bits of Bits from From on.
:- pred candidates(list(int)::in, int::in, bits::in, int::in, list(int)::in, array(dom)::in, table::in, pick::in,
    int::in, list(chosen)::in, weights::array_di, weights::array_uo, int::in, int::out, status::out) is det.
candidates(First, From, Bits, Best, Rest, Doms, Tb, Pick, Cap, Used, !W, !Nodes, Res) :-
    ( if ( First = [Word0 | First1], From1 = From
         ; First = [], next_bit(Bits, From, Word0), First1 = [], From1 = Word0 + 1 )
    then
        Word = Word0,
        Len = array.lookup(Tb ^ t_len, Best),
        ( if is_used(Used, Tb ^ t_len, Len, Word) then
            candidates(First1, From1, Bits, Best, Rest, Doms, Tb, Pick, Cap, Used, !W, !Nodes, Res)
        else
            !:Nodes = !.Nodes + 1,
            ( if !.Nodes > Cap then
                Res = capped
            else
                Codes = array.lookup(array.lookup(Tb ^ t_codes, Len), Word),
                array.copy(Doms, Doms1),
                array.set(Best, placed, Doms1, Doms2),
                place(array.lookup(Tb ^ t_edges, Best), Codes, Tb, Doms2, Doms3, !W, [], Dirty, Ok1),
                ( Ok1 = yes, propagate(Dirty, Tb, Doms3, Doms4, !W, Ok2)
                ; Ok1 = no, Doms4 = Doms3, Ok2 = no ),
                ( Ok2 = yes,
                  search(Rest, Doms4, Tb, Pick, Cap, [chosen(Best, Word) | Used], !W, !Nodes, Res0)
                ; Ok2 = no, Res0 = none ),
                ( Res0 = found(As), Res = found([chosen(Best, Word) | As])
                ; Res0 = capped, Res = capped
                ; Res0 = none,
                  candidates(First1, From1, Bits, Best, Rest, Doms, Tb, Pick, Cap, Used, !W, !Nodes, Res) )
            )
        )
    else
        Res = none
    ).

:- pred is_used(list(chosen)::in, array(int)::in, int::in, int::in) is semidet.
is_used([chosen(S, W) | Cs], Lens, Len, Word) :-
    ( if W = Word, array.lookup(Lens, S) = Len then true else is_used(Cs, Lens, Len, Word) ).

%---------------------------------------------------------------------------%
% Choosing: smallest domain / weight of crossings with unfilled slots.

:- pred select(list(int)::in, array(dom)::in, table::in, weights::in, int::in, int::in, float::in, int::out) is det.
select([], _, _, _, Best, _, _, Best).
select([Id | Ids], Doms, Tb, W, B0, C0, W0, Best) :-
    key(Id, Doms, Tb, W, C, Wd),
    ( if float(C) * W0 < float(C0) * Wd then select(Ids, Doms, Tb, W, Id, C, Wd, Best)
    else select(Ids, Doms, Tb, W, B0, C0, W0, Best) ).

:- pred key(int::in, array(dom)::in, table::in, weights::in, int::out, float::out) is det.
key(Id, Doms, Tb, W, C, Wd) :-
    ( if array.lookup(Doms, Id) = dom(C0, _) then C = C0 else unexpected($pred, "placed") ),
    wdeg(array.lookup(Tb ^ t_edges, Id), Doms, W, 0.001, Wd).

:- pred wdeg(list(edge)::in, array(dom)::in, weights::in, float::in, float::out) is det.
wdeg([], _, _, !Wd).
wdeg([edge(_, T, _, E) | Es], Doms, W, !Wd) :-
    array.lookup(Doms, T, Dom),
    ( Dom = placed ; Dom = dom(_, _), !:Wd = !.Wd + array.lookup(W, E) ),
    wdeg(Es, Doms, W, !Wd).

:- pred first3(int::in, bits::in, int::in, list(int)::out, int::out) is det.
first3(N, Bits, From, Is, End) :-
    ( if N > 0, next_bit(Bits, From, I) then first3(N - 1, Bits, I + 1, Is1, End), Is = [I | Is1]
    else Is = [], End = From ).

:- impure pred promote(list(int)::in, list(int)::out) is det.
promote([], []).
promote([A], [A]).
promote([A, B], Out) :- impure V = draw, ( if V mod 6u64 < 4u64 then Out = [A, B] else Out = [B, A] ).
promote([A, B, C | Ds], Out) :-
    impure V = draw, R = V mod 7u64,
    ( if R < 4u64 then Out = [A, B, C | Ds] else if R < 6u64 then Out = [B, A, C | Ds] else Out = [C, A, B | Ds] ).

:- impure pred reseed is det.
reseed :- impure set_state(0xCC9E2D51_u64).

%---------------------------------------------------------------------------%
% Propagation. The array of domains is a copy private to this branch.

:- pred place(list(edge)::in, array(int)::in, table::in, array(dom)::array_di, array(dom)::array_uo,
    weights::array_di, weights::array_uo, list(int)::in, list(int)::out, bool::out) is det.
place([], _, _, !Doms, !W, !Dirty, yes).
place([edge(Pos, T, TPos, E) | Es], Codes, Tb, !Doms, !W, !Dirty, Ok) :-
    array.lookup(!.Doms, T, Dom),
    ( Dom = placed, place(Es, Codes, Tb, !Doms, !W, !Dirty, Ok)
    ; Dom = dom(Count, Bits),
      Mask = array.lookup(letters(Tb, T, TPos), array.lookup(Codes, Pos)),
      restrict(Bits, Mask, Count1, Bits1),
      ( if Count1 = 0 then
          bump(E, !W), Ok = no
      else
          ( if Count1 = Count then true
          else array.set(T, dom(Count1, Bits1), !Doms), !:Dirty = [T | !.Dirty] ),
          place(Es, Codes, Tb, !Doms, !W, !Dirty, Ok)
      ) ).

:- func letters(table, int, int) = array(bits).
letters(Tb, Slot, Pos) = array.lookup(Tb ^ t_letters, array.lookup(Tb ^ t_len, Slot) * 32 + Pos).

:- pred bump(int::in, weights::array_di, weights::array_uo) is det.
bump(E, !W) :- array.lookup(!.W, E, V), array.set(E, V + 1.0, !W).

:- pred propagate(list(int)::in, table::in, array(dom)::array_di, array(dom)::array_uo,
    weights::array_di, weights::array_uo, bool::out) is det.
propagate([], _, !Doms, !W, yes).
propagate([S | Queue], Tb, !Doms, !W, Ok) :-
    array.lookup(!.Doms, S, Dom),
    ( Dom = placed, unexpected($pred, "placed")
    ; Dom = dom(_, SBits),
      revise(array.lookup(Tb ^ t_edges, S), S, SBits, Tb, !Doms, !W, Queue, Queue1, Ok1),
      ( Ok1 = yes, propagate(Queue1, Tb, !Doms, !W, Ok) ; Ok1 = no, Ok = no ) ).

:- pred revise(list(edge)::in, int::in, bits::in, table::in, array(dom)::array_di, array(dom)::array_uo,
    weights::array_di, weights::array_uo, list(int)::in, list(int)::out, bool::out) is det.
revise([], _, _, _, !Doms, !W, !Queue, yes).
revise([edge(Pos, T, TPos, E) | Es], S, SBits, Tb, !Doms, !W, !Queue, Ok) :-
    array.lookup(!.Doms, T, Dom),
    ( Dom = placed, revise(Es, S, SBits, Tb, !Doms, !W, !Queue, Ok)
    ; Dom = dom(Count, Bits),
      support(letters(Tb, S, Pos), SBits, letters(Tb, T, TPos), Bits, Supp),
      restrict(Bits, Supp, Count1, Bits1),
      ( if Count1 = 0 then
          bump(E, !W), Ok = no
      else
          ( if Count1 = Count then true
          else
              array.set(T, dom(Count1, Bits1), !Doms),
              ( if member_int(!.Queue, T) then true else !:Queue = [T | !.Queue] )
          ),
          revise(Es, S, SBits, Tb, !Doms, !W, !Queue, Ok)
      ) ).

:- pred member_int(list(int)::in, int::in) is semidet.
member_int([X | Xs], Y) :- ( if X = Y then true else member_int(Xs, Y) ).

%---------------------------------------------------------------------------%
% Input and output.

:- type input ---> input(grid :: string, edges_n :: int, lens :: list(int), edges :: map(int, list(edge)),
                         words :: map(int, list(string))).

main(!IO) :-
    io.command_line_arguments(Args, !IO),
    ( if Args = [File, Reps0], string.to_int(Reps0, Reps) then
        io.read_named_file_as_lines(File, R, !IO),
        ( R = error(E), error(io.error_message(E))
        ; R = ok(Lines),
          list.foldl(line, Lines, {input("", 0, [], map.init, map.init), []}, {Last, Done}),
          Words = map.map_values_only(list.reverse, Last ^ words),
          list.foldl(solve(Reps, tables(Words)), list.reverse([Last | Done]), !IO)
        )
    else true ).

:- pred line(string::in, {input, list(input)}::in, {input, list(input)}::out) is det.
line(L, {!.In, !.Done}, {!:In, !:Done}) :-
    ( if string.words(L) = [K | As] then
        ( if K = "word", As = [Len0, W], string.to_int(Len0, Len) then
            ( if map.search(!.In ^ words, Len, Ws) then !In ^ words := map.det_update(!.In ^ words, Len, [W | Ws])
            else !In ^ words := map.det_insert(!.In ^ words, Len, [W]) )
        else if K = "grid", As = [G, _, NE], string.to_int(NE, N) then
            ( if !.In ^ grid = "" then true else !:Done = [!.In | !.Done] ),
            !:In = input(G, N, [], map.init, !.In ^ words)
        else if K = "slot", As = [_, Len0], string.to_int(Len0, Len) then
            !In ^ lens := [Len | !.In ^ lens]
        else if K = "edge", list.map(string.to_int, As, [Id, P, T, TP, E]) then
            Old = ( if map.search(!.In ^ edges, Id, Es) then Es else [] ),
            !In ^ edges := map.set(!.In ^ edges, Id, [edge(P, T, TP, E - 1) | Old])
        else error("bad line: " ++ L) )
    else true ).

:- type tables ---> tables(array(array(bits)), array(array(string)), array(array(array(int)))).

    % Letter masks for every length and position (build_masks/2, mac_flat_masks/2).
:- func tables(map(int, list(string))) = tables.
tables(Words) = tables(Letters, Strings, Codes) :-
    Max = 64,
    Strings = array.generate(Max, (func(L) = array.from_list(( if map.search(Words, L, Ws) then Ws else [] )))),
    Codes = array.map((func(A) = array.map((func(W) =
        array.from_list(list.map((func(C) = char.to_int(C) - 65), string.to_char_list(W)))), A)), Strings),
    Letters = array.generate(Max * 32, (func(I) = masks(array.lookup(Codes, I // 32), I // 32, I mod 32))).

:- func masks(array(array(int)), int, int) = array(bits).
masks(Codes, Len, Pos) = array.generate(26, (func(L) = Bits :-
    N = array.size(Codes),
    Bits = from_words(array.generate(( if Pos < Len then (N + 63) // 64 else 0 ), (func(B) = X :-
        X = int.fold_up((func(I, A) = ( if array.lookup(array.lookup(Codes, I), Pos) = L
            then A \/ (1u64 << (I /\ 63)) else A )), B*64, int.min(N, B*64 + 64) - 1, 0u64)))))).

:- pred solve(int::in, tables::in, input::in, io::di, io::uo) is det.
solve(Reps, tables(Letters, Strings, Codes), In, !IO) :-
    Lens = array.from_list(list.reverse(In ^ lens)),
    N = array.size(Lens),
    Edges = array.generate(N, (func(I) = ( if map.search(In ^ edges, I, Es) then list.reverse(Es) else [] ))),
    Tb = table(Lens, Edges, Letters, Strings, Codes),
    Ids = 0 .. (N - 1),
    Doms0 = array.map((func(L) = full(array.size(array.lookup(Strings, L)))), Lens),
    array.copy(Doms0, Doms1),
    array.init(In ^ edges_n, 1.0, W0),
    propagate(Ids, Tb, Doms1, Doms, W0, W, Ok),
    ( Ok = no, io.format("%s infeasible\n", [s(In ^ grid)], !IO)
    ; Ok = yes,
      repeat(Reps, Tb, Ids, Doms, W, [], Times, "", Text, !IO),
      list.sort(Times, Sorted),
      io.format("%s %.3f %s\n", [s(In ^ grid), f(list.det_index0(Sorted, Reps // 2)), s(Text)], !IO) ).

:- func full(int) = dom.
full(N) = dom(N, from_words(array.generate((N + 63) // 64, (func(I) =
    ( if N - I*64 >= 64 then 0xFFFFFFFFFFFFFFFF_u64 else (1u64 << (N - I*64)) - 1u64 ))))).

:- pred repeat(int::in, table::in, list(int)::in, array(dom)::in, weights::in, list(float)::in, list(float)::out,
    string::in, string::out, io::di, io::uo) is det.
repeat(R, Tb, Ids, Doms, W, !Times, !Text, !IO) :-
    ( if R > 0 then
        time.clock(T0, !IO),
        array.copy(W, W1),
        restarts(1, 500, Tb, Ids, Doms, W1, _, [], RevNodes, Result),
        ( Result = yes(As), K = list.length(As) ; Result = no, As = [], K = 0 ),
        ( if K >= 0 then time.clock(T1, !IO) else T1 = T0 ),
        !:Times = [float(T1 - T0) * 1000.0 / float(time.clocks_per_sec) | !.Times],
        Text1 = string.format("%s %s %s", [s(( if Result = no then "infeasible" else "filled" )),
            s(string.join_list(",", list.map(string.from_int, list.reverse(RevNodes)))),
            s(( if As = [] then "-" else string.join_list(",", list.map(word_in(Tb, As), Ids)) ))]),
        ( if ( !.Text = "" ; !.Text = Text1 ) then !:Text = Text1 else error("answers differ between repetitions") ),
        repeat(R - 1, Tb, Ids, Doms, W, !Times, !Text, !IO)
    else true ).

:- func word_in(table, list(chosen), int) = string.
word_in(Tb, As, Id) = W :-
    ( if list.find_first_match((pred(chosen(S, _)::in) is semidet :- S = Id), As, chosen(_, I)) then
        W = array.lookup(array.lookup(Tb ^ t_words, array.lookup(Tb ^ t_len, Id)), I)
    else W = "?" ).
