% main.m - run a task file. Same commands and same output as prolog/p0.pl.
% Linked against one implementation of `search`.
:- module main.
:- interface.
:- import_module io.
:- pred main(io::di, io::uo) is det.
:- implementation.
:- import_module base, search.
:- import_module bool, char, int, list, require, string, time, uint64.

:- type task ---> task(kind :: string, id :: string, n :: int, limit :: max_nodes,
                       seed :: int, first :: int, words :: list(list(char))).
:- type output ---> o_search(outcome, int)
    ;   o_request(string, int, list(triple))
    ;   o_enum(int, int).

main(!IO) :-
    io.command_line_arguments(Args, !IO),
    ( if Args = ["check", File] then
        read_tasks(File, Tasks, !IO),
        list.foldl(check, Tasks, !IO)
    else if Args = ["bench", File, ID, Reps | _], string.to_int(Reps, R) then
        read_tasks(File, Tasks, !IO),
        ( if list.find_first_match((pred(T::in) is semidet :- T ^ id = ID), Tasks, Task) then
            run(no, Task, _, !IO),
            bench(R, Task, !IO)
        else error("no such task") )
    else
        true
    ).

:- pred bench(int::in, task::in, io::di, io::uo) is det.
bench(R, Task, !IO) :-
    ( if R > 0 then
        time.clock(T0, !IO),
        run(no, Task, Out, !IO),
        time.clock(T1, !IO),
        Ms = float(T1 - T0) * 1000.0 / float(time.clocks_per_sec),
        ( Out = o_search(Res, Nodes), S = string.format("%s %d", [s(result_name(Res)), i(Nodes)])
        ; Out = o_request(O, Rw, _), S = string.format("%s %d", [s(O), i(Rw)])
        ; Out = o_enum(A, B), S = string.format("%d %d", [i(A), i(B)]) ),
        io.format("%.3f %s\n", [f(Ms), s(S)], !IO),
        bench(R - 1, Task, !IO)
    else true ).
:- import_module float.

:- pred read_tasks(string::in, list(task)::out, io::di, io::uo) is det.
read_tasks(File, Tasks, !IO) :-
    io.read_named_file_as_lines(File, Res, !IO),
    ( Res = ok(Lines), Tasks = list.map(parse, list.filter((pred(L::in) is semidet :- L \= ""), Lines))
    ; Res = error(E), error(io.error_message(E)) ).

:- func parse(string) = task.
parse(L) = T :-
    ( if string.words(L) = [K, ID, N0, Lim0, S0, F0 | Ws],
        string.to_int(N0, N), string.to_int(S0, S), string.to_int(F0, F),
        ( if Lim0 = "inf" then Lim = unlimited else string.to_int(Lim0, X), Lim = nodes(X) )
    then T = task(K, ID, N, Lim, S, F, list.map(string.to_char_list, Ws))
    else error("bad task: " ++ L) ).

%---------------------------------------------------------------------------%

:- pred run(bool::in, task::in, output::out, io::di, io::uo) is det.
run(Log, task(Kind, _, Size, Limit, Seed, First, Words), Out, !IO) :-
    seed(( if Seed >= 0 then uint64.cast_from_int(Seed) else 0u64 ), !IO),
    Shuffle = ( if Seed >= 0 then yes else no ),
    new_problem(Words, Prob, !IO),
    ( if Kind = "search" then
        call_search(Log, Prob, First, Size, Limit, Shuffle, Res, Nodes, !IO),
        Out = o_search(Res, Nodes)
    else if Kind = "request" then
        request(Log, Prob, Size, Shuffle, Out, !IO)
    else
        enumerate(Prob, Size, Ls, Ps, !IO),
        Out = o_enum(Ls, Ps)
    ).

:- func result_name(outcome) = string.
result_name(placed(_)) = "placed".
result_name(node_limit) = "node_limit".
result_name(exhausted) = "exhausted".

:- pred call_search(bool::in, problem::in, int::in, int::in, max_nodes::in, bool::in,
    outcome::out, int::out, io::di, io::uo) is det.
call_search(Log, Prob, First, N, Limit, Shuffle, Res, Nodes, !IO) :-
    ( Log = yes, digest_reset(!IO) ; Log = no ),
    search_layout(Prob, First, N, Limit, Shuffle, Res, Nodes, !IO),
    (
        Log = no
    ;
        Log = yes,
        digest(D, Plain, !IO), prng_state(S, !IO),
        ( Limit = unlimited, Max = "inf" ; Limit = nodes(M), Max = string.from_int(M) ),
        ( Res = placed(L), Text = layout_text(triples(L)) ; ( Res = node_limit ; Res = exhausted ), Text = "-" ),
        io.format("  call first=%d max=%s %s nodes=%d plain=%d digest=%s prng=%s layout=%s\n",
            [i(First), s(Max), s(result_name(Res)), i(Nodes), i(Plain), s(hex(D)),
             s(( if Shuffle = yes then hex(S) else "0" )), s(Text)], !IO)
    ).

:- func hex(uint64) = string.
hex(U) = string.format("%x", [u64(U)]).

:- func layout_text(list(triple)) = string.
layout_text(Ts) = string.join_list(",",
    list.map((func(t(I, S, D)) = string.format("%d:%d:%d", [i(I), i(S), i(dirbit(D))])), Ts)).

:- pred check(task::in, io::di, io::uo) is det.
check(Task, !IO) :-
    io.format("%s %s\n", [s(Task ^ kind), s(Task ^ id)], !IO),
    digest_reset(!IO),
    run(yes, Task, Out, !IO),
    ( Out = o_search(_, _)
    ; Out = o_request(O, R, Ts),
        io.format("  request %s reward=%d layout=%s\n",
            [s(O), i(R), s(( if Ts = [] then "-" else layout_text(Ts) ))], !IO)
    ; Out = o_enum(A, B), digest(D, P, !IO),
        io.format("  enum layouts=%d placements=%d plain=%d digest=%s\n", [i(A), i(B), i(P), s(hex(D))], !IO)
    ).

%---------------------------------------------------------------------------%
% The restart schedule: search_rounds/7 and friends in arrange.pl.

:- type best ---> best(int, list(triple), int).     % reward, layout, number found
:- type end ---> continue ; placed_end ; exhausted_end.

:- pred request(bool::in, problem::in, int::in, bool::in, output::out, io::di, io::uo) is det.
request(Log, Prob, N, Shuffle, o_request(Outcome, Reward, Layout), !IO) :-
    Es = Prob ^ p_words,
    (
        Shuffle = yes,
        promise_pure ( impure seeded_permutation(Es, Firsts) )
    ;
        Shuffle = no,
        list.sort((pred(A::in, B::in, C::out) is det :- compare(C, B ^ e_len, A ^ e_len)), Es, Firsts)
    ),
    Wanted = int.max(1, int.min(4, 80 // list.length(Es))),
    rounds([{8, nodes(200)}, {4, nodes(1000)}, {2, nodes(5000)}, {1, unlimited}],
        Firsts, Log, Prob, N, Shuffle, Wanted, best(-1, [], 0), best(Reward, Layout, Found), End, !IO),
    ( if Found > 0 then Outcome = "placed"
    else if End = exhausted_end then Outcome = "infeasible" else Outcome = "not_proven" ).

:- pred rounds(list({int, max_nodes})::in, list(entry)::in, bool::in, problem::in, int::in, bool::in,
    int::in, best::in, best::out, end::out, io::di, io::uo) is det.
rounds([], _, _, _, _, _, _, !Best, continue, !IO).
rounds([{Count, Max} | Rounds], Firsts, Log, Prob, N, Shuffle, Wanted, !Best, End, !IO) :-
    round(list.take_upto(Count, Firsts), Max, Log, Prob, N, Shuffle, Wanted, !Best, End0, !IO),
    ( if End0 = continue, Rounds = [_ | _] then
        rounds(Rounds, Firsts, Log, Prob, N, Shuffle, Wanted, !Best, End, !IO)
    else End = End0 ).

:- pred round(list(entry)::in, max_nodes::in, bool::in, problem::in, int::in, bool::in, int::in,
    best::in, best::out, end::out, io::di, io::uo) is det.
round([], _, _, _, _, _, _, !Best, End, !IO) :-
    !.Best = best(_, _, Found),
    End = ( if Found = 0 then continue else placed_end ).
round([First | Firsts], Max, Log, Prob, N, Shuffle, Wanted, !Best, End, !IO) :-
    call_search(Log, Prob, First ^ e_id, N, Max, Shuffle, Res, _, !IO),
    (
        Res = placed(L),
        R = reward(Prob, N, L),
        !.Best = best(R0, L0, F0),
        !:Best = ( if R > R0 then best(R, triples(L), F0 + 1) else best(R0, L0, F0 + 1) )
    ;
        ( Res = node_limit ; Res = exhausted )
    ),
    !.Best = best(_, _, Found),
    ( if Found >= Wanted then End = placed_end
    else if Res = exhausted, Found = 0 then End = exhausted_end
    else round(Firsts, Max, Log, Prob, N, Shuffle, Wanted, !Best, End, !IO) ).

%---------------------------------------------------------------------------%
% For the browser build: words separated by spaces, seed -1 = none.
% The answer is "outcome reward id:start:dir,..." on a Size x Size grid.

:- pred solve(string::in, int::in, int::in, string::out, io::di, io::uo) is det.
:- pragma foreign_export("C", solve(in, in, in, out, di, uo), "search_solve").
solve(Words, Size, Seed, Answer, !IO) :-
    Task = task("request", "", Size, unlimited, Seed, 1, list.map(string.to_char_list, string.words(Words))),
    run(no, Task, Out, !IO),
    ( Out = o_request(O, R, Ts), Answer = string.format("%s %d %s", [s(O), i(R), s(layout_text(Ts))])
    ; ( Out = o_search(_, _) ; Out = o_enum(_, _) ), Answer = "" ).
