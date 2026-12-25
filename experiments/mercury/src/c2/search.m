% search.m (C2) - the M2 search written in C (search_c.h), behind the same interface.
% The yardstick for how much Mercury costs over C.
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
:- import_module char, int, string, uint64.
:- type layout ---> layout(list(triple), int).      % newest first, reward

:- pragma foreign_decl("C", local, "#include ""src/c2/search_c.h""").

search_layout(problem(Es, _), First, N, Limit, Shuffle, Outcome, Nodes, !IO) :-
    ( Limit = unlimited, Max = int.max_int ; Limit = nodes(Max) ),
    prng_state(R0, !IO),
    c_search(words(Es), First, N, Max, ( if Shuffle = yes then 1 else 0 ), R0, R, Status, Nodes, Digest, Plain, !IO),
    seed(R, !IO),
    trace [compile_time(flag("digest")), io(!TIO)] set_digest(Digest, Plain, !TIO),
    ( if Status = 1 then
        list.length(Es, K), read_layout(K - 1, Ts, !IO), c_reward(Reward, !IO),
        Outcome = placed(layout(Ts, Reward))
    else Outcome = ( if Status = 2 then node_limit else exhausted ) ).

enumerate(problem(Es, _), N, Layouts, Placements, !IO) :-
    c_enumerate(words(Es), N, Layouts, Placements, Digest, Plain, !IO),
    trace [compile_time(flag("digest")), io(!TIO)] set_digest(Digest, Plain, !TIO).

triples(layout(Ts, _)) = Ts.
reward(_, _, layout(_, R)) = R.

:- func words(list(entry)) = string.
words(Es) = string.join_list(" ", list.map((func(E) = string.from_char_list(E ^ e_letters)), Es)).

:- pred read_layout(int::in, list(triple)::out, io::di, io::uo) is det.
read_layout(I, Ts, !IO) :-
    ( if I < 0 then Ts = []
    else
        c_placed(I, ID, Start, Down, !IO), read_layout(I - 1, Ts1, !IO),
        Ts = [t(ID, Start, ( if Down = 0 then across else down )) | Ts1] ).

:- pred c_search(string::in, int::in, int::in, int::in, int::in, uint64::in, uint64::out, int::out, int::out,
    uint64::out, int::out, io::di, io::uo) is det.
:- pragma foreign_proc("C", c_search(Ws::in, First::in, N::in, Max::in, Sh::in, R0::in, R::out, St::out, Nodes::out,
    D::out, P::out, _IO0::di, _IO::uo), [promise_pure, will_not_call_mercury, thread_safe],
    "St = c2_search(Ws, First, N, Max, Sh, R0); R = rng; Nodes = nodes; D = digest; P = plain;").
:- pred c_enumerate(string::in, int::in, int::out, int::out, uint64::out, int::out, io::di, io::uo) is det.
:- pragma foreign_proc("C", c_enumerate(Ws::in, N::in, L::out, Ps::out, D::out, P::out, _IO0::di, _IO::uo),
    [promise_pure, will_not_call_mercury, thread_safe],
    "counting = 1; c2_search(Ws, 1, N, INTPTR_MAX, 0, 0); counting = 0; L = layouts; Ps = placements; D = digest; P = plain;").
:- pred c_placed(int::in, int::out, int::out, int::out, io::di, io::uo) is det.
:- pragma foreign_proc("C", c_placed(I::in, ID::out, S::out, Dn::out, _IO0::di, _IO::uo),
    [promise_pure, will_not_call_mercury, thread_safe], "ID = out_id[I]; S = out_at[I] >> 1; Dn = out_at[I] & 1;").
:- pred c_reward(int::out, io::di, io::uo) is det.
:- pragma foreign_proc("C", c_reward(R::out, _IO0::di, _IO::uo),
    [promise_pure, will_not_call_mercury, thread_safe], "R = out_reward;").
