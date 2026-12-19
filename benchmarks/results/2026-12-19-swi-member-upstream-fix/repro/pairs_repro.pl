:- initialization(main, main).
old_member(El, [H|T]) :- old_member_(T, El, H).
old_member_(_, El, El).
old_member_([H|T], El, _) :- old_member_(T, El, H).
run(Name, N, G) :- garbage_collect, statistics(cputime, T0), ( between(1, N, _), call(G), fail ; true ),
    statistics(cputime, T1), format("~w,~0f~n", [Name, (T1-T0)*1e9/N]).
main :-
    numlist(1, 8, N8), pairs_keys_values(P8, N8, N8),
    numlist(1, 1000, N1000), pairs_keys_values(P1000, N1000, N1000),
    run(old8, 1_000_000, old_member(_-_, P8)),   run(new8, 1_000_000, member(_-_, P8)),
    run(old1000, 10_000, old_member(_-_, P1000)), run(new1000, 10_000, member(_-_, P1000)).
