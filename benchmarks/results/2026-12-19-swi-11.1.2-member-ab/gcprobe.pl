:- initialization(main, main).
main :-
    current_prolog_flag(argv, [Root]),
    atom_concat(Root, '/load.pl', L), ensure_loaded(L),
    atom_concat(Root, '/fixtures/ladder_21x21_25w.pl', F),
    read_file_to_terms(F, Ts, []), memberchk(clues(W), Ts),
    G = crosswordsmith_arrange:arrange_best_layout(W, 21, 2_000_000_000, _, _, _),
    forall(between(1, 3, _), ignore(G)),
    garbage_collect,
    statistics(garbage_collection, [GC0, _, GT0|_]),
    statistics(inferences, I0), statistics(cputime, C0), get_time(T0),
    forall(between(1, 10, _), ignore(G)),
    get_time(T1), statistics(cputime, C1), statistics(inferences, I1),
    statistics(garbage_collection, [GC1, _, GT1|_]),
    format("wall/run ~1f ms  cpu/run ~1f ms  inf/run ~d  gcs ~d  gc_ms ~d~n",
           [(T1-T0)*100, (C1-C0)*100, (I1-I0)//10, GC1-GC0, GT1-GT0]).
