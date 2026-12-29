% build_pool.pl - SPIKE: generate a pool of grids once and save it, with the
% matcher's precompiled shapes, as facts in data/pool_<size>.pl (then .qlf).
%
%   swipl build_pool.pl <rubric.json> <how many>
:- prolog_load_context(directory, D), atom_concat(D, '/../../load.pl', L), consult(L).
:- use_module(match).
:- use_module(library(json)).
:- initialization(main, main).

main([RubricFile, CountA]) :-
    atom_number(CountA, M),
    setup_call_cleanup(open(RubricFile, read, S), json_read_dict(S, R0), close(S)),
    ( del_dict(variety, R0, _, R) -> true ; R = R0 ),
    gridgen_run(R, [count(M), pool(M), budget(100_000_000_000)], outcome(Res, _)),
    N = R.size,
    make_directory_path(data),
    format(atom(File), 'data/pool_~w.pl', [N]),
    setup_call_cleanup(open(File, write, O), write_pool(O, N, Res.grids), close(O)),
    qcompile(File),
    length(Res.grids, Len),
    format("~w: ~w grids~n", [File, Len]).

write_pool(O, N, Grids) :-
    format(O, ":- module(pool_~w, [pool_grid/5]).~n", [N]),
    format(O, "% pool_grid(Rank, Score, Mask, Shape, Slots), best score first.~n", []),
    forall(nth1(I, Grids, G),
           ( grid_shape(G.mask, Shape, Slots),
             format(O, "~q.~n", [pool_grid(I, G.score, G.mask, Shape, Slots)]) )).
