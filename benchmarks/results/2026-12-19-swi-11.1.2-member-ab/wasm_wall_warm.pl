% Wall-time sampler (global warm-up variant) for arrange search under any swipl (native or WASM node).
% Usage: <swipl> -q wasm_wall.pl -- RepoRoot Reps
% Prints CSV: fixture,grid,inferences,wall_ms (one row per measured rep), after
% one discarded warm-up search per rung. Same goal as inference_parity.pl.
:- set_prolog_flag(verbose, silent).
:- use_module(library(lists), [memberchk/2]).
:- use_module(library(readutil), [read_file_to_terms/3]).
:- use_module(library(statistics), [call_time/2]).
:- initialization(main, main).

rung('fixtures/ladder_15x15_28w.pl', 15).
rung('fixtures/ladder_15x15_32w.pl', 15).
rung('fixtures/ladder_21x21_25w.pl', 21).
rung('fixtures/ladder_09x09_16w.pl', 9).
rung('fixtures/ladder_21x21_80w.pl', 21).
rung('fixtures/ladder_15x15_34w.pl', 15).

main :-
    set_prolog_flag(stack_limit, 2_000_000_000),
    current_prolog_flag(argv, [Root, RepsA]),
    atom_number(RepsA, Reps),
    atom_concat(Root, '/load.pl', Load), ensure_loaded(Load),
    % Global warm-up: one search of every rung before any measurement, so V8 has
    % tiered up the engine code paths every variant uses.
    forall(rung(F, G), warm(Root, F, G)),
    forall(rung(F, G), run(Root, F, G, Reps)).

warm(Root, F, G) :-
    atomic_list_concat([Root, /, F], File),
    read_file_to_terms(File, Terms, []), memberchk(clues(Words), Terms),
    ignore(crosswordsmith_arrange:arrange_best_layout(Words, G, 2_000_000_000, _, _, _)).

run(Root, F, G, Reps) :-
    atomic_list_concat([Root, /, F], File),
    read_file_to_terms(File, Terms, []), memberchk(clues(Words), Terms),
    Goal = crosswordsmith_arrange:arrange_best_layout(Words, G, 2_000_000_000, _, _, _),
    ignore(call_time(Goal, _)),
    file_base_name(F, B),
    forall(between(1, Reps, _),
           ( garbage_collect,
             call_time(Goal, T),
             Ms is T.wall * 1000,
             format("~w,~w,~w,~1f~n", [B, G, T.inferences, Ms]), flush_output )).
