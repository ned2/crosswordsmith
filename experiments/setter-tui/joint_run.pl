% swipl joint_run.pl -- LISTS SIZE SECONDS THREADS OUT [option=value ...]
%   LISTS holds wl(Count, Index, [WORD, ...]) facts. One line per grid goes to OUT:
%   Count/Index|held|filled|score|mask|fill, best first. SECONDS is CPU per list.
%   Options: touch, touch_cost, blocks, dict, want, seed.
:- set_prolog_flag(verbose_load, silent).
:- set_prolog_flag(stack_limit, 2_000_000_000).
% One seed per thread, as in server.pl; before core.pl is loaded.
:- thread_local crosswordsmith_core:search_seed/1, crosswordsmith_core:prng_state/1.
:- prolog_load_context(directory, D), atom_concat(D, '/../../load.pl', L), consult(L).
:- use_module(joint).
:- use_module(match).
:- use_module(warm).
:- use_module(library(thread)).
:- dynamic wl/3, here/1.
:- prolog_load_context(directory, D), assertz(here(D)).
:- initialization(( catch(main, E, ( print_message(error, E), halt(1) )) -> halt ; halt(1) )).

main :-
    current_prolog_flag(argv, Args), Args = [Lists, SizeA, SecsA, ThreadsA, Out|Opts0],
    maplist(atom_number, [SizeA, SecsA, ThreadsA], [N, Secs, Threads]),
    maplist([A, O]>>( atomic_list_concat([K, V0], =, A), ( atom_number(V0, V) -> true ; V = V0 ), O =.. [K, V] ),
            Opts0, Opts),
    here(Dir),
    ( memberchk(dict(DN), Opts) -> true ; DN = 'brit.txt' ),
    atomic_list_concat([Dir, '/data/', DN], DF),
    atomic_list_concat([Dir, '/../../rubrics/cryptic-', N, '.json'], Rubric),
    warm_dict(DF, Dict), dict_masks(Dict, DM), joint_tables(N, Opts, Tables),
    setup_call_cleanup(open(Lists, read, S), read_lists(S), close(S)),
    findall(K/I-Ws, wl(K, I, Ws), Jobs),
    setup_call_cleanup(open(Out, write, O),
        ( each_in(Threads, one(Dict, DM, Tables, [seconds(Secs), rubric(Rubric)|Opts], O), Jobs) ),
        close(O)).
read_lists(S) :- repeat, read(S, T), ( T == end_of_file -> ! ; assertz(T), fail ).
each_in(T, G, Jobs) :- findall(call(G, J), member(J, Jobs), Gs), concurrent(T, Gs, []).

one(Dict, DM, Tables, Opts, O, K/I-Ws) :-
    joint_search(Dict, DM, Tables, Ws, Opts, Grids, stats(Tries, NF, First, Used)),
    findall(T, member(grid(K, T, _, _, _), Grids), Full), length(Full, NFull), length(Grids, NG),
    foldl([grid(H, _, _, _, _), A, B]>>( B is max(A, H) ), Grids, 0, Best),
    findall(H-T-Sc, member(grid(H, T, Sc, _, _), Grids), Top0), ( Top0 = [Top|_] -> true ; Top = none ),
    with_output_to(string(Str), forall(member(G, Grids), line(K/I, G))),
    with_mutex(out, ( write(O, Str), flush_output(O),
        format("~w/~w tries ~w found ~w shown ~w full ~w most held ~w top(held-touch-score) ~w first ~w cpu ~1f~n",
               [K, I, Tries, NF, NG, NFull, Best, Top, First, Used]), flush_output )).
line(KI, grid(H, _, Sc, Mask, Fill)) :-
    atomic_list_concat(Mask, '/', M),
    findall(A, ( member(word(D, R, C, T), Fill), atomic_list_concat([D, R, C, T], ':', A) ), As),
    atomic_list_concat(As, ' ', F), format("~w|~w|filled|~w|~w|~w~n", [KI, H, Sc, M, F]).
