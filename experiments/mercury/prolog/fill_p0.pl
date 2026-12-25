% fill_p0.pl - the shipped fill search, for comparison with src/fill.
%   swipl [-O] fill_p0.pl run DICT REPS GRID...    time and result per grid
%   swipl      fill_p0.pl export DICT GRID...      input for bin/fill, on stdout
% Letter masks are built beforehand. Timed: the restart loop (all attempts), which
% leaves out table building and the first propagation. The time spent in garbage
% collection goes to stderr.
:- set_prolog_flag(verbose, silent).
:- use_module(library(prolog_wrap)).
:- use_module(library(time)).
:- prolog_load_context(directory, D), atom_concat(D, '/../../../load.pl', L), user:consult(L),
   atom_concat(D, '/../../../fixtures/', F), nb_setval(fixtures, F).
:- initialization(main, main).

main([Mode, Dict|Args]) :-
    path(Dict, DP),
    crosswordsmith_fill:load_dict(DP, DB, Ix),
    (   Mode == export
    ->  forall(( gen_assoc(Len, DB, Ws), nth0(_, Ws, W) ), ( atomic_list_concat(W, A), format("word ~w ~w~n", [Len, A]) )),
        forall(member(G, Args), export(G))
    ;   Args = [R|Gs], atom_number(R, Reps),
        crosswordsmith_fill:build_masks(Ix, MA), install,
        forall(member(G, Gs), run(G, DB, Ix, masks(MA), Reps))
    ).
path(F, P) :- nb_getval(fixtures, D), atom_concat(D, F, P).

slots(G, Slots) :- path(G, P), crosswordsmith_fill:fill_grid(P, _, Slots, _).
export(G) :-
    slots(G, Slots), length(Slots, N), N1 is N-1, numlist(0, N1, Ids), pairs_keys_values(IdSlots, Ids, Slots),
    crosswordsmith_fill:mac_edges(IdSlots, EdgeA, NE),
    format("grid ~w ~w ~w~n", [G, N, NE]),
    forall(member(Id-slot(_, _, _, Vs), IdSlots), ( length(Vs, L), format("slot ~w ~w~n", [Id, L]) )),
    forall(( gen_assoc(Id, EdgeA, Es), member(e(P, T, TP, E), Es) ), format("edge ~w ~w ~w ~w ~w~n", [Id, P, T, TP, E])).

:- dynamic att/1.
install :-
    M = crosswordsmith_fill,
    wrap_predicate(M:mac_restart_loop(A, _, _, _, _, _, _, _, _, _, _), t0, W1,
                   ( ( A == 1 -> statistics(garbage_collection, [_, _, G|_]), nb_setval(g0, G), statistics(cputime, T), nb_setval(t0, T) ; assert_nodes ), W1 )).
assert_nodes :- nb_getval(cw_mac_attempt_nodes, N), assertz(att(N)).

run(G, DB, Ix, Masks, Reps) :-
    findall(t(Ms, GC)-Res, ( between(1, Reps, _), once_run(G, DB, Ix, Masks, Ms, GC, Res) ), All),
    pairs_keys_values(All, Mss, Ress), sort(Ress, [Res]), msort(Mss, S), length(S, L), M is L//2, nth0(M, S, t(Med, GCMed)),
    format("~w ~3f ~w~n", [G, Med, Res]),
    format(user_error, "~w gc_ms=~w of ~3f~n", [G, GCMed, Med]).
once_run(G, DB, Ix, Masks, Ms, GC, Res) :-
    slots(G, Slots), retractall(att(_)),
    (   catch(call_with_time_limit(120, ( crosswordsmith_fill:fill_search(Slots, DB, Ix, Masks, []) -> R = filled ; R = infeasible )),
              time_limit_exceeded, R = timeout)
    ->  true ),
    statistics(cputime, T1), nb_getval(t0, T0), Ms is (T1-T0)*1000,
    statistics(garbage_collection, [_, _, G1|_]), nb_getval(g0, G0), GC is G1-G0, assert_nodes,
    findall(N, retract(att(N)), Ns), atomic_list_concat(Ns, ',', NA),
    ( R == filled -> findall(A, ( member(slot(_, _, _, Vs), Slots), atomic_list_concat(Vs, A) ), As), atomic_list_concat(As, ',', WA) ; WA = '-' ),
    format(atom(Res), "~w ~w ~w", [R, NA, WA]).
