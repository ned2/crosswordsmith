% swipl -O member_repro2.pl
% old_member/2 is member/2 as defined in library(lists) before 815d55342.
:- initialization(main, main).

old_member(El, [H|T]) :- old_member_(T, El, H).
old_member_(_, El, El).
old_member_([H|T], El, _) :- old_member_(T, El, H).

run(Name, N, Goal) :-
    garbage_collect,
    statistics(inferences, I0), statistics(cputime, T0),
    ( between(1, N, _), call(Goal), fail ; true ),
    statistics(cputime, T1), statistics(inferences, I1),
    format("~w~t~34|~0f ns/iter  ~1f inferences/iter~n",
           [Name, (T1-T0)*1e9/N, (I1-I0)/N]).

main :-
    numlist(1, 8, N8),       maplist([I,p(I,I)]>>true, N8, L8),
    numlist(1, 1000, N1000), maplist([I,p(I,I)]>>true, N1000, L1000),
    maplist([I,p(I,k)]>>true, N1000, Lk), maplist([I,p(I,q(I))]>>true, N1000, Lq),
    run('loop overhead',              1_000_000, true),
    run('8:    old_member(p(_,_), L)', 1_000_000, old_member(p(_,_), L8)),
    run('8:    member(p(_,_), L)',     1_000_000, member(p(_,_), L8)),
    run('1000: old_member(p(_,_), L)',    10_000, old_member(p(_,_), L1000)),
    run('1000: member(p(_,_), L)',        10_000, member(p(_,_), L1000)),
    run('1000: old_member(p(_,k), L)',    10_000, old_member(p(_,k), Lk)),
    run('1000: member(p(_,k), L)',        10_000, member(p(_,k), Lk)),
    run('1000: old_member(p(_,q(_)), L)', 10_000, old_member(p(_,q(_)), Lq)),
    run('1000: member(p(_,q(_)), L)',     10_000, member(p(_,q(_)), Lq)),
    run('8:    old_member(p(3,_), L)', 1_000_000, old_member(p(3,_), L8)),
    run('8:    member(p(3,_), L)',     1_000_000, member(p(3,_), L8)),
    run('8:    old_member(X, L)',      1_000_000, old_member(_, L8)),
    run('8:    member(X, L)',          1_000_000, member(_, L8)).
