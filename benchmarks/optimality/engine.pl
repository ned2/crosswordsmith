% Engine side of the trial. Reads the shipped engine; changes nothing.
%   swipl engine.pl words REPO FIXTURE N   -> JSON {n, words, default, placed}
%   swipl engine.pl check REPO < layouts.json -> one "ok REWARD" / "illegal" per layout
:- use_module(library(json)).
:- initialization(main, main).
setup(Repo) :-
    working_directory(_, Repo),
    load_files(['load.pl','benchmarks/bench_fixture.pl'], [silent(true)]),
    crosswordsmith_core:set_search_seed(-1),
    crosswordsmith_core:reset_search_memos.
:- discontiguous main/1.
main([words,Repo,F,NA]) :- !,
    setup(Repo), atom_number(NA, N), entries(F, Ws),
    findall(S, ( member(W,Ws), crosswordsmith_core:entry_letters(W,Ls), atomic_list_concat(Ls,S) ), Ss),
    crosswordsmith_arrange:arrange_best_layout(Ws, N, Placed, R, _),
    out(Placed, N, P),
    json_write_dict(current_output, _{name:F, n:N, words:Ss, default:R, placed:P}, [width(0)]), nl.
main([check,Repo]) :-
    setup(Repo),
    json_read_dict(user_input, Ds, [value_string_as_atom(true)]),
    forall(member(D,Ds), check(D)).
entries(ned, [['ABOUT'],['CREATIONS'],['PUBLICATIONS'],['BLOG'],['CROSSWORD'],['GITHUB']]) :- !.
entries(F, Ws) :- atomic_list_concat(['fixtures/',F,'.pl'],P), bench_fixture:load_arrange_fixture(P,Ws).
out(Placed, N, P) :-
    findall(_{word:A,r:Rw,c:C,d:D},
            ( member(PW,Placed), crosswordsmith_core:pw_letters(PW,Ls), atomic_list_concat(Ls,A),
              crosswordsmith_core:pw_start(PW,S), crosswordsmith_core:pw_dir(PW,D),
              Rw is (S-1)//N, C is (S-1) mod N ), P).
% Legal iff SOME order places every word through the engine's own assign_word/9,
% each word after the first sharing a cell with an earlier one.
check(D) :-
    N = D.n, crosswordsmith_core:init_gs(N, GS),
    findall(w(A,Ls,Len,S,Dir), ( member(X,D.placed), A=X.word, atom_chars(A,Ls), length(Ls,Len),
                                 S is X.r*N+X.c+1, atom_string(Dir,X.d) ), Ws),
    (   go(Ws, [], N, GS, Placed)
    ->  crosswordsmith_arrange:arrange_weights(WC,WT),
        crosswordsmith_arrange:layout_reward(WC,WT,Placed,R),
        format("ok ~w~n",[R])
    ;   format("illegal~n") ).
go([], P, _, _, P).
go(Ws, P0, N, GS, P) :-
    select(w(A,Ls,Len,S,Dir), Ws, Rest),
    crosswordsmith_core:assign_word(A,Ls,Len,S,Dir,N,GS,PW,GS),
    ( P0 == [] -> true
    ; crosswordsmith_core:pw_cells(PW,Cs), once(( member(Q,P0), crosswordsmith_core:pw_cells(Q,Qs), member(C,Cs), memberchk(C,Qs) )) ),
    go(Rest, [PW|P0], N, GS, P).
% swipl engine.pl all REPO < [{n, words}] -> per list, a JSON line of every layout from all_layouts/3
main([all,Repo]) :-
    setup(Repo), json_read_dict(user_input, Ds, [value_string_as_atom(true)]),
    forall(member(D,Ds),
           ( findall([A], member(A,D.words), Ws), N = D.n, crosswordsmith_core:reset_search_memos,
             findall(P, ( crosswordsmith_layout_search:all_layouts(Ws,N,Pl), out(Pl,N,P) ), Ps),
             json_write_dict(current_output, Ps, [width(0)]), nl )).
% swipl engine.pl gap REPO FROM TO < [{name, n, words}] -> per list, a JSON line with the reward of the
% default layout and of each seed FROM..TO (-1: no layout), through the same call as the CLI
main([gap,Repo,A,B]) :-
    setup(Repo), maplist(atom_number, [A,B], [From,To]),
    json_read_dict(user_input, Ds, [value_string_as_atom(true)]),
    forall(member(D,Ds),
           ( findall([W], member(W,D.words), Ws),
             reward(-1, Ws, D.n, R),
             findall(S, ( between(From,To,Seed), reward(Seed, Ws, D.n, S) ), Rs),
             json_write_dict(current_output, _{name:D.name, default:R, seeds:Rs}, [width(0)]), nl )).
reward(Seed, Ws, N, R) :-
    crosswordsmith_core:set_search_seed(Seed),
    crosswordsmith_arrange:arrange_best_layout(Ws, N, _, R, _),
    crosswordsmith_core:set_search_seed(-1).
