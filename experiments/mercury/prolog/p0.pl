% p0.pl - run the shipped Prolog search on a task file.
%
%   swipl [-O] p0.pl -- check TASKS                 results + path digests
%   swipl [-O] p0.pl -- bench TASKS ID REPS [warm]  CPU ms per repetition
%   swipl        p0.pl -- dump FIXTURE...           fixture words, one line each
%
% Task line:  KIND ID N LIMIT SEED FIRST WORD...
%   KIND   search (one search_layout/7), request (restart schedule + best
%          layout) or enum (all_layouts/3)
%   LIMIT  node limit or inf (search only); SEED -1 = none; FIRST 1-based index
%
% The engine is not edited. In check mode the path digest is added from outside
% with library(prolog_wrap); bench mode wraps nothing.

:- set_prolog_flag(verbose, silent).
:- use_module(library(prolog_wrap)).
:- use_module(library(readutil)).
:- use_module(library(time)).
:- prolog_load_context(directory, D),
   atom_concat(D, '/../../../load.pl', Load),
   user:consult(Load),
   ( getenv('C1', _) -> atom_concat(D, '/../src/c1/c1.pl', C1), user:consult(C1) ; true ).

:- initialization(main, main).

main([check, File]) :- !, install_digest, tasks(File, Ts), forall(member(T, Ts), check_limited(T)).
main([bench, File, ID, Reps|Opt]) :- !,
    atom_number(Reps, R), tasks(File, Ts), memberchk(task(K,ID,N,L,S,F,Ws), Ts),
    ( Opt == [warm] -> Reset = false ; Reset = true ),
    T = task(K,ID,N,L,S,F,Ws),
    run(T, true, _),
    forall(between(1, R, _),
           ( statistics(cputime, T0), run(T, Reset, Out), statistics(cputime, T1),
             Ms is (T1-T0)*1000, summary(Out, Sum), format("~3f ~w~n", [Ms, Sum]) )).
main([dump|Files]) :- !, forall(member(F, Files), dump(F)).
main([exec, File|Args]) :- !, user:consult(File), user:go(Args).   % probes
main([noop]).

dump(F) :-
    read_file_to_terms(F, Terms, []), memberchk(clues(Cs), Terms),
    findall(A, ( member(E, Cs), crosswordsmith_metrics:word_letters(E, Ls, _), atomic_list_concat(Ls, A) ), As),
    file_base_name(F, B), file_name_extension(Base, _, B),
    atomic_list_concat([Base|As], ' ', Line), writeln(Line).

tasks(File, Ts) :-
    read_file_to_string(File, S, []), split_string(S, "\n", "\r ", Ls),
    findall(T, ( member(L, Ls), L \== "", \+ sub_string(L, 0, _, _, "#"), parse(L, T) ), Ts).
parse(L, task(K, ID, N, Lim, Seed, First, Ws)) :-
    split_string(L, " ", " ", [K0,ID0,N0,Lim0,S0,F0|W0]),
    atom_string(K, K0), atom_string(ID, ID0), number_string(N, N0),
    ( Lim0 == "inf" -> Lim = inf ; number_string(Lim, Lim0) ),
    number_string(Seed, S0), number_string(First, F0),
    findall([W], ( member(X, W0), atom_string(W, X) ), Ws).

% run(+Task, +ResetMemos, -Out)
run(task(K, _, N, Lim, Seed, First, Ws), Reset, Out) :-
    set_search_seed(Seed),
    ( Reset == true -> reset_search_memos ; true ),
    ( Seed >= 0 -> Shuffle = true ; Shuffle = false ),
    run_(K, N, Lim, Shuffle, First, Ws, Out).

run_(search, N, Lim, Shuffle, First, Ws, search(R, Nodes)) :-
    nth1(First, Ws, F),
    crosswordsmith_layout_search:search_layout(Ws, F, N, Lim, Shuffle, R, Nodes).
run_(request, N, _, _, _, Ws, request(Outcome, Reward, Placed)) :-
    M = crosswordsmith_arrange,
    M:first_words(Ws, Firsts), M:layouts_to_compare(Ws, Wanted),
    Best = best(-1, none, 0),
    findall(round(C, X), M:search_round(C, X), Rounds),
    M:search_rounds(Rounds, Firsts, Ws, N, Wanted, Best, End),
    Best = best(Reward, Placed, _),
    ( Placed \== none -> Outcome = placed ; End == exhausted -> Outcome = infeasible ; Outcome = not_proven ).
run_(enum, N, _, _, _, Ws, enum(Layouts, Placements)) :-
    C = c(0, 0),
    forall(crosswordsmith_layout_search:all_layouts(Ws, N, P),
           ( crosswordsmith_arrange:placement_count(P, N, X),
             arg(1, C, A), A1 is A+1, nb_setarg(1, C, A1),
             arg(2, C, B), B1 is B+X, nb_setarg(2, C, B1), enum_hook(P) )),
    C = c(Layouts, Placements).

:- dynamic hooked/0.
enum_hook(P) :- ( hooked -> hash_layout(P) ; true ).

summary(search(R, N), S) :- functor(R, F, _), format(atom(S), "~w ~w", [F, N]).
summary(request(O, R, _), S) :- format(atom(S), "~w ~w", [O, R]).
summary(enum(A, B), S) :- format(atom(S), "~w ~w", [A, B]).

% --- digests -------------------------------------------------------------------

step(V) :- nb_getval(digest, H), H1 is ((H xor V) * 0x100000001B3) /\ 0xFFFFFFFFFFFFFFFF, nb_setval(digest, H1).
dirbit(across, 0).
dirbit(down, 1).
hash_ids(Ts) :- forall(member(T, Ts), ( arg(1, T, ID), step(ID) )).
hash_place(Dir, Start) :- dirbit(Dir, B), V is Start*2+B, step(V).
hash_layout(P) :- step(1000003), forall(member(PW, P), ( arg(1, PW, A), nb_getval(ids, Ws), once(nth1(I, Ws, [A|_])), step(I), arg(4, PW, D), arg(6, PW, S), hash_place(D, S) )).
bump(K) :- nb_getval(K, N), N1 is N+1, nb_setval(K, N1).

fresh :- nb_setval(digest, 0xCBF29CE484222325), nb_setval(plain, 0).

install_digest :-
    assertz(hooked),
    M = crosswordsmith_layout_search,
    wrap_predicate(M:order_words(_, Ones, Twos, _), digest, W1,
                   ( user:bump(plain), user:step(1000001), user:hash_ids(Ones), user:step(1000002), user:hash_ids(Twos), W1 )),
    wrap_predicate(M:narrow_window(Dir, Start, _, _, _, _, _), digest, W2, ( user:hash_place(Dir, Start), W2 )),
    wrap_predicate(M:remove_word(Ws, ID, _), digest, W3, ( user:step_id(Ws, ID), W3 )),
    wrap_predicate(M:search_layout(Words, F, _, Max, _, R, Nodes), digest, W4,
                   ( user:fresh, W4, user:report_call(Words, F, Max, R, Nodes) )).

% remove_word/3 is recursive and recursive calls are wrapped too: hash only at
% the outer call, seen as the list that has the ID in it for the first time.
step_id(Ws, ID) :- nb_getval(digest, H0), ( nb_current(last_rm, r(H0, ID)) -> true ; step(ID), nb_getval(digest, H1), nb_setval(last_rm, r(H1, ID)) ), Ws = [_|_].

prng(S) :- ( crosswordsmith_core:prng_state(S0) -> S = S0 ; S = 0 ).

report_call(Words, [FA|_], Max, R, Nodes) :-
    once(nth1(FI, Words, [FA|_])), functor(R, F, _),
    nb_getval(digest, H), nb_getval(plain, Plain0), prng(S),
    ( R = placed(P) -> layout_text(Words, P, T) ; T = '-' ),
    format("  call first=~w max=~w ~w nodes=~w plain=~w digest=~16r prng=~16r layout=~w~n", [FI, Max, F, Nodes, Plain0, H, S, T]).

layout_text(Words, P, T) :-
    findall(X, ( member(PW, P), arg(1, PW, A), once(nth1(I, Words, [A|_])), arg(4, PW, D), dirbit(D, B), arg(6, PW, S), format(atom(X), "~w:~w:~w", [I, S, B]) ), Xs),
    atomic_list_concat(Xs, ',', T).

check(T) :-
    T = task(K, ID, _, _, _, _, Ws),
    nb_setval(ids, Ws), nb_setval(last_rm, none), fresh,
    format("~w ~w~n", [K, ID]),
    run(T, true, Out),
    ( Out = request(O, R, P) -> ( P == none -> L = '-' ; layout_text(Ws, P, L) ), format("  request ~w reward=~w layout=~w~n", [O, R, L])
    ; Out = enum(A, B) -> nb_getval(digest, H), nb_getval(plain, Pl), format("  enum layouts=~w placements=~w plain=~w digest=~16r~n", [A, B, Pl, H])
    ; true ).

% A few searches never came back: has_legal_order had no node limit until A-F2. Such
% tasks are reported on stderr and left out (see tasks/oracle.sh).
check_limited(T) :-
    T = task(_, ID, _, _, _, _, _),
    catch(( with_output_to(string(S), call_with_time_limit(20, check(T))), write(S) ),
          time_limit_exceeded, format(user_error, "DROPPED ~w~n", [ID])).
