% state-trim.pl - leave predicates that nothing in the browser build can call
% out of its saved state. make-state.sh appends this text to its patched copy
% of qsave.pl, so it runs inside module qsave, in the saving process, over the
% exact clauses about to be saved.
%
% SWI-Prolog's own predicates are left out by state-drop.txt, a committed,
% reviewable list. At every save this file proves each entry again and halts
% the build if one does not name a saved predicate of the pinned SWI-Prolog,
% or can be reached. The app's own (mostly the CLI's file loading and
% reporting) go by the same proof but without a list, which every refactoring
% would break: what no verb of browser_dispatch/3 can reach is left out.
%
% "Reached" errs towards keeping. The roots, all kept:
%   - every predicate of library(wasm) and of modules user and prolog;
%   - every dynamic, multifile, thread_local or public predicate: hooks, and
%     what SWI itself declares as called from places a scan cannot see;
%   - every predicate, of any arity, whose name is a word in the names file:
%     SWI's C string literals, atom table and functor table, and all of
%     prolog.js, the worker (which calls browser_dispatch) and the SDK;
%   - every name in the records, flags and Prolog flags the state restores.
% From a kept clause: a call that resolves keeps its target, and ANY other
% atom, functor or string keeps every predicate of that name in every module,
% with up to 8 more arguments (closures called through call/N). So a dropped
% predicate's name appears in no kept clause except as an exact call to a
% different predicate, or with too many arguments. What this cannot see is a
% name assembled at run time; state-replay.mjs traps that.

:- dynamic
    lean_drop/3,                % lean_drop(M, N, A): not saved
    trim_pred/3,                % trim_pred(N, A, M): saved unless dropped
    trim_live/4,                % trim_live(N, A, M, Why)
    trim_seen/2,                % names already spread: N, and A or `any`
    trim_todo/1.

trim_load(NamesFile, DropFile, Mode) :-
    setup_call_cleanup(         % as save_program/3: shows system modules
        ( current_prolog_flag(access_level, Old),
          set_prolog_flag(access_level, system) ),
        ( findall(M, current_module(M), Before),
          trim_load_(NamesFile, DropFile, Mode),
          findall(M, current_module(M), After),
          (   Before == After       % the scan itself must not change the state
          ->  true
          ;   trim_fail('the reachability scan loaded a library'-[])
          )
        ),
        set_prolog_flag(access_level, Old)).

trim_load_(NamesFile, DropFile, Mode) :-
    forall(trim_saved(M, H),
           ( functor(H, N, A), assertz(trim_pred(N, A, M)) )),
    trim_roots(NamesFile),
    trim_spread,
    trim_dead(app, AppDead),
    trim_dead(library, Dead),
    length(Dead, NDead),
    (   NDead > 100, trim_pred('$find_library', 5, '$autoload'),
        trim_live('$undefined_procedure', 4, system, _),
        trim_live(browser_dispatch, 3, crosswordsmith_browser, _)
    ->  true
    ;   trim_fail('the reachability scan is broken: ~d unreachable'-[NDead])
    ),
    (   Mode == update
    ->  trim_write(DropFile, Dead)
    ;   true
    ),
    trim_read(DropFile, Drop),
    trim_check(Drop, Dead),
    forall(( member(M:N/A, Drop) ; member(M:N/A, AppDead) ),
           assertz(lean_drop(M, N, A))),
    length(Drop, NDrop),
    length(AppDead, NApp),
    New is NDead - NDrop,
    format("  state trim: ~d library and ~d app predicates left out, unreachable",
           [NDrop, NApp]),
    (   New > 0
    ->  format(" (~d more library ones could be: --update-drop)", [New])
    ;   true
    ),
    nl.

% trim_dead(+Owner, -PIs): the unreachable predicates of the app's modules or
% of all others.
trim_dead(Owner, Dead) :-
    findall(M:N/A,
            ( trim_pred(N, A, M),
              \+ trim_live(N, A, M, _),
              ( module_property(M, class(user)) -> Owner == app ; Owner == library )
            ),
            Dead0),
    sort(Dead0, Dead).

% The enumeration of save_modules/1 and save_module/2, without C-defined
% predicates.
trim_saved(M, H) :-
    current_module(M),
    M \== qsave,
    \+ lean_skip_module(M),
    P = M:H,
    current_predicate(_, P),
    \+ predicate_property(P, imported_from(_)),
    \+ predicate_property(P, foreign).

trim_roots(NamesFile) :-
    forall(( trim_pred(N, A, M), trim_keep(M, N, A, Why) ),
           trim_mark(M:N/A, Why)),
    setup_call_cleanup(
        open(NamesFile, read, In, [encoding(utf8)]),
        ( repeat,
          read_term(In, Term, []),
          (   Term == end_of_file
          ->  !
          ;   Term = name(Name),
              trim_word(Name, named_in_c_or_js),
              fail
          )
        ),
        close(In)),
    forall(( current_key(K), recorded(K, V) ), trim_term(V, record)),
    forall(( current_flag(F), flag(F, V, V) ), trim_term(F-V, flag)),
    forall(current_prolog_flag(F, V), trim_term(F-V, prolog_flag)).

trim_keep(M, _, _, module(M)) :-
    memberchk(M, [wasm, user, prolog]).
trim_keep(M, N, A, Prop) :-
    functor(H, N, A),
    member(Prop, [(dynamic), (multifile), (thread_local), (public)]),
    predicate_property(M:H, Prop).

trim_mark(M:N/A, Why) :-
    (   trim_live(N, A, M, _)
    ->  true
    ;   assertz(trim_live(N, A, M, Why)),
        assertz(trim_todo(M:N/A))
    ).

trim_word(N, Why) :-            % a word from outside Prolog: any arity
    (   trim_seen(N, any)
    ->  true
    ;   assertz(trim_seen(N, any)),
        forall(trim_pred(N, A, M), trim_mark(M:N/A, Why))
    ).

trim_name(N, A, Why) :-
    (   trim_seen(N, A)
    ->  true
    ;   assertz(trim_seen(N, A)),
        Max is A+8,
        forall(( trim_pred(N, A1, M), A1 >= A, A1 =< Max ),
               trim_mark(M:N/A1, Why))
    ).

trim_term(T, _) :-
    var(T),
    !.
trim_term(T, Why) :-
    atom(T),
    !,
    trim_name(T, 0, Why).
trim_term(T, Why) :-
    string(T),
    !,
    atom_string(N, T),
    trim_name(N, 0, Why).
trim_term(T, Why) :-
    compound(T),
    !,
    compound_name_arity(T, N, A),
    trim_name(N, A, Why),
    forall(arg(_, T, X), trim_term(X, Why)).
trim_term(_, _).

trim_spread :-
    retract(trim_todo(M:N/A)),
    !,
    functor(H, N, A),
    (   predicate_property(M:H, volatile)       % clauses are not saved
    ->  true
    ;   forall(nth_clause(M:H, _, Ref), trim_clause(Ref, M:N/A))
    ),
    trim_spread.
trim_spread.

trim_clause(Ref, Why) :-
    forall('$xr_member'(Ref, X), trim_ref(X, Why)),
    clause(Head, Body, Ref),    % for the strings: '$xr_member'/2 omits them
    trim_strings(Head-Body, Why).

trim_strings(T, Why) :-
    (   compound(T)
    ->  forall(arg(_, T, X), trim_strings(X, Why))
    ;   string(T)
    ->  trim_term(T, Why)
    ;   true
    ).

trim_ref(X, Why) :-
    nonvar(X),
    X = M:H,
    atom(M), callable(H),       % a call, as the procedure it is linked to
    !,
    functor(H, N, A),
    (   trim_pred(N, A, M)
    ->  trim_mark(M:N/A, Why)
    ;   '$get_predicate_attribute'(M:H, foreign, 1) % does not autoload
    ->  true
    ;   trim_name(N, A, Why)    % resolved at run time: any module
    ).
trim_ref(X, Why) :-
    (   compound(X)
    ->  compound_name_arity(X, N, A),
        trim_name(N, A, Why)
    ;   trim_term(X, Why)
    ).

trim_read(File, Drop) :-
    setup_call_cleanup(
        open(File, read, In, [encoding(utf8)]),
        ( findall(PI, ( repeat, read_term(In, PI, []),
                        ( PI == end_of_file -> !, fail ; true ) ), Drop) ),
        close(In)).

trim_check(Drop, Dead) :-
    findall(L, ( member(PI, Drop), \+ memberchk(PI, Dead), trim_bad(PI, L) ), Bad),
    (   Bad == []
    ->  true
    ;   forall(member(L, Bad), format(user_error, "  ~w~n", [L])),
        trim_fail('state-drop.txt does not fit this build. If the entries \c
                   above are expected (pin bump, or newly used library code), \c
                   rerun with --update-drop and review the diff'-[])
    ).

trim_bad(PI, L) :-
    (   PI = M:N/A, trim_pred(N, A, M)
    ->  trim_chain(PI, Chain),
        format(string(L), "~q is reachable: ~q", [PI, Chain])
    ;   format(string(L), "~q is not a predicate this state would save", [PI])
    ).

trim_chain(M:N/A, [M:N/A|T]) :-
    trim_live(N, A, M, Why),
    !,
    trim_chain(Why, T).
trim_chain(Why, [Why]).

trim_write(File, Dead) :-
    setup_call_cleanup(
        open(File, write, Out, [encoding(utf8), newline(posix)]),
        ( format(Out, "% Library predicates left out of the browser's saved state because nothing~n\c
                       % can call them. Generated by make-state.sh --update-drop, proven again at~n\c
                       % every save: see state-trim.pl. Review the diff, do not edit.~n", []),
          forall(member(PI, Dead), format(Out, "~q.~n", [PI])) ),
        close(Out)).

trim_fail(Fmt-Args) :-
    format(user_error, "make-state FAILED: ", []),
    format(user_error, Fmt, Args),
    nl(user_error),
    halt(1).
