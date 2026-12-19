% autoload_closure.pl - static proof that every autoload the APP's own code can
% make resolves to a library the browser image ships, and so still resolves
% through the image's trimmed autoload INDEX.pl (build-wasm.sh step 2.6a keeps
% exactly the entries whose target file the image ships).
%
% Run under the WASM node swipl: same SWI commit and library as the browser
% image, but with the FULL library and the full, untrimmed index:
%
%   node $WASM_SWIPL wasm/test/autoload_closure.pl -- \
%        wasm/client/solve_browser.pl wasm/build/preload-profile.txt
%
% It loads the browser load root, then walks every call in the app's own
% (user-class) modules with prolog_codewalk, autoloading switched off so
% nothing loads during the walk. Each callee that is not defined is classified:
%   explicit  an autoload/2 declaration names its file;
%   index     the full autoload index resolves it ('$find_library'/5, the
%             autoloader's own lookup);
%   undefined neither (reported; would be an existence error in any image).
% Every explicit/index target must be in preload-profile.txt. This covers
% every call site, not only the paths the browser battery executes.
%
% Scope: the app's own modules. Library-internal references (e.g. SWI's
% message printing reaching for ansi_term or prolog_stack, which the image
% has never shipped) are outside it: those already fail in the image if
% reached, with or without the trimmed index.
%
% Exit 0 = covered; 1 = a target is not shipped, or a callee is undefined.

:- use_module(library(prolog_codewalk)).
:- use_module(library(apply), [include/3, convlist/3]).
:- use_module(library(aggregate), [aggregate_all/3]).
:- use_module(library(lists), [append/3, member/2]).
:- use_module(library(readutil), [read_file_to_string/3]).
% (imported explicitly so this script itself does not lean on the index)

:- initialization(main, main).

:- dynamic callee/1.

main :-
    current_prolog_flag(argv, Argv),
    append(_, [Root, Profile], Argv),
    load_files(Root, [silent(true)]),
    use_module(library(wasm)),          % prolog.js loads it at engine start
    read_profile(Profile, Shipped),
    % The walk itself calls predicate_property/2, which autoloads: switch
    % autoloading off first. That materializes the explicit autoload/2
    % declarations (named files, never looked up in the index); it cannot
    % define a predicate a module reaches only through the index.
    set_prolog_flag(autoload, false),
    prolog_walk_code([ module_class([user, library]),
                       autoload(false),
                       source(false),
                       trace_reference(_),
                       on_trace(record_callee)
                     ]),
    findall(C, callee(C), Cs0),
    sort(Cs0, Cs),
    length(Cs, NCs),
    format("call sites walked: ~d distinct callees~n", [NCs]),
    (   NCs > 0 -> true
    ;   format("autoload-closure FAILED: walked no callees (vacuous)~n"), halt(1)
    ),
    include(undefined_callee, Cs, Undef),
    convlist(classify(Shipped), Undef, Classified),
    report(Classified, Shipped, Bad),
    (   Bad == []
    ->  format("autoload-closure OK (every app autoload resolves to a shipped library)~n")
    ;   format("autoload-closure FAILED:~n"),
        forall(member(B, Bad), format("  ~w~n", [B])),
        halt(1)
    ).

record_callee(Callee, _Caller, _Location) :-
    (   callee(Callee) -> true ; assertz(callee(Callee)) ).

% Must not autoload: predicate_property(_, defined) would load the very
% library we are asking about. This is prolog_codewalk's own test.
undefined_callee(M:H) :-
    callable(H),
    \+ '$get_predicate_attribute'(M:H, defined, 1).

% classify(+Shipped, +Callee, -Owner-Class-PI-Target) is semidet.
% Owner is `app` (a user-class module) or `lib` (a library module the image
% ships); callers in libraries the image does not ship are dropped.
classify(Shipped, M:H, Owner-Class-(M:N/A)-Target) :-
    owner(M, Shipped, Owner),
    functor(H, N, A),
    (   predicate_property(M:H, autoload(File))
    ->  Class = explicit, Target = File
    ;   '$autoload':'$find_library'(M, N, A, _, Lib)
    ->  Class = index, Target = Lib
    ;   Class = undefined, Target = none
    ).

owner(M, _, app) :-
    module_property(M, class(user)),
    !.
owner(M, Shipped, lib) :-
    module_property(M, class(library)),
    module_property(M, file(F)),
    shipped_name(F, Rel),
    memberchk(Rel, Shipped).

% App callees gate the check. Shipped-library callees are listed for the
% record only: an index autoload of theirs to an unshipped library fails in
% the image with or without the trimmed index (missing file before, unknown
% procedure after), and their undefined callees are conditional code.
report(Classified, Shipped, Bad) :-
    forall(member(Owner, [app, lib]),
           ( aggregate_all(count, member(Owner-_-_-_, Classified), N),
             format("~w callees that would autoload: ~d~n", [Owner, N]),
             forall(member(Owner-Class-PI-Target, Classified),
                    ( status(Class, Target, Shipped, St),
                      format("  ~w ~w ~q -> ~w~n", [St, Class, PI, Target]) ))
           )),
    findall(B, ( member(app-Class-PI-Target, Classified),
                 status(Class, Target, Shipped, St), St \== shipped,
                 B = St-PI-Target ), Bad).

status(undefined, _, _, undefined) :- !.
status(_, Target, Shipped, St) :-
    (   shipped_name(Target, Rel), memberchk(Rel, Shipped)
    ->  St = shipped
    ;   St = not_shipped
    ).

% Map an absolute library path (with or without extension) onto the
% preload-profile.txt spelling: library/<rel>.qlf.
shipped_name(Target, Rel) :-
    current_prolog_flag(home, Home),
    atom_concat(Home, '/library/', LibDir),
    atom_concat(LibDir, Sub, Target),
    file_name_extension(Base, _, Sub),
    atomic_list_concat([library, '/', Base, '.qlf'], Rel).

read_profile(File, Entries) :-
    read_file_to_string(File, S, []),
    split_string(S, "\n", " \t\r", Lines),
    findall(E, ( member(L, Lines), L \== "",
                 \+ sub_string(L, 0, 1, _, "#"),
                 atom_string(E, L) ), Entries).
