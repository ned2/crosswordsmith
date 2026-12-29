% warm.pl - SPIKE: fill from a dictionary that stays loaded.
%
% The shipped `fill` reads its dictionary on every run. Here the parsed
% dictionary is cached on disk without the ordset index, which the §8.4c search
% never reads once it has the letter masks, and is then kept by the caller:
%   dict(DictByLen, MaskAssoc, Scores)
%
% Reaches into crosswordsmith_fill internals on purpose (it is a spike): a real
% version needs one exported entry point there.

:- module(warm, [ warm_dict/2, warm_fill/6 ]).

:- use_module(library(fastrw)).
:- use_module(library(lists)).
:- use_module(library(apply)).
:- use_module(library(option)).
:- use_module(library(assoc)).

%   warm_dict(+TextFile, -Dict): from data/<name>.<hash>.bin when that is newer than
%   the text file, else parse and write the cache.
warm_dict(File, Dict) :-
    file_base_name(File, Base),
    module_property(warm, file(Here)), file_directory_name(Here, Dir),
    absolute_file_name(File, Abs), term_hash(Abs, Hash),     % same name, other folder: other cache
    format(atom(Bin), '~w/data/~w.~w.bin', [Dir, Base, Hash]),
    time_file(File, T0),
    current_prolog_flag(version, V),
    (   exists_file(Bin), time_file(Bin, T1), T1 >= T0,
        catch(read_bin(Bin, V, Dict), _, fail)
    ->  true
    ;   crosswordsmith_fill:load_dict(File, [min_score(1)], ByLen, Index, Scores),
        crosswordsmith_fill:build_masks(Index, Masks),
        Dict = dict(ByLen, Masks, Scores),
        atom_concat(Bin, '.new', New),
        setup_call_cleanup(open(New, write, O, [type(binary)]),
                           fast_write(O, V-Dict), close(O)),
        rename_file(New, Bin)
    ).

read_bin(Bin, V, Dict) :-
    setup_call_cleanup(open(Bin, read, I, [type(binary)]),
                       fast_read(I, V-Dict), close(I)).

%   warm_fill(+Dict, +Mask, +Locks, +Options, -Outcome, -Words) is det.
%   Mask: list of strings. Locks: word(Dir, Row, Col, Text) pins a whole answer
%   (which need not be in the dictionary); letter(Row, Col, Char) pins one cell.
%   Options: budget(Inferences), seed(N) for a different fill, ban(Words) not to use.
%   Outcome: filled | infeasible | not_proven | bad_lock(Lock).
%   Words: [word(Dir, Row, Col, Text), ...] for every slot.
warm_fill(dict(ByLen, Masks, _), MaskRows, Locks, Options, Outcome, Words) :-
    length(MaskRows, N),
    maplist(string_chars, MaskRows, Mask),
    crosswordsmith_fill:fill_grid_term(grid(spike, N, Mask), N, Slots, CellVar),
    apply_locks(Locks, N, Slots, CellVar, Bad),
    (   Bad = [Lock|_]
    ->  Outcome = bad_lock(Lock), Words = []
    ;   exclude(pinned(Locks, N), Slots, Search),
        option(budget(B), Options, 100_000_000),
        option(seed(Seed), Options, -1),
        option(ban(Ban), Options, []),
        findall(W, member(word(_, _, _, W), Locks), Pinned),
        append(Pinned, Ban, Used0), maplist(atom_chars, Used0, Used),   % letter lists, as the search holds them
        Goal = ( crosswordsmith_fill:fill_search(Search, ByLen, none, masks(Masks), Used)
               -> R = filled ; R = infeasible ),
        setup_call_cleanup(
            crosswordsmith_core:set_search_seed(Seed),
            call_with_inference_limit(Goal, B, Limit),
            crosswordsmith_core:set_search_seed(-1)),
        ( Limit == inference_limit_exceeded -> Outcome = not_proven ; Outcome = R ),
        ( Outcome == filled -> maplist(slot_word(N), Slots, Words) ; Words = [] )
    ).

% Not `member(L, Locks), \+ apply_lock(L, ..)`: \+ would undo the bindings.
apply_locks([], _, _, _, []).
apply_locks([L|Ls], N, Slots, CellVar, Bad) :-
    (   apply_lock(L, N, Slots, CellVar)
    ->  apply_locks(Ls, N, Slots, CellVar, Bad)
    ;   Bad = [L] ).

apply_lock(word(Dir, R, C, Text), N, Slots, _) :-
    Start is R * N + C + 1,
    memberchk(slot(Start, Dir, _, Vars), Slots),
    atom_chars(Text, Vars).
apply_lock(letter(R, C, Ch), N, _, CellVar) :-
    Cell is R * N + C + 1,
    get_assoc(Cell, CellVar, Ch).

pinned(Locks, N, slot(Start, Dir, _, _)) :-
    R is (Start - 1) // N, C is (Start - 1) mod N,
    memberchk(word(Dir, R, C, _), Locks).

slot_word(N, slot(Start, Dir, _, Vars), word(Dir, R, C, Text)) :-
    R is (Start - 1) // N, C is (Start - 1) mod N,
    atom_chars(Text, Vars).
