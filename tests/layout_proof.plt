% tests/layout_proof.plt - plunit tests for layout_proof.pl, the search that
% decides whether a word list has a layout.

:- use_module(library(plunit)).
:- use_module(library(lists)).
:- use_module(library(apply)).
:- use_module(library(random)).
:- use_module(library(yall)).    % test-body lambdas
:- use_module(library(debug)).   % assertion/1

:- begin_tests(layout_proof).

lp_words(Answers, Words) :-
    maplist([A,[A]]>>true, Answers, Words).

% The layouts of a list, counted by this search and by layout_search.pl. Both
% count those with the first of the longest words across.
lp_count(Words, N, Count) :-
    aggregate_all(count,
                  crosswordsmith_layout_proof:layout_of(Words, N, limit(nodes(0), inf), _),
                  Count).
lp_other_count(Words, N, Count) :-
    crosswordsmith_core:reset_search_memos,
    crosswordsmith_arrange:words_longest_first(Words, Sorted),
    aggregate_all(count, crosswordsmith_layout_search:all_layouts(Sorted, N, _), Count).

% The last two need close_ring/5 in layout_search.pl; here they need nothing
% special.
lp_list(3, ['BA','AB']).
lp_list(3, ['ABB','BCC','BC']).
lp_list(3, ['CD','CDE','DBB','BDF']).
lp_list(4, ['ABBC','CB','AAB','CC','CAAB']).
lp_list(5, ['CAT','DAD']).
lp_list(9, ['CAT','DAD']).          % larger than any layout of them
lp_list(5, ['BBA','BABB','BAB','BBBA','BBAA','AA','AB','AAAA']).
lp_list(4, ['ABA','AB','BA','BB','BBA','AAA','AA','ABB']).

test(counts_match_the_other_search, [forall(lp_list(N, Answers))]) :-
    lp_words(Answers, Words),
    lp_count(Words, N, Count),
    lp_other_count(Words, N, Other),
    assertion(Count == Other).

test(counts_match_on_random_lists, [setup(set_random(seed(7)))]) :-
    numlist(1, 60, Is),
    maplist([_]>>( random_between(3, 5, N), random_between(2, 5, K),
                   random_between(2, 5, Letters),
                   findall(A, ( between(1, K, _), random_answer(N, Letters, A) ), As0),
                   sort(As0, As), lp_words(As, Words),
                   lp_count(Words, N, Count), lp_other_count(Words, N, Other),
                   assertion(Count-As == Other-As) ),
            Is).

random_answer(N, Letters, Answer) :-
    random_between(2, N, Len),
    length(Codes, Len),
    maplist({Letters}/[C]>>( random_between(1, Letters, I), C is 0'A + I - 1 ), Codes),
    atom_codes(Answer, Codes).

test(every_layout_once) :-
    lp_words(['AABA','AABB','BBAB','BBBB','BB','BA','AA'], Words),
    findall(Key,
            ( crosswordsmith_layout_proof:layout_of(Words, 5, limit(nodes(0), inf), Placed),
              findall(A-S-D, ( member(PW, Placed), lp_place(PW, A, S, D) ), Key0),
              msort(Key0, Key) ),
            Keys),
    sort(Keys, Distinct),
    assertion(Keys \== []),
    assertion(same_length(Keys, Distinct)).

lp_place(PW, Answer, Start, Dir) :-
    crosswordsmith_core:pw_answer(PW, Answer),
    crosswordsmith_core:pw_start(PW, Start),
    crosswordsmith_core:pw_dir(PW, Dir).

% Newest first: each word can be placed where it is, after those behind it.
test(layout_is_in_a_legal_order,
     [forall(member(File-N, ['fixtures/spread_09x09_10w.pl'-9,
                             'fixtures/spread_11x11_16w.pl'-11]))]) :-
    load_clues(File, Words),
    prove_layout(Words, N, inf, Result, _),
    assertion(Result = placed(_)),
    Result = placed(Placed),
    assertion(same_length(Placed, Words)),
    reverse(Placed, Order),
    crosswordsmith_core:init_gs(N, GS0),
    foldl(lp_place_again(N), Order, []-GS0, _).

lp_place_again(N, PW, Placed-GS0, [PW|Placed]-GS) :-
    crosswordsmith_core:pw_letters(PW, Letters),
    lp_place(PW, Answer, Start, Dir),
    length(Letters, Len),
    ( Placed == [] -> true ; assertion(lp_crosses(PW, Placed)) ),
    crosswordsmith_core:assign_word(Answer, Letters, Len, Start, Dir, N, GS0, _, GS).

lp_crosses(PW, Placed) :-
    crosswordsmith_core:pw_cells(PW, Cells),
    member(Other, Placed),
    crosswordsmith_core:pw_cells(Other, OtherCells),
    member(Cell, Cells),
    memberchk(Cell, OtherCells), !.

test(one_word) :-
    prove_layout([['CAT']], 3, inf, Result, _),
    assertion(Result = placed([pw('CAT', ['C','A','T'], [1,2,3], across, 3, 1, 3, _)])).
test(word_longer_than_the_grid, Result-Nodes == exhausted-0) :-
    prove_layout([['CAT'], ['TIGER']], 4, inf, Result, Nodes).

% No layout can connect these, on any grid, so nothing is searched.
test(words_without_shared_letters, Result-Nodes == exhausted-0) :-
    lp_words(['CAT','TAR','DOG','GOOD'], Words),
    prove_layout(Words, 100, inf, Result, Nodes).
test(letters_shared_through_other_words, Result = placed(_)) :-
    lp_words(['CAT','DOG','COD'], Words),
    prove_layout(Words, 5, inf, Result, _).

test(node_limit_is_reported, Result-Nodes == node_limit-5) :-
    load_clues('fixtures/ladder_09x09_17w.pl', Words),
    prove_layout(Words, 9, 5, Result, Nodes).

% The integers of this one would be too long to work with.
test(too_many_positions, Result-Nodes == node_limit-0) :-
    findall([A], ( member(C1, [a,b,c,d,e]), member(C2, [f,g,h,i]), member(C3, [j,k]),
                   atomic_list_concat([C1, C2, C3, z], A) ),
            Words),
    prove_layout(Words, 100, inf, Result, Nodes).

% Emptying the tables changes the work, not the search.
test(full_tables_change_nothing) :-
    S = s(g, cover(old), match(old), info(old, _), masks, limit, room(4, 5)),
    crosswordsmith_layout_proof:keep(2, info(_, _), new, 3, S),
    assertion(S = s(_, cover(old), match(old), info(old, _), _, _, room(1, 5))),
    S = s(_, _, _, Info, _, _, _),
    crosswordsmith_layout_proof:keep(2, Info, new, 3, S),
    assertion(S =@= s(g, cover(none), match(none), info(none, new), masks, limit, room(2, 5))).

test(exports_leave_no_choicepoints,
     [forall(member(Answers-N-Max, [['CAT','DAD']-5-inf, ['CAT','DAD']-5-1,
                                    ['CAT','DOG']-5-inf]))]) :-
    lp_words(Answers, Words),
    call_cleanup(prove_layout(Words, N, Max, _, _), Det = true),
    assertion(Det == true).

:- end_tests(layout_proof).
