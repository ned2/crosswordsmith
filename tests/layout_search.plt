% tests/layout_search.plt - plunit tests for layout_search.pl, the search
% behind arrange --strict and --enumerate.
%
% The expected counts below come from a separate brute-force program (every
% legal state, any position, any order of placing), not from this engine. See
% docs/experiments.md (A-F1).

:- use_module(library(plunit)).
:- use_module(library(lists)).
:- use_module(library(apply)).
:- use_module(library(yall)).    % test-body lambdas
:- use_module(library(debug)).   % assertion/1

:- begin_tests(layout_search).

ls_words(Answers, Words) :-
    maplist([A,[A]]>>true, Answers, Words).

% ls_count(N, Answers, Count): Count placements of all Answers exist on N x N.
ls_count(5, ['BBCAB'], 10).
ls_count(3, ['BA','AB'], 16).
ls_count(3, ['ABB','BCC','BC'], 4).
ls_count(3, ['CD','CDE','DBB','BDF'], 0).
ls_count(4, ['ABBC','CB','AAB','CC','CAAB'], 6).
ls_count(4, ['BBDC','AB','ADAA','ABBC'], 8).
ls_count(3, ['BBA','BAA','CCA'], 0).
ls_count(3, ['BIC','CC'], 8).
% no layout has a word in a corner of the grid (issue #5)
ls_count(3, ['CAT','DAD'], 2).
ls_count(5, ['CAT','DAD'], 18).
% These need close_ring/5: without it the counts are 0, 8, 6 and 102, and the
% first list is reported as infeasible.
ls_count(5, ['BBA','BABB','BAB','BBBA','BBAA','AA','AB','AAAA'], 4).
ls_count(5, ['BBAB','AAAA','ABB','AAA','AAAB','BAB','BB','AB'], 16).
ls_count(4, ['ABA','AB','BA','BB','BBA','AAA','AA','ABB'], 8).
ls_count(5, ['AABA','AABB','BBAB','BBBB','BB','BA','AA'], 106).

test(counts_match_brute_force, [forall(ls_count(N, Answers, Count))]) :-
    ls_words(Answers, Words),
    crosswordsmith_arrange:arrange_enumerate(Words, N, Got),
    assertion(Got == Count).

test(strict_places_exactly_the_feasible, [forall(ls_count(N, Answers, Count))]) :-
    ls_words(Answers, Words),
    crosswordsmith_arrange:arrange_best_layout(Words, N, 50_000_000, Placed, _, Outcome),
    (   Count > 0
    ->  assertion(Outcome == placed),
        length(Words, Num),
        assertion(length(Placed, Num))
    ;   assertion(Outcome == infeasible)
    ).

% Whichever word goes first, a complete search gives the same answer.
test(first_word_does_not_matter, [forall(( ls_count(N, Answers, Count),
                                           member(First, Answers) ))]) :-
    ls_words(Answers, Words),
    crosswordsmith_layout_search:search_layout(Words, [First], N, inf, false, Result, _),
    ( Count > 0 -> assertion(Result = placed(_)) ; assertion(Result == exhausted) ).

test(every_layout_once) :-
    ls_words(['AABA','AABB','BBAB','BBBB','BB','BA','AA'], Words),
    findall(Key,
            ( crosswordsmith_layout_search:all_layouts(Words, 5, Placed),
              findall(A-S-D, ( member(PW, Placed),
                               crosswordsmith_core:pw_answer(PW, A),
                               crosswordsmith_core:pw_start(PW, S),
                               crosswordsmith_core:pw_dir(PW, D) ), Key0),
              msort(Key0, Key) ),
            Keys),
    sort(Keys, Distinct),
    assertion(same_length(Keys, Distinct)).

% Clue data must not take part in the search: here it holds a fresh variable per
% entry (as an anonymous dict does), so no two copies of an entry are equal.
test(counts_ignore_metadata) :-
    ls_count(5, ['AABA'|Answers], Count),
    findall([A, _{clue: _}], member(A, ['AABA'|Answers]), Words),
    crosswordsmith_arrange:arrange_enumerate(Words, 5, Got),
    assertion(Got == Count).

test(node_limit_is_reported) :-
    load_clues('fixtures/ladder_09x09_17w.pl', Words),
    Words = [First|_],
    crosswordsmith_layout_search:search_layout(Words, First, 9, 5, false, Result, Nodes),
    assertion(Result == node_limit),
    assertion(Nodes =< 6).

% The planted layouts of these fixtures start mid-grid; the corner-only search
% called the first one infeasible.
test(mid_grid_fixtures_place,
     [forall(member(File-N, ['fixtures/spread_09x09_10w.pl'-9,
                             'fixtures/spread_11x11_16w.pl'-11]))]) :-
    load_clues(File, Words),
    crosswordsmith_arrange:arrange_best_layout(Words, N, 50_000_000, _, _, Outcome),
    assertion(Outcome == placed).

test(exports_leave_no_choicepoints) :-
    ls_words(['CAT','DAD'], Words),
    call_cleanup(crosswordsmith_layout_search:search_layout(Words, ['CAT'], 5, inf, false, _, _),
                 Det = true),
    assertion(Det == true).

% A layout close_ring/5 meets in the first list that needs it. Its words can only
% be placed in an illegal order.
layout_without_order(11, Placed) :-
    maplist(placed_word(11),
            [ 'AA'-96-across, 'BAB'-85-down, 'AB'-75-across, 'BBAA'-106-across,
              'AAAA'-75-down, 'BBBA'-83-across, 'BABB'-61-down, 'BBA'-61-across ],
            Placed).

placed_word(W, Answer-Start-Dir, pw(Answer, Letters, Cells, Dir, Len, Start, End, _)) :-
    atom_chars(Answer, Letters),
    length(Letters, Len),
    ( Dir == across -> Step = 1 ; Step = W ),
    End is Start + Step*(Len - 1),
    findall(Cell, ( between(1, Len, I), Cell is Start + Step*(I - 1) ), Cells).

test(no_order_is_proved_without_searching) :-
    layout_without_order(_, Placed),
    assertion(\+ crosswordsmith_layout_search:comes_apart(Placed)).

% The search it saves gives the same answer, and stops at the node limit.
test(order_search_agrees) :-
    layout_without_order(W, Placed),
    assertion(\+ order_search(Placed, W, inf)).
test(order_search_obeys_node_limit, throws(layout_node_limit)) :-
    layout_without_order(W, Placed),
    order_search(Placed, W, 3).

order_search(Placed, W, Max) :-
    crosswordsmith_core:init_gs(W, GS),
    crosswordsmith_layout_search:legal_order(Placed, first, W, GS,
                                             limit(nodes(0), Max), seen([]), [], _).

% These spent many minutes on the order of a layout's words: that search did not
% count towards the node limit, and used few inferences for its running time.
test(seeded_requests_finish,
     [ forall(member(File-N-Seed, ['fixtures/ladder_15x15_40w.pl'-15-10,
                                   'fixtures/ladder_21x21_82w.pl'-21-2])),
       cleanup(crosswordsmith_core:set_search_seed(-1)) ]) :-
    load_clues(File, Words),
    crosswordsmith_core:set_search_seed(Seed),
    crosswordsmith_arrange:arrange_best_layout(Words, N, 50_000_000, _, _, Outcome),
    assertion(Outcome == placed).

:- end_tests(layout_search).
