% tests/layout_improve.plt - plunit tests for layout_improve.pl, the step that
% makes a finished layout better.

:- use_module(library(plunit)).
:- use_module(library(lists)).
:- use_module(library(apply)).
:- use_module(library(yall)).    % test-body lambdas
:- use_module(library(debug)).   % assertion/1

:- begin_tests(layout_improve).

li_file('fixtures/ladder_09x09_08w.pl', 9).
li_file('fixtures/spread_11x11_16w.pl', 11).
li_file('fixtures/ladder_15x15_40w.pl', 15).

% The first layout the search finds, on the grid.
li_start(File, N, Words, Placed) :-
    load_clues(File, Words),
    crosswordsmith_arrange:words_longest_first(Words, Firsts),
    member(First, Firsts),
    crosswordsmith_layout_search:search_layout(Words, First, N, 5000, false,
                                               placed(Placed), _),
    !.

% The best layout of every word it notes, or none.
li_improve(Placed0, Missing0, N, Limit, Placed, Key) :-
    Best = best(none, none),
    crosswordsmith_layout_improve:improve_layout(
        Placed0, Missing0, N, steps(0, Limit, 0), false,
        crosswordsmith_arrange:layout_quality, plunit_layout_improve:li_note(Best)),
    Best = best(Placed, Key).

li_note(Best, Placed, Reward, Tie) :-
    arg(2, Best, Key),
    assertion(Reward-Tie @> Key),
    nb_setarg(1, Best, Placed),
    nb_setarg(2, Best, Reward-Tie).

li_answers(Placed, Answers) :-
    maplist(crosswordsmith_core:pw_answer, Placed, Answers0),
    msort(Answers0, Answers).

% Every run of two or more letters in the grid is one of the placed words, once.
li_runs(Placed, N, Runs) :-
    findall(Row-Col-L,
            ( member(PW, Placed),
              crosswordsmith_core:pw_letters(PW, Ls),
              crosswordsmith_core:pw_start(PW, S),
              crosswordsmith_core:pw_dir(PW, D),
              nth0(I, Ls, L),
              Row0 is (S-1)//N, Col0 is (S-1) mod N,
              ( D == across -> Row = Row0, Col is Col0+I
              ; Row is Row0+I, Col = Col0 ) ),
            Cells0),
    sort(Cells0, Cells),
    % on the grid, and one letter in each cell
    forall(member(R-C-_, Cells), ( R < N, C < N )),
    findall(R-C, member(R-C-_, Cells), Keys),
    sort(Keys, Distinct),
    assertion(same_length(Keys, Distinct)),
    findall(Run, li_run(Cells, Run), Runs0),
    msort(Runs0, Runs).

li_run(Cells, Run) :-
    member(R-C-L, Cells),
    member(DR-DC, [0-1, 1-0]),
    R0 is R-DR, C0 is C-DC,
    \+ memberchk(R0-C0-_, Cells),
    li_rest(Cells, R, C, DR, DC, Ls),
    Ls = [_|_],
    atomic_list_concat([L|Ls], Run).

li_rest(Cells, R, C, DR, DC, Ls) :-
    R1 is R+DR, C1 is C+DC,
    (   memberchk(R1-C1-L, Cells)
    ->  Ls = [L|Ls1],
        li_rest(Cells, R1, C1, DR, DC, Ls1)
    ;   Ls = []
    ).

test(result_is_legal_and_no_worse, [forall(li_file(File, N))]) :-
    li_start(File, N, _, Placed0),
    crosswordsmith_arrange:layout_quality(Placed0, Reward0, Tie0),
    li_improve(Placed0, [], N, 60, Placed, Reward-Tie),
    li_answers(Placed0, Answers),
    assertion(li_answers(Placed, Answers)),
    assertion(li_runs(Placed, N, Answers)),
    assertion(Reward-Tie @>= Reward0-Tie0),
    crosswordsmith_arrange:layout_quality(Placed, Reward1, Tie1),
    assertion(Reward1-Tie1 == Reward-Tie),
    crosswordsmith_arrange:layout_reward(5, 1, Placed, Reward2),
    assertion(Reward2 =:= Reward).

test(result_is_newest_first_and_det) :-
    li_start('fixtures/ladder_09x09_08w.pl', 9, _, Placed0),
    call_cleanup(li_improve(Placed0, [], 9, 60, Placed, _), Det = true),
    assertion(Det == true),
    reverse(Placed, Oldest),
    crosswordsmith_core:init_gs(9, GS),
    foldl([PW,GS0,GS1]>>( crosswordsmith_core:pw_answer(PW, A),
                          crosswordsmith_core:pw_letters(PW, Ls),
                          crosswordsmith_core:pw_len(PW, L),
                          crosswordsmith_core:pw_start(PW, S),
                          crosswordsmith_core:pw_dir(PW, D),
                          crosswordsmith_core:assign_word(A, Ls, L, S, D, 9, GS0, _, GS1) ),
          Oldest, GS, _).

test(same_input_same_result) :-
    li_start('fixtures/spread_11x11_16w.pl', 11, _, Placed0),
    li_improve(Placed0, [], 11, 60, Placed1, Key1),
    li_improve(Placed0, [], 11, 60, Placed2, Key2),
    assertion(Placed1-Key1 =@= Placed2-Key2).

test(no_steps_notes_the_start) :-
    li_start('fixtures/ladder_09x09_08w.pl', 9, _, Placed0),
    li_improve(Placed0, [], 9, 0, Placed, _),
    li_answers(Placed0, Answers),
    assertion(li_answers(Placed, Answers)),
    assertion(li_runs(Placed, 9, Answers)).

% A word the starting layout lacks goes in.
test(places_missing_words) :-
    li_start('fixtures/ladder_09x09_08w.pl', 9, Words, Placed0),
    Placed0 = [Newest|Placed1],
    crosswordsmith_core:pw_answer(Newest, Answer),
    member(Entry, Words), Entry = [Answer|_], !,
    li_improve(Placed1, [Entry], 9, 60, Placed, _),
    assertion(same_length(Placed, Placed0)).

test(one_word) :-
    crosswordsmith_arrange:arrange_best_layout([['CAT']], 5, 1_000_000, Placed, Reward, placed),
    assertion(Placed = [_]),
    assertion(Reward == 0).

test(faults, [forall(member(Bits-Faults, [ [1,1]-0, [0,1,0,1]-0, [0,0,1]-1,
                                          [1,0,0,1]-0, [1,0,0,0,1]-1,
                                          [0,0,0]-3, [0,0,1,0,0]-2 ]))]) :-
    crosswordsmith_arrange:unchecked_faults(Bits, Got),
    assertion(Got == Faults).

:- end_tests(layout_improve).
