% layout_search.pl - a search for layouts that place EVERY word, from a given
% first word. Best-effort and --enumerate use it, and seeded requests take the
% layout they start from. The strict default has layout_improve.pl and
% layout_proof.pl instead.
%
% A layout is a set of relative positions: sliding it around the grid gives
% the same crossword. This search therefore never picks a start cell. The
% first word goes across in the middle of a canvas wide enough for anything
% that could be attached to it, and a WINDOW - the rows and columns that can
% still be used without the bounding box outgrowing N x N - narrows with each
% placement. A finished layout is moved to the top-left of the N x N grid.
%
% That makes one run a complete search. Every layout contains the first word,
% and transposing the (square) grid turns a layout with that word down into
% one with it across. The previous engine fixed the first word's CELL to a
% grid corner instead, so it could not find a layout in which no word starts
% there, and reported such lists as infeasible (issue #5: CAT + DAD).
%
% NO REPEATED WORK. Any order of placing the same words reaches the same
% layout, so a plain search revisits each one many times. Once everything
% below "word W at position P" has been explored, the rest of that node's
% subtree BANS W from P: any layout with W at P has already been seen. Each
% layout is therefore reached exactly once, which all_layouts/3 relies on.
%
% BLOCKED RINGS. Bans alone would lose a few layouts, because the order of
% placement is not entirely free: a word may not fill a cell beside an occupied
% one unless the word crossing both is already there. So the search can reach a
% part of a layout that no single remaining word may extend, each one waiting
% for another (say W must follow D and D must follow W), while the orders that
% would have worked are banned. close_ring/5 finds exactly those layouts. The
% case needs several words packed tightly, but it does happen: it was 16 of
% 2866 layouts in a randomized check against brute force. See
% docs/experiments.md (A-F1).

:- module(crosswordsmith_layout_search,
          [ search_layout/7,
            all_layouts/3,
            % the floating canvas, shared with the greedy constructor
            floating_seed/6,
            frame_window/4,
            crossing_placement/7,
            layout_on_grid/4,
            % the test of a finished layout, shared with layout_proof.pl
            has_legal_order/4
          ]).

% All library imports carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).
:- use_module(library(apply),
              [exclude/3, include/3, maplist/2, maplist/3, maplist/4]).
:- use_module(library(lists),
              [append/2, append/3, list_to_set/2, member/2, min_list/2,
               reverse/2, select/3]).
:- use_module(library(ordsets), [ord_memberchk/2]).
:- use_module(crosswordsmith(core),
              [ init_gs/2, assign_word/9, check_word_fits/5, count_upto2/2,
                shares_letter/2, pair_crossings/3, entry_letters/2,
                seeded_permutation/2,
                pw_answer/2, pw_cells/2, pw_letters/2, pw_dir/2, pw_start/2 ]).


% --- the floating canvas ------------------------------------------------------
% With the first word (length L =< N) at row N, column N of a canvas of side
% W = 2N+1 (0-based), every cell of an N x N layout containing it lies in rows
% and columns 1..2N-1. The outermost rows and columns are never filled, so
% core.pl's edge tests hold there and its legality core runs unchanged, with W
% as the grid length.
%
% win(Top, Bottom, Left, Right) is the window. Top and Bottom are CELL numbers
% (first cell of the first usable row, last cell of the last), so testing a
% down word needs no division; Left and Right are 0-based columns.

%!  floating_seed(+Entry, +N:integer, -W:integer, -GS, -Placed, -Win) is semidet.
%
%   Start a layout: place Entry across in the middle of a fresh floating
%   canvas of side W. Win is the window it leaves. Fails if Entry is longer
%   than N.
floating_seed(Entry, N, W, GS, Placed, Win) :-
    Entry = [Answer|_],
    entry_letters(Entry, Letters),
    length(Letters, Len),
    Len =< N,
    W is 2*N + 1,
    init_gs(W, GS),
    Start is N*W + N + 1,
    assign_word(Answer, Letters, Len, Start, across, W, GS, Placed, GS),
    Top is W + 1,
    Bottom is 2*N*W,
    Right is 2*N - 1,
    Win = win(Top, Bottom, Len, Right).

%!  frame_window(+Frame, +W:integer, +BBox, -Win) is det.
%
%   The window for a layout whose bounding box is BBox (placed_bbox/4), on a
%   grid of side W. Frame is `fixed` (the grid is the final N x N grid, so all
%   of it is usable) or floating(N) (the layout may still slide).
frame_window(fixed, W, _BBox, win(1, Bottom, 0, Right)) :-
    Bottom is W*W,
    Right is W - 1.
frame_window(floating(N), W, bbox(MinR, MaxR, MinC, MaxC),
             win(Top, Bottom, Left, Right)) :-
    Top is (MaxR - N + 1)*W + 1,
    Bottom is (MinR + N)*W,
    Left is MaxC - N + 1,
    Right is MinC + N - 1.

%!  crossing_placement(+Letters:list, +Len:integer, +Placed:list, +W:integer,
%!                     +Win, -Start:integer, -Dir:atom) is nondet.
%
%   A start cell and direction at which a word with Letters crosses one of
%   Placed and stays inside Win. One solution per crossing, so a placement
%   that crosses two words is produced twice. Legality is not checked here
%   (check_word_fits/5, assign_word/9).
crossing_placement(Letters, Len, Placed, W, Win, Start, Dir) :-
    member(PW, Placed),
    pw_letters(PW, PLetters),
    pw_dir(PW, PDir),
    pw_start(PW, PStart),
    pair_crossings(Letters, PLetters, Crossings),
    % a plain variable, not x(_, _): see find_intersecting_word/6 in core.pl
    member(Crossing, Crossings),
    Crossing = x(PPos, Pos),
    crossing_start(PDir, PStart, PPos, Pos, Len, W, Win, Start, Dir).

% Only the new word's own axis needs testing: on the other axis it lies within
% the word it crosses. A start left of column 0 wraps to the end of the
% previous row, where the Right test rejects it.
crossing_start(across, PStart, PPos, Pos, Len, W, win(Top, Bottom, _, _),
               Start, down) :-
    Start is PStart + PPos - 1 - W*(Pos - 1),
    Start >= Top,
    Start + W*(Len - 1) =< Bottom.
crossing_start(down, PStart, PPos, Pos, Len, W, win(_, _, Left, Right),
               Start, across) :-
    Start is PStart + W*(PPos - 1) - (Pos - 1),
    Col is (Start - 1) mod W,
    Col >= Left,
    Col + Len - 1 =< Right.

% The window after placing a word. It can only stretch the bounding box along
% its own direction.
narrow_window(across, Start, Len, N, W, win(Top, Bottom, Left0, Right0),
              win(Top, Bottom, Left, Right)) :-
    Col is (Start - 1) mod W,
    Left is max(Left0, Col + Len - N),
    Right is min(Right0, Col + N - 1).
narrow_window(down, Start, Len, N, W, win(Top0, Bottom0, Left, Right),
              win(Top, Bottom, Left, Right)) :-
    Row is (Start - 1) // W,
    Top is max(Top0, (Row + Len - N)*W + 1),
    Bottom is min(Bottom0, (Row + N)*W).

%!  layout_on_grid(+Placed:list, +W:integer, +N:integer, -OnGrid:list) is det.
%
%   Move a layout from a canvas of side W to the top-left corner of the N x N
%   grid, renumbering its cells. Order of the words is kept.
layout_on_grid(Placed, W, N, OnGrid) :-
    maplist(start_row_col(W), Placed, Rows, Cols),
    min_list(Rows, MinR),
    min_list(Cols, MinC),
    maplist(move_word(W, N, MinR, MinC), Placed, OnGrid).

% The start cell has the smallest row and column of its word.
start_row_col(W, PW, Row, Col) :-
    pw_start(PW, Start),
    Row is (Start - 1) // W,
    Col is (Start - 1) mod W.

move_word(W, N, MinR, MinC,
          pw(Answer, Letters, Cells0, Dir, Len, Start0, End0, _),
          pw(Answer, Letters, Cells, Dir, Len, Start, End, _)) :-
    maplist(move_cell(W, N, MinR, MinC), Cells0, Cells),
    move_cell(W, N, MinR, MinC, Start0, Start),
    move_cell(W, N, MinR, MinC, End0, End).

move_cell(W, N, MinR, MinC, Cell0, Cell) :-
    Row is (Cell0 - 1) // W - MinR,
    Col is (Cell0 - 1) mod W - MinC,
    Cell is Row*N + Col + 1.


% --- the search ---------------------------------------------------------------

%!  search_layout(+Words:list, +First, +N:integer, +MaxNodes, +Shuffle:boolean,
%!                -Result, -Nodes:integer) is det.
%
%   Look for one layout of all Words within N x N, starting from the entry
%   First (a member of Words). MaxNodes is a node limit or `inf`. Result is
%   placed(Layout), node_limit, or exhausted: the search is complete, so there
%   is no layout, whichever word is first. Nodes is the number of nodes used.
%
%   The limit counts nodes rather than inferences because a caller that
%   restarts on it must behave the same in every build, and inference counts
%   differ slightly between native and WASM.
%
%   Shuffle = true orders equally constrained words at random, from core.pl's
%   seeded PRNG. The caller owns the memo reset (reset_search_memos/0).
search_layout(Words, First, N, MaxNodes, Shuffle, Result, Nodes) :-
    Counter = nodes(0),
    catch((   layout_from(Words, First, N, limit(Counter, MaxNodes), Shuffle, Placed)
          ->  Result = placed(Placed)
          ;   Result = exhausted
          ),
          layout_node_limit,
          Result = node_limit),
    arg(1, Counter, Nodes).

%!  all_layouts(+Words:list, +N:integer, -Placed:list) is nondet.
%
%   Every layout of all Words that fits N x N with the first entry across,
%   once each, at the top-left of the grid. Transposing gives those with it
%   down.
all_layouts(Words, N, Placed) :-
    Words = [First|_],
    layout_from(Words, First, N, limit(nodes(0), inf), false, Placed).

% The search state that does not change with depth is ls(N, W, GS, Counts,
% Bans, Limit, Shuffle). Counts and Bans are indexed by word ID and updated
% with setarg/3, so backtracking restores them.
%   Counts  legal placements of each unplaced word, capped at 2 (var = not
%           counted yet)
%   Bans    Start-Dir placements already explored for each word
layout_from(Words, First, N, Limit, Shuffle, OnGrid) :-
    floating_seed(First, N, W, GS, PW, Win),
    other_words(Words, First, 1, Rest),
    length(Words, Count),
    functor(Counts, counts, Count),
    length(NoBans, Count),
    maplist(=([]), NoBans),
    Bans =.. [bans|NoBans],
    place_all(Rest, [PW], Win, ls(N, W, GS, Counts, Bans, Limit, Shuffle), Placed),
    layout_on_grid(Placed, W, N, OnGrid).

% Tag every entry except First as word(ID, Entry, Letters, Len). Answers are
% unique, so the answer identifies First; entries can hold unbound metadata.
other_words([], _, _, []).
other_words([Entry|Entries], First, ID, Tagged) :-
    ID1 is ID + 1,
    Entry = [Answer|_],
    (   First = [Answer0|_], Answer0 == Answer
    ->  Tagged = Rest
    ;   entry_letters(Entry, Letters),
        length(Letters, Len),
        Tagged = [word(ID, Entry, Letters, Len)|Rest]
    ),
    other_words(Entries, First, ID1, Rest).

% One node: refresh the counts, then try the most constrained words first. A
% word with no legal placement now may get one later, so it is skipped, not
% treated as a dead end.
place_all([], Placed, _Win, _LS, Placed).
place_all([T|Ts], Placed, Win, LS, Out) :-
    Words = [T|Ts],
    LS = ls(_, _, _, _, _, Limit, Shuffle),
    count_node(Limit),
    refresh_counts(Words, Placed, Win, LS, Ones, Twos),
    order_words(Shuffle, Ones, Twos, Ordered),
    try_words(Ordered, Words, Placed, Win, LS, Out).

count_node(limit(Counter, Max)) :-
    arg(1, Counter, N0),
    (   Max \== inf, N0 >= Max
    ->  throw(layout_node_limit)
    ;   N is N0 + 1,
        nb_setarg(1, Counter, N)
    ).

order_words(false, Ones, Twos, Ordered) :-
    append(Ones, Twos, Ordered).
order_words(true, Ones0, Twos0, Ordered) :-
    seeded_permutation(Ones0, Ones),
    seeded_permutation(Twos0, Twos),
    append(Ones, Twos, Ordered).

try_words([], Words, Placed, Win, LS, Out) :-
    close_ring(Words, Placed, Win, LS, Out).
try_words([T|Ts], Words, Placed, Win, LS, Out) :-
    T = word(ID, _, Letters, Len),
    LS = ls(_, W, GS, _, Bans, _, _),
    arg(ID, Bans, Banned),
    findall(Start-Dir,
            legal_placement(Letters, Len, Placed, W, Win, GS, Banned, Start, Dir),
            Found),
    list_to_set(Found, Placements),
    try_placements(Placements, T, Ts, Words, Placed, Win, LS, Out).

% Two branches per placement: use it, or ban it and go on. The bans are made
% going forward (not between member/2 solutions) so that they are still in
% force for every later sibling, and are undone when the node itself fails.
try_placements([], _T, Ts, Words, Placed, Win, LS, Out) :-
    try_words(Ts, Words, Placed, Win, LS, Out).
try_placements([Start-Dir|Rest], T, Ts, Words, Placed, Win, LS, Out) :-
    T = word(ID, [Answer|_], Letters, Len),
    LS = ls(N, W, GS, _, Bans, _, _),
    (   assign_word(Answer, Letters, Len, Start, Dir, W, GS, PW, GS),
        narrow_window(Dir, Start, Len, N, W, Win, Win1),
        remove_word(Words, ID, Words1),
        place_all(Words1, [PW|Placed], Win1, LS, Out)
    ;   arg(ID, Bans, Banned),
        setarg(ID, Bans, [Start-Dir|Banned]),
        try_placements(Rest, T, Ts, Words, Placed, Win, LS, Out)
    ).

remove_word([T|Ts], ID, Rest) :-
    (   arg(1, T, ID)
    ->  Rest = Ts
    ;   Rest = [T|Rest1],
        remove_word(Ts, ID, Rest1)
    ).

legal_placement(Letters, Len, Sources, W, Win, GS, Banned, Start, Dir) :-
    crossing_placement(Letters, Len, Sources, W, Win, Start, Dir),
    \+ memberchk(Start-Dir, Banned),
    check_word_fits(Letters, Start, Dir, W, GS).

% Placing a word adds options only for words that share a letter with it, and
% only through itself. Every other change (a narrower window, a blocked cell, a
% new ban) removes options. So a word that shares no letter keeps its count,
% which can then only be too high: harmless, as it is tried and found to have
% no placement. A word that had none needs only the newest word checked.
refresh_counts([], _, _, _, [], []).
refresh_counts([T|Ts], Placed, Win, LS, Ones, Twos) :-
    T = word(ID, _, Letters, _),
    LS = ls(_, _, _, Counts, _, _, _),
    arg(ID, Counts, Old),
    Placed = [Newest|_],
    (   var(Old)
    ->  recount(T, Placed, Win, LS, Count)
    ;   pw_letters(Newest, NewLetters),
        shares_letter(Letters, NewLetters)
    ->  (   Old == 0
        ->  recount(T, [Newest], Win, LS, Count)
        ;   recount(T, Placed, Win, LS, Count)
        )
    ;   Count = Old
    ),
    count_bucket(Count, T, Ones, Ones1, Twos, Twos1),
    refresh_counts(Ts, Placed, Win, LS, Ones1, Twos1).

recount(word(ID, _, Letters, Len), Sources, Win, LS, Count) :-
    LS = ls(_, W, GS, Counts, Bans, _, _),
    arg(ID, Bans, Banned),
    count_upto2(legal_placement(Letters, Len, Sources, W, Win, GS, Banned, _, _),
                Count),
    setarg(ID, Counts, Count).

count_bucket(0, _, Ones, Ones, Twos, Twos).
count_bucket(1, T, [T|Ones], Ones, Twos, Twos).
count_bucket(2, T, Ones, Ones, [T|Twos], Twos).


% --- blocked rings ------------------------------------------------------------
% See BLOCKED RINGS at the top. At the end of a node every legal placement is
% banned, so a layout not yet seen that contains Placed needs only words that
% cannot be placed now. Here they are placed anyway ("loosely"), ignoring the
% cells beside them, and each pair of neighbouring cells this leaves without a
% word through both becomes a DEBT, Cell1-Cell2 (Cell1 < Cell2), to be paid at
% once by a word that covers both. Paying first keeps this cheap: usually no
% word fits. A layout completed this way counts only if some order of its words
% is legal at every step.

close_ring(Words, Placed, Win, LS, Out) :-
    Words = [_,_|_],                    % a ring needs two words
    place_loosely(Words, [], Placed, Win, LS, Out),
    LS = ls(_, W, _, _, _, Limit, _),
    has_legal_order(Out, W, Limit, _).

place_loosely([], [], Placed, _Win, _LS, Placed).
place_loosely([T|Ts], [], Placed, Win, LS, Out) :-
    Words = [T|Ts],
    LS = ls(_, W, GS, _, Bans, _, _),
    % the ID, not the word: copies of an entry with unbound metadata differ, so
    % list_to_set/2 would keep duplicates
    findall(loose(ID, Start, Dir),
            ( member(word(ID, _, Letters, Len), Words),
              arg(ID, Bans, Banned),
              crossing_placement(Letters, Len, Placed, W, Win, Start, Dir),
              \+ memberchk(Start-Dir, Banned),
              fits_loosely(Letters, Start, Dir, W, GS, _, _) ),
            Found),
    list_to_set(Found, Placements),
    try_loosely(Placements, Words, Placed, Win, LS, Out).
place_loosely([T|Ts], [Debt|Debts], Placed, Win, LS, Out) :-
    % a layout has only one word through Debt, so these branches cannot meet
    % and need no bans
    Words = [T|Ts],
    LS = ls(_, W, GS, _, Bans, _, _),
    member(Tagged, Words),
    Tagged = word(ID, _, Letters, Len),
    covering_placement(Debt, Letters, Len, W, Win, GS, Start, Dir),
    arg(ID, Bans, Banned),
    \+ memberchk(Start-Dir, Banned),
    put_loosely(Tagged, Start, Dir, [Debt|Debts], Words, Placed, Win, LS, Out).

% As try_placements/8: use the placement, or ban it and go on.
try_loosely([loose(ID, Start, Dir)|Rest], Words, Placed, Win, LS, Out) :-
    (   Tagged = word(ID, _, _, _),
        memberchk(Tagged, Words),
        put_loosely(Tagged, Start, Dir, [], Words, Placed, Win, LS, Out)
    ;   LS = ls(_, _, _, _, Bans, _, _),
        arg(ID, Bans, Banned),
        setarg(ID, Bans, [Start-Dir|Banned]),
        try_loosely(Rest, Words, Placed, Win, LS, Out)
    ).

put_loosely(word(ID, [Answer|_], Letters, Len), Start, Dir, Debts0, Words,
            Placed, Win, LS, Out) :-
    LS = ls(N, W, GS, _, _, Limit, _),
    count_node(Limit),
    fits_loosely(Letters, Start, Dir, W, GS, Cells, NewDebts),
    fill_cells(Letters, Cells, Start, Dir, W, GS, End),
    exclude(covers(Cells), Debts0, Debts1),
    append(NewDebts, Debts1, Debts),
    narrow_window(Dir, Start, Len, N, W, Win, Win1),
    remove_word(Words, ID, Words1),
    place_loosely(Words1, Debts,
                  [pw(Answer, Letters, Cells, Dir, Len, Start, End, _)|Placed],
                  Win1, LS, Out).

covers(Cells, Cell1-Cell2) :-
    memberchk(Cell1, Cells),
    memberchk(Cell2, Cells).

% A placement in which two consecutive letters lie on the cells of Debt.
covering_placement(Cell1-Cell2, Letters, Len, W, Win, gs(LGrid, _), Start, Dir) :-
    Step is Cell2 - Cell1,
    ( Step =:= 1 -> Dir = across ; Dir = down ),
    arg(Cell1, LGrid, Letter1),
    arg(Cell2, LGrid, Letter2),
    append(Before, [Letter1, Letter2|_], Letters),
    length(Before, Offset),
    Start is Cell1 - Offset*Step,
    in_window(Dir, Start, Len, W, Win).

in_window(across, Start, Len, W, win(_, _, Left, Right)) :-
    Col is (Start - 1) mod W,
    Col >= Left,
    Col + Len - 1 =< Right.
in_window(down, Start, Len, W, win(Top, Bottom, _, _)) :-
    Start >= Top,
    Start + W*(Len - 1) =< Bottom.

% check_word_fits/5 without the test of the cells beside the word: those that
% are occupied are returned as debts instead. No edge tests: the outermost rows
% and columns of the floating canvas are never used.
fits_loosely(Letters, Start, Dir, W, gs(LGrid, BGrid), Cells, Debts) :-
    steps(Dir, W, Step, Side),
    Before is Start - Step,
    arg(Before, LGrid, BeforeCell),
    var(BeforeCell),
    loose_cells(Letters, Start, Step, Side, LGrid, BGrid, Cells, Debts).

steps(across, W, 1, W).
steps(down, W, W, 1).

loose_cells([], After, _, _, LGrid, _, [], []) :-
    arg(After, LGrid, AfterCell),
    var(AfterCell).
loose_cells([L|Ls], Num, Step, Side, LGrid, BGrid, [Num|Cells], Debts) :-
    arg(Num, BGrid, Mark),
    var(Mark),
    arg(Num, LGrid, Cell),
    (   nonvar(Cell)
    ->  Cell == L,
        Debts = Debts2
    ;   Beside1 is Num - Side,
        Beside2 is Num + Side,
        ( arg(Beside1, LGrid, C1), var(C1) -> Debts = Debts1
        ; Debts = [Beside1-Num|Debts1] ),
        ( arg(Beside2, LGrid, C2), var(C2) -> Debts1 = Debts2
        ; Debts1 = [Num-Beside2|Debts2] )
    ),
    Next is Num + Step,
    loose_cells(Ls, Next, Step, Side, LGrid, BGrid, Cells, Debts2).

% Bind the letters and mark the cells before and after the word, as
% assign_word/9 does.
fill_cells(Letters, Cells, Start, Dir, W, gs(LGrid, BGrid), End) :-
    steps(Dir, W, Step, _),
    Before is Start - Step,
    arg(Before, BGrid, b),
    fill_cells_(Letters, Cells, LGrid),
    reverse(Cells, [End|_]),
    After is End + Step,
    arg(After, BGrid, b).

fill_cells_([], [], _).
fill_cells_([L|Ls], [Cell|Cells], LGrid) :-
    arg(Cell, LGrid, L),
    fill_cells_(Ls, Cells, LGrid).

%!  has_legal_order(+Placed:list, +W:integer, +Limit, -Ordered:list) is semidet.
%
%   True if the words of a layout on a grid of side W can be placed one by one,
%   each crossing an earlier one and each legal when placed. Ordered has them in
%   such an order, newest first. The layout must leave the outermost rows and
%   columns empty. Limit is limit(nodes(Count), Max): each dead end adds one to
%   Count, in place, and throws layout_node_limit when it would pass Max.
%
%   comes_apart/1 is not needed for a correct answer, but it is what keeps this
%   fast: without it, proving that a layout of 40 words has no legal order could
%   take many minutes.
has_legal_order(Placed, W, Limit, Ordered) :-
    comes_apart(Placed),
    init_gs(W, GS),
    once(legal_order(Placed, first, W, GS, Limit, seen([]), [], Ordered)).

% True if the words can be taken away until none is left, each being one that
% may have been placed last. Every legal order read backwards does this, so
% failure proves that there is none. (Success proves nothing: the words left
% need not stay connected.)
%
% A word may not be last if two neighbouring cells of it are both crossed: of
% the two words crossing there, the later one would have been placed beside the
% earlier one with nothing through both. Taking words away only removes
% crossings, so a word that can go now can still go later. The order does not
% matter, and no backtracking is needed.
comes_apart([]).
comes_apart([PW|PWs]) :-
    Placed = [PW|PWs],
    crossed_cells(Placed, Crossed),
    include(crossed_side_by_side(Crossed), Placed, Stuck),
    Stuck \== Placed,
    comes_apart(Stuck).

crossed_side_by_side(Crossed, PW) :-
    pw_cells(PW, Cells),
    append(_, [Cell1, Cell2|_], Cells),
    ord_memberchk(Cell1, Crossed),
    ord_memberchk(Cell2, Crossed),
    !.

% The cells that belong to two words, in order.
crossed_cells(Placed, Crossed) :-
    maplist(pw_cells, Placed, CellLists),
    append(CellLists, Cells),
    msort(Cells, Sorted),
    repeated(Sorted, Crossed).

repeated([], []).
repeated([Cell|Cells], Crossed) :-
    (   Cells = [Cell|Cells1]
    ->  Crossed = [Cell|Crossed1],
        repeated(Cells1, Crossed1)
    ;   repeated(Cells, Crossed)
    ).

% Seen holds the sets of words left over that are known not to work. Each one
% counts as a node, so that this search too stops at the node limit.
legal_order([], _, _, _, _, _, Ordered, Ordered).
legal_order([PW|PWs], Which, W, GS, Limit, Seen, Ordered0, Ordered) :-
    Left = [PW|PWs],
    maplist(pw_answer, Left, Key),
    arg(1, Seen, Dead),
    \+ memberchk(Key, Dead),
    (   select(Next, Left, Left1),
        Next = pw(Answer, Letters, Cells, Dir, Len, Start, _, _),
        ( Which == first -> true ; crosses(Cells, GS) ),
        assign_word(Answer, Letters, Len, Start, Dir, W, GS, _, GS),
        legal_order(Left1, later, W, GS, Limit, Seen, [Next|Ordered0], Ordered)
    ->  true
    ;   count_node(Limit),
        arg(1, Seen, Dead1),
        nb_setarg(1, Seen, [Key|Dead1]),
        fail
    ).

crosses(Cells, gs(LGrid, _)) :-
    member(Cell, Cells),
    arg(Cell, LGrid, Letter),
    nonvar(Letter),
    !.
