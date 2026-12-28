% layout_proof.pl - decide whether a word list has a layout at all.
%
% layout_search.pl builds a layout outwards from one word. This search works
% from what every layout needs instead, which settles small and crowded lists
% far sooner, most of all those that have no layout.
%
% Every position that a word could take on the grid is one bit of an integer.
% Open holds the positions that can still be used. A NEED is a set of positions
% of which a layout must use at least one:
%   - each word goes somewhere;
%   - each group of connected words crosses a word outside it;
%   - some word touches the top row and some word the left column (otherwise the
%     layout could be moved up or left);
%   - two parallel words that touch at one cell have a word through both cells.
% The search takes the need with the fewest open positions and tries each of
% them. A need without any is a dead end. Once a position has been tried it is
% closed, so no layout is reached twice.
%
% Two words can't both be used if one runs into the other, or lies beside it for
% two cells or more. That would fill a 2 x 2 block, and whichever word completed
% the block would be placed beside another with nothing through both.
%
% What the needs leave out is that the words must also have a legal order. Each
% finished layout is tested for that, with layout_search.pl's own test.
%
% NEVER WRITE \X HERE. SWI-Prolog without GMP, which the browser build is, gets
% the complement of a large integer wrong (11.1.2, mpz_com() in
% src/libbf/bf_gmp.c), and this search then reports lists as impossible that are
% not. To take Y out of X, write X xor (X /\ Y). tests/layout_proof.plt and
% wasm/test/value_golden.sh check for it.
%
% The work is limited by nodes, not by inferences, so native and WASM builds
% give the same answer and the same layout.

:- module(crosswordsmith_layout_proof, [ prove_layout/5 ]).

% All library imports carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).
:- use_module(library(apply), [exclude/3, foldl/4, include/3, maplist/2, maplist/3]).
:- use_module(library(lists),
              [ member/2, nth0/3, numlist/3, selectchk/3, sum_list/2 ]).
:- use_module(library(ordsets), [ord_disjoint/2, ord_union/2]).
:- use_module(library(pairs), [map_list_to_pairs/3, pairs_values/2]).
:- use_module(crosswordsmith(core), [entry_letters/2]).
:- use_module(crosswordsmith(layout_search),
              [has_legal_order/4, layout_on_grid/4]).

%!  prove_layout(+Words:list, +N:integer, +MaxNodes, -Result,
%!               -Nodes:integer) is det.
%
%   Look for one layout of all Words (a non-empty list of input entries) within
%   N x N. MaxNodes is a node limit or `inf`. Result is placed(Layout),
%   node_limit, or exhausted: there is no layout. Lists with more than
%   max_positions/1 positions get node_limit whatever MaxNodes is. Layout is at
%   the top-left of the grid, newest word first, in an order in which the words
%   can be placed. Nodes is the number of nodes used.
prove_layout(Words, N, MaxNodes, Result, Nodes) :-
    Counter = nodes(0),
    catch((   layout_of(Words, N, limit(Counter, MaxNodes), Placed)
          ->  Result = placed(Placed)
          ;   Result = exhausted
          ),
          layout_node_limit,
          Result = node_limit),
    arg(1, Counter, Nodes).

% Every layout with the longest word across, once each.
%
% The search state that does not change with depth is
% s(Grid, Cover, Match, Info, WordMasks, Limit, Room). Cover, Match and Info
% are tables that are filled as needed, and Room limits their size. WordMasks
% holds the positions of each word. Grid is g(Ws, Offsets, Side, W, Kinds): the words, where each letter
% occurs in them, the side of the grid, the side with its border, and the number
% of different letters.
layout_of(Words, N, Limit, OnGrid) :-
    maplist(entry_word, Words, Unsorted),
    map_list_to_pairs(minus_len, Unsorted, Pairs0),
    keysort(Pairs0, Pairs),
    pairs_values(Pairs, Sorted),
    Sorted = [word(_, _, Longest)|_],
    Longest =< N,
    letters_connect(Sorted),
    layout_side(Sorted, N, Side),
    number_positions(Sorted, 1, Side, 0, M, Ws, Masks),
    max_positions(Max),
    ( M > Max -> throw(layout_node_limit) ; true ),
    WordMasks =.. [masks|Masks],
    foldl(touching_edges(Side), Ws, 0-0, Top-Left),
    letter_offsets(Ws, Offsets, Kinds),
    W is Side + 2,
    Cells is W*W*2,
    Matches is Cells*Kinds,
    functor(Cover, cover, Cells),
    functor(Match, match, Matches),
    functor(Info, info, M),
    table_bytes(Bytes),
    Room is Bytes*8 // M,
    S = s(g(Ws, Offsets, Side, W, Kinds), Cover, Match, Info, WordMasks, Limit,
          room(Room, Room)),
    Open is (1 << M) - 1,
    length(Words, Count),
    numlist(1, Count, Is),
    search(Is, Open, 0, [], [Top, Left], S, Used),
    used_words(Used, S, Placed),
    has_legal_order(Placed, W, Limit, Ordered),
    layout_on_grid(Ordered, W, N, OnGrid).

entry_word(Entry, word(Answer, Letters, Len)) :-
    Entry = [Answer|_],
    entry_letters(Entry, Letters),
    length(Letters, Len).

minus_len(word(_, _, Len), Minus) :- Minus is -Len.

% Give up at once on lists with more positions than this, such as 40 words on
% 25 x 25. The search hardly ever settles one that the improver has left open, and
% it takes several times longer to spend the budget. In the browser its stacks
% could grow until memory ran out (docs/experiments.md, A-F4).
max_positions(20_000).

% The words must form one group when those that share a letter are joined.
% Otherwise no layout can connect them, on any grid.
letters_connect(Words) :-
    maplist(word_letter_set, Words, [Set|Sets]),
    letters_connect(Sets, Set).

word_letter_set(word(_, Letters, _), Set) :- sort(Letters, Set).

letters_connect([], _).
letters_connect([Set|Sets], Reached0) :-
    exclude(ord_disjoint(Reached0), [Set|Sets], Joined),
    Joined = [_|_],
    include(ord_disjoint(Reached0), [Set|Sets], Apart),
    ord_union([Reached0|Joined], Reached),
    letters_connect(Apart, Reached).

% The side of the grid to search. Each word can stretch a connected layout by at
% most its length less one, so a larger grid adds nothing but positions.
layout_side(Words, N, Side) :-
    maplist(word_stretch, Words, Stretches),
    sum_list(Stretches, Stretch),
    Side is min(N, Stretch + 1).

word_stretch(word(_, _, Len), Stretch) :- Stretch is Len - 1.

% --- positions ----------------------------------------------------------------

% w(I, Answer, Letters, Len, Max, Across, Down): Max is N - Len + 1, the number
% of places along a line. The word's positions are consecutive bits: from Across
% row by row, then from Down column by column. So its positions through one cell
% are consecutive too. The first word has no down positions (Down = none):
% transposing the grid turns a layout with it down into one with it across.
number_positions([], _, _, M, M, [], []).
number_positions([word(Answer, Letters, Len)|Words], I, N, Bit0, M,
                 [w(I, Answer, Letters, Len, Max, Bit0, Down)|Ws],
                 [Mask|Masks]) :-
    Max is N - Len + 1,
    Bit1 is Bit0 + N*Max,
    (   I =:= 1
    ->  Down = none,
        Bit = Bit1
    ;   Down = Bit1,
        Bit is Bit1 + N*Max
    ),
    Mask is ((1 << (Bit - Bit0)) - 1) << Bit0,
    I1 is I + 1,
    number_positions(Words, I1, N, Bit, M, Ws, Masks).

% The positions of a word that start at places From0 to To0 (from 1) of a line.
run(Base, Line, Max, From0, To0, Mask) :-
    From is max(1, From0),
    To is min(Max, To0),
    (   From =< To, integer(Base)
    ->  Mask is ((1 << (To - From + 1)) - 1) << (Base + (Line - 1)*Max + From - 1)
    ;   Mask = 0
    ).

% The positions that touch the top row, and those that touch the left column.
touching_edges(N, w(_, _, _, _, Max, Across, Down), Top0-Left0, Top-Left) :-
    edge_runs(Across, Down, Max, N, Top0, Top),
    edge_runs(Down, Across, Max, N, Left0, Left).

% All of Along's first line, and Into's first place on every line.
edge_runs(Along, Into, Max, N, Mask0, Mask) :-
    run(Along, 1, Max, 1, Max, Mask1),
    Mask2 is Mask0 \/ Mask1,
    numlist(1, N, Lines),
    foldl(first_place(Into, Max), Lines, Mask2, Mask).

first_place(Base, Max, Line, Mask0, Mask) :-
    run(Base, Line, Max, 1, 1, Mask1),
    Mask is Mask0 \/ Mask1.

% Letter-k(Number, Where): each letter with the words it is in, and how far
% along each.
letter_offsets(Ws, Offsets, Kinds) :-
    findall(Letter, ( member(w(_, _, Letters, _, _, _, _), Ws),
                      member(Letter, Letters) ),
            Letters0),
    sort(Letters0, Alphabet),
    length(Alphabet, Kinds),
    findall(Letter-k(K, Where),
            ( nth0(K, Alphabet, Letter),
              findall(at(Max, Across, Down, J),
                      ( member(w(_, _, Letters, _, Max, Across, Down), Ws),
                        nth0(J, Letters, Letter) ),
                      Where) ),
            Offsets).

% Which word a bit stands for, and where it puts it.
position(B, [W|Ws], N, Pos) :-
    W = w(I, Answer, Letters, Len, Max, Across, Down),
    Size is N*Max,
    (   K is B - Across, K < Size
    ->  Row is K // Max + 1,
        Col is K mod Max + 1,
        Pos = pos(I, Answer, Letters, across, Row, Col, Len)
    ;   integer(Down), K is B - Down, K < Size
    ->  Col is K // Max + 1,
        Row is K mod Max + 1,
        Pos = pos(I, Answer, Letters, down, Row, Col, Len)
    ;   position(B, Ws, N, Pos)
    ).

% The grid has a border of empty cells: W is N + 2, and cells count from 0.
% steps(Dir, W, D, E, Step, Side): D numbers the direction, and E the other.
steps(across, W, 1, 2, 1, W).
steps(down,   W, 2, 1, W, 1).

line_of(1, Cell, W, Line, Place) :- Line is Cell // W, Place is Cell mod W.
line_of(2, Cell, W, Line, Place) :- Line is Cell mod W, Place is Cell // W.

% How much the tables may hold, taking every integer in them as M bits long. For
% 40 words on 25 x 25 (M = 38,000) they would otherwise grow to hundreds of
% megabytes. The browser build has 256 MB for everything.
table_bytes(32_000_000).

% Put Value, which has Count large integers, in a table. If there is no room, all
% tables are emptied first. That costs time but doesn't change the search.
keep(K, Table, Value, Count, S) :-
    arg(7, S, Room),
    Room = room(Left0, All),
    (   Left0 >= Count
    ->  Left is Left0 - Count
    ;   S = s(_, Cover, Match, Info, _, _, _),
        maplist(empty_table, [Cover, Match, Info]),
        Left is All - Count
    ),
    nb_setarg(1, Room, Left),
    nb_setarg(K, Table, Value).

kept(K, Table, Value) :-
    arg(K, Table, Value),
    nonvar(Value),
    Value \== none.

empty_table(Table) :-
    forall(kept(K, Table, _), nb_setarg(K, Table, none)).

% The positions of direction D that cover Cell, and those with Cell just before
% or after them.
cover(D, Cell, S, Cover, Ends) :-
    arg(2, S, Table),
    K is Cell*2 + D,
    (   kept(K, Table, Known)
    ->  Known = c(Cover, Ends)
    ;   arg(1, S, g(Ws, _, N, W, _)),
        line_of(D, Cell, W, Line, Place),
        (   Line >= 1, Line =< N
        ->  foldl(cover_word(D, Line, Place), Ws, 0-0, Cover-Ends)
        ;   Cover = 0,
            Ends = 0
        ),
        keep(K, Table, c(Cover, Ends), 2, S)
    ).

cover_word(D, Line, Place, w(_, _, _, Len, Max, Across, Down), Cover0-Ends0,
           Cover-Ends) :-
    ( D =:= 1 -> Base = Across ; Base = Down ),
    From is Place - Len + 1,
    run(Base, Line, Max, From, Place, Mask),
    After is Place + 1,
    run(Base, Line, Max, After, After, Mask1),
    Before is Place - Len,
    run(Base, Line, Max, Before, Before, Mask2),
    Cover is Cover0 \/ Mask,
    Ends is Ends0 \/ Mask1 \/ Mask2.

% The positions of direction D that put Letter in Cell.
match(D, Cell, Letter, S, Match) :-
    S = s(g(_, Offsets, _, W, Kinds), _, Table, _, _, _, _),
    memberchk(Letter-k(K0, Where), Offsets),
    K is (Cell*2 + D - 1)*Kinds + K0 + 1,
    (   kept(K, Table, Known)
    ->  Match = Known
    ;   line_of(D, Cell, W, Line, Place),
        foldl(match_word(D, Line, Place), Where, 0, Match),
        keep(K, Table, Match, 1, S)
    ).

match_word(D, Line, Place, at(Max, Across, Down, J), Mask0, Mask) :-
    ( D =:= 1 -> Base = Across ; Base = Down ),
    From is Place - J,
    run(Base, Line, Max, From, From, Mask1),
    Mask is Mask0 \/ Mask1.

% What using a position means for the others: i(Position, Closed, Crossing,
% Touching). Touching ones lie beside it at one cell, in the same direction.
info(B, S, Info) :-
    arg(4, S, Table),
    B1 is B + 1,
    (   kept(B1, Table, Known)
    ->  Info = Known
    ;   position_info(B, S, Info),
        keep(B1, Table, Info, 3, S)
    ).

position_info(B, S, i(Pos, Closed, Crossing, Touching)) :-
    S = s(g(Ws, _, N, W, _), _, _, _, WordMasks, _, _),
    position(B, Ws, N, Pos),
    Pos = pos(I, _, Letters, Dir, Row, Col, _),
    steps(Dir, W, D, E, Step, Side),
    arg(I, WordMasks, Own),
    Start is Row*W + Col,
    Before is Start - Step,
    cover(D, Before, S, Before1, _),
    cover(E, Before, S, Before2, _),
    Closed0 is Own \/ Before1 \/ Before2,
    cells_info(Letters, Start, steps(D, E, Step, Side), S, none, none,
               Closed0, Closed1, 0, Crossing0, 0, Touching0, After),
    cover(D, After, S, After1, _),
    cover(E, After, S, After2, _),
    Closed is Closed1 \/ After1 \/ After2,
    Crossing is Crossing0 xor (Crossing0 /\ Closed),
    Touching is Touching0 xor (Touching0 /\ Closed).

% Up0 and Down0 are the positions beside the previous cell: those that are also
% beside this one lie along the word for two cells.
cells_info([], After, _, _, _, _, C, C, X, X, T, T, After).
cells_info([Letter|Letters], Cell, Steps, S, Up0, Down0,
           C0, C, X0, X, T0, T, After) :-
    Steps = steps(D, E, Step, Side),
    cover(D, Cell, S, Same, Ends1),
    cover(E, Cell, S, Other, Ends2),
    match(E, Cell, Letter, S, Match),
    Cell1 is Cell - Side,
    Cell2 is Cell + Side,
    cover(D, Cell1, S, Up, _),
    cover(D, Cell2, S, Down, _),
    (   Up0 == none
    ->  Beside = 0
    ;   Beside is (Up0 /\ Up) \/ (Down0 /\ Down)
    ),
    Clash is Other xor (Other /\ Match),
    C1 is C0 \/ Same \/ Clash \/ Ends1 \/ Ends2 \/ Beside,
    X1 is X0 \/ Match,
    T1 is T0 \/ Up \/ Down,
    Next is Cell + Step,
    cells_info(Letters, Next, Steps, S, Up, Down, C1, C, X1, X, T1, T, After).

% --- the search ---------------------------------------------------------------

% One node. Is holds the numbers of the words still to place and Used the
% positions used. Groups has, for each group of connected words, the positions
% that cross it. Needs has the other needs: one that holds a used position has
% been met.
search(Is, Open, Used, Groups, Needs0, S, Out) :-
    arg(6, S, Limit),
    count_node(Limit),
    exclude(met(Used), Needs0, Needs),
    (   Is == [], Needs == [], Groups = [_]
    ->  Out = Used
    ;   arg(5, S, WordMasks),
        fewest_word(Is, WordMasks, Open, none, 0, Count1, Need1),
        fewest(Needs, Open, Count1, Need1, Count2, Need2),
        fewest(Groups, Open, Count2, Need2, _, Need),
        Set is Need /\ Open,
        try(Set, Is, Open, Used, Groups, Needs, S, Out)
    ).

count_node(limit(Counter, Max)) :-
    arg(1, Counter, N0),
    (   Max \== inf, N0 >= Max
    ->  throw(layout_node_limit)
    ;   N is N0 + 1,
        nb_setarg(1, Counter, N)
    ).

met(Used, Need) :- Used /\ Need =\= 0.

% The need with the fewest open positions, first among the words and then among
% the others. They fail if a need has none.
fewest_word([], _, _, C, Need, C, Need).
fewest_word([I|Is], WordMasks, Open, C0, Need0, C, Need) :-
    arg(I, WordMasks, Mask),
    fewer(Mask, Open, C0, Need0, C1, Need1),
    fewest_word(Is, WordMasks, Open, C1, Need1, C, Need).

fewest([], _, C, Need, C, Need).
fewest([Mask|Masks], Open, C0, Need0, C, Need) :-
    fewer(Mask, Open, C0, Need0, C1, Need1),
    fewest(Masks, Open, C1, Need1, C, Need).

% Mask /\ Open is not bound to a variable, as that would put a large integer on
% the stack for every need. none comes after every number.
fewer(Mask, Open, Count0, Need0, Count, Need) :-
    Count1 is popcount(Mask /\ Open),
    Count1 > 0,
    (   Count1 @< Count0
    ->  Count = Count1,
        Need = Mask
    ;   Count = Count0,
        Need = Need0
    ).

% Two branches per position: use it, or close it and go on.
try(Set, Is, Open, Used, Groups, Needs, S, Out) :-
    Set =\= 0,
    B is lsb(Set),
    Bit is 1 << B,
    (   use(B, Bit, Is, Open, Used, Groups, Needs, S, Out)
    ;   Set1 is Set xor Bit,
        Open1 is Open xor Bit,
        try(Set1, Is, Open1, Used, Groups, Needs, S, Out)
    ).

use(B, Bit, Is, Open, Used, Groups, Needs, S, Out) :-
    info(B, S, i(Pos, Closed, Crossing, Touching)),
    arg(1, Pos, I),
    selectchk(I, Is, Is1),
    Open1 is Open xor (Open /\ Closed),
    join(Groups, Bit, Crossing, Groups1),
    Used1 is Used \/ Bit,
    (   Touching /\ Used =:= 0
    ->  Needs1 = Needs
    ;   between_words(Pos, S, Used, Needs, Needs1)
    ),
    search(Is1, Open1, Used1, Groups1, Needs1, S, Out).

% The groups that the new word crosses become one with it.
join([], _, Group, [Group]).
join([Group0|Groups0], Bit, Group, Groups) :-
    (   Group0 /\ Bit =:= 0
    ->  Groups = [Group0|Groups1],
        join(Groups0, Bit, Group, Groups1)
    ;   Group1 is Group \/ Group0,
        join(Groups0, Bit, Group1, Groups)
    ).

% A need for each cell beside this word that a parallel word already covers.
between_words(pos(_, _, Letters, Dir, Row, Col, _), S, Used, Needs0, Needs) :-
    arg(1, S, g(_, _, _, W, _)),
    steps(Dir, W, D, E, Step, Side),
    Start is Row*W + Col,
    findall(Need,
            ( nth0(K, Letters, _),
              Cell is Start + K*Step,
              ( Beside is Cell - Side ; Beside is Cell + Side ),
              cover(D, Beside, S, Parallel, _),
              Parallel /\ Used =\= 0,
              cover(E, Cell, S, Through1, _),
              cover(E, Beside, S, Through2, _),
              Need is Through1 /\ Through2 ),
            Needs, Needs0).

% --- a finished layout, as pw/8 records on the grid of side W -----------------

used_words(Used, S, Placed) :-
    (   Used =:= 0
    ->  Placed = []
    ;   B is lsb(Used),
        info(B, S, i(Pos, _, _, _)),
        placed_word(Pos, S, PW),
        Placed = [PW|Placed1],
        Used1 is Used xor (1 << B),
        used_words(Used1, S, Placed1)
    ).

placed_word(pos(_, Answer, Letters, Dir, Row, Col, Len), S,
            pw(Answer, Letters, Cells, Dir, Len, Start, End, _)) :-
    arg(1, S, g(_, _, _, W, _)),
    steps(Dir, W, _, _, Step, _),
    Start is Row*W + Col + 1,
    End is Start + (Len - 1)*Step,
    numlist(1, Len, Places),
    maplist(cell_at(Start, Step), Places, Cells).

cell_at(Start, Step, Place, Cell) :- Cell is Start + (Place - 1)*Step.
