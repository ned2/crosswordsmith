% layout_improve.pl - make a layout better by re-placing a few words at a time.
%
% One step takes a word or a pair of words out, with any words that cuts off
% from the rest, and searches the ways to put them back. The words that stay
% keep their places. A better layout is accepted, and so is an equally good one
% not seen before: moving between equals is what finds most of the better ones.
% The steps go round in one order, and stop when a round changes nothing.
%
% The starting layout may lack words. They are tried in every step. It proves
% nothing: only layout_proof.pl can show that a list has no layout.
%
% The work is limited by a number of steps, not by inferences. The result depends
% only on the input, and on the seed if the order of the steps is shuffled, in
% native and WASM builds alike.

:- module(crosswordsmith_layout_improve, [ improve_layout/7 ]).

% All library imports carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).
:- use_module(library(apply), [exclude/3, foldl/4, maplist/2, maplist/3]).
:- use_module(library(lists),
              [ append/3, member/2, nth1/3, reverse/2, selectchk/3 ]).
:- use_module(crosswordsmith(core),
              [ init_gs/2, assign_word/9, check_word_fits/5, entry_letters/2,
                seeded_permutation/2,
                pw_answer/2, pw_letters/2, pw_dir/2, pw_len/2, pw_start/2 ]).
:- use_module(crosswordsmith(metrics),
              [ crossing_count/6 ]).
:- use_module(crosswordsmith(layout_search),
              [ frame_window/4, crossing_placement/7, layout_on_grid/4 ]).

:- meta_predicate improve_layout(+, +, +, +, +, 3, 3).

% Take out at most this many words in a step, counting those that are cut off.
max_free(8).
% Stop the search of one step after placing this many words.
patch_nodes(30).

%!  improve_layout(+Placed0:list, +Missing0:list, +N:integer, +Steps:compound,
%!                 +Shuffle:boolean, :Score, :Note) is det.
%
%   Improve the layout Placed0 on the N x N grid: a non-empty list of pw/8
%   records, newest first, in an order in which the words can be placed.
%   Missing0 holds the input entries it lacks. call(Score, Layout, Reward, Tie)
%   rates a layout. A higher Reward is better, then a higher Tie (any term, in
%   standard order). call(Note, Layout, Reward, Tie) is called for each
%   layout of every word that is better than all before it, on the N x N grid.
%   Steps is steps(Done, Limit, More): it stops when Done reaches Limit, or
%   Limit + More while words are missing. Done is updated in place. With Shuffle
%   the steps come in an order drawn from the search seed, which must be set, so
%   that seeds that start from similar layouts still end at different ones.
improve_layout(Placed0, Missing0, N, Steps, Shuffle, Score, Note) :-
    W is 2*N + 1,
    init_gs(W, GS),
    reverse(Placed0, Oldest),
    maplist(grid_item(N, W), Oldest, Items),
    maplist(entry_word, Missing0, Missing),
    findall(A,
            ( member(item(A, _, _, _, _), Items)
            ; member(word(A, _, _), Missing) ),
            As0),
    msort(As0, As),
    length(As, Count),
    findall(Set, answer_set(Count, As, Set), Sets0),
    ( Shuffle == true -> seeded_permutation(Sets0, Sets) ; Sets = Sets0 ),
    no_layouts(Visited),
    Out = out(Score, Note, N, W, none),
    Ctx = ctx(N, W, GS, search(0, none), Out),
    length(Missing, Dropped),
    findall(Reward,
            ( keep_items(Items, N, W, GS, Placed, _),
              ignore(visited(Visited, Placed, W)),
              out_score(Out, Placed, Reward, Tie),
              note_best(Dropped, Reward, Tie, Placed, Out) ),
            [Reward0]),
    value(Dropped, Reward0, Value),
    crossing_graph(Items, W, Graph),
    (   Sets == []
    ->  true
    ;   round(Sets, Sets, no, Visited, Steps, Ctx, Graph,
              at(Items, Missing, Value))
    ).

% An item is item(Answer, Letters, Len, Start, Dir) on the canvas of side
% W = 2N+1 that layout_search.pl describes. Items are in an order in which they
% can be placed. A word still to place is word(Answer, Letters, Len).
grid_item(N, W, PW, item(Answer, Letters, Len, Start, Dir)) :-
    pw_item(PW, item(Answer, Letters, Len, Start0, Dir)),
    Start is ((Start0 - 1) // N)*W + (Start0 - 1) mod N + 1.

pw_item(PW, item(Answer, Letters, Len, Start, Dir)) :-
    pw_answer(PW, Answer),
    pw_letters(PW, Letters),
    pw_len(PW, Len),
    pw_dir(PW, Dir),
    pw_start(PW, Start).

entry_word(Entry, word(Answer, Letters, Len)) :-
    Entry = [Answer|_],
    entry_letters(Entry, Letters),
    length(Letters, Len).

item_word(item(Answer, Letters, Len, _, _), word(Answer, Letters, Len)).

% One word more always beats any reward.
value(Dropped, Reward, Value) :-
    Value is Reward - 100000*Dropped.

out_score(out(Score, _, _, _, _), Placed, Reward, Tie) :-
    call(Score, Placed, Reward, Tie).

note_best(0, Reward, Tie, Placed, Out) :-
    Out = out(_, Note, N, W, Best),
    Reward-Tie @> Best, !,              % none comes before any Reward-Tie
    nb_setarg(5, Out, Reward-Tie),
    \+ \+ ( layout_on_grid(Placed, W, N, OnGrid),
            call(Note, OnGrid, Reward, Tie) ).
note_best(_, _, _, _, _).

% ---------------------------------------------------------------------------
% The steps
% ---------------------------------------------------------------------------

% Singles, then pairs. Pairs go by distance in the sorted list, so that
% neighbours in this order share few words.
answer_set(Count, As, [A]) :-
    Count > 1,
    member(A, As).
answer_set(Count, As, [A, B]) :-
    Last is Count - 1,
    Count > 2,
    between(1, Last, Distance),
    nth1(I, As, A),
    J is I + Distance,
    nth1(J, As, B).

round([], _, no, _, _, _, _, _) :- !.
round([], Sets, yes, Visited, Steps, Ctx, Graph, At) :- !,
    round(Sets, Sets, no, Visited, Steps, Ctx, Graph, At).
round([Set|Rest], Sets, Moved, Visited, Steps, Ctx, Graph, At) :-
    At = at(Items, Missing, Value),
    (   step(Steps, Missing)
    ->  search_without(Set, Graph, Items, Missing, Value, Visited, Ctx),
        Ctx = ctx(_, W, _, Search, _),
        (   arg(2, Search, found(Items1, Missing1, Value1))
        ->  crossing_graph(Items1, W, Graph1),
            round(Rest, Sets, yes, Visited, Steps, Ctx, Graph1,
                  at(Items1, Missing1, Value1))
        ;   round(Rest, Sets, Moved, Visited, Steps, Ctx, Graph, At)
        )
    ;   true
    ).

step(Steps, Missing) :-
    Steps = steps(Done, Limit, More),
    ( Missing == [] -> Done < Limit ; Done < Limit + More ),
    Done1 is Done + 1,
    nb_setarg(1, Steps, Done1).

% Leaves the best layout found in Ctx, or none. Beyond a better one, any new
% layout with as many words will do while words are missing. Once they are all
% in, its reward has to be as high too.
search_without(Set, Graph, Items, Missing, Value, Visited, Ctx) :-
    Ctx = ctx(_, _, _, Search, _),
    nb_setarg(1, Search, 0),
    nb_setarg(2, Search, none),
    findall(I, ( nth1(I, Items, item(A, _, _, _, _)), memberchk(A, Set) ), Patch0),
    (   Patch0 = [_|_],                 % not only missing words
        cut_off(Graph, Patch0, Patch),
        length(Patch, Free),
        max_free(MaxFree),
        Free =< MaxFree
    ->  findall(Item, ( nth1(I, Items, Item), \+ memberchk(I, Patch) ), Kept),
        findall(Word, ( member(I, Patch), nth1(I, Items, Item),
                        item_word(Item, Word) ), Taken),
        append(Missing, Taken, Words),
        length(Items, Count),
        MinKept is max(1, Count - MaxFree),
        (   Missing == []
        ->  Least = Value
        ;   length(Missing, Dropped),
            value(Dropped, 0, Least)
        ),
        Target is Least - 1,
        search_rest(Kept, Words, MinKept, goal(Target, Value, Visited), Ctx)
    ;   true
    ).

% Which words cross. A graph is a list of I-Js: word I (its place in Items)
% crosses the words Js.
crossing_graph(Items, W, Graph) :-
    findall(I-Js,
            ( nth1(I, Items, A),
              findall(J, ( nth1(J, Items, B), J \== I, items_cross(W, A, B) ), Js) ),
            Graph).

items_cross(W, item(_, _, LA, SA, across), item(_, _, LB, SB, down)) :- !,
    cross_at(W, SA, LA, SB, LB).
items_cross(W, item(_, _, LA, SA, down), item(_, _, LB, SB, across)) :-
    cross_at(W, SB, LB, SA, LA).

cross_at(W, SA, LA, SD, LD) :-
    RA is (SA - 1) // W, CA is (SA - 1) mod W,
    RD is (SD - 1) // W, CD is (SD - 1) mod W,
    CD >= CA, CD < CA + LA,
    RA >= RD, RA < RD + LD.

% Every word that can be reached from Queue without passing through Without.
reach([], _, _, Seen, Seen).
reach([I|Is], Graph, Without, Seen0, Seen) :-
    memberchk(I-Js, Graph),
    findall(J, ( member(J, Js), \+ memberchk(J, Without), \+ memberchk(J, Seen0) ), New),
    append(New, Is, Queue),
    append(New, Seen0, Seen1),
    reach(Queue, Graph, Without, Seen1, Seen).

% Patch is Patch0 and every word that is not in the largest part left without it.
cut_off(Graph, Patch0, Patch) :-
    findall(I, ( member(I-_, Graph), \+ memberchk(I, Patch0) ), Rest),
    parts(Rest, Graph, Patch0, Parts),
    findall(L-P, ( member(P, Parts), length(P, L0), L is -L0 ), Sized),
    keysort(Sized, [_-Largest|_]),
    findall(I, ( member(I-_, Graph), \+ memberchk(I, Largest) ), Patch).

parts([], _, _, []).
parts([I|Is], Graph, Patch, [Part|Parts]) :-
    reach([I], Graph, Patch, [I], Part),
    findall(J, ( member(J, Is), \+ memberchk(J, Part) ), Rest),
    parts(Rest, Graph, Patch, Parts).

% ---------------------------------------------------------------------------
% Search the ways to put the words back
% ---------------------------------------------------------------------------

% Goal is goal(Target, Current, Visited): the layout must have a value above
% Current, or above Target and not be in Visited, to which every layout found
% is added. Gives up if fewer than MinKept items can stay.
search_rest(Kept, Words, MinKept, Goal, Ctx) :-
    Ctx = ctx(N, W, GS, _, Out),
    \+ \+ (   keep_items(Kept, N, W, GS, Placed, Lost),
              length(Placed, Stay),
              Stay >= MinKept
          ->  out_score(Out, Placed, Reward, _),
              layout_box(Placed, W, Box),
              maplist(item_word, Lost, LostWords),
              append(Words, LostWords, All),
              numbered(All, 1, Free),
              add_words(Free, Placed, Placed, [], [], Box, Reward, Goal, Ctx)
          ;   true
          ).

numbered([], _, []).
numbered([word(Answer, Letters, Len)|Ws], I, [free(I, Answer, Letters, Len)|Fs]) :-
    I1 is I + 1,
    numbered(Ws, I1, Fs).

% Upper is at least the reward of the words that stay plus 12 for each crossing
% made since: a crossing adds one checked letter to two words, each worth at
% most 5 + 1. An option is o(MinusCrossings, I, Start, Dir), so sorting puts
% most crossings first. Banned options were tried higher up: leaving them out
% makes each layout come up once.
add_words(Free, Placed, Newest, Options0, Banned, Box, Upper, Goal, Ctx) :-
    consider(Free, Placed, Upper, Goal, Ctx),
    (   Free == []
    ->  true
    ;   Ctx = ctx(N, W, GS, _, _),
        Box = box(MinR, MaxR, MinC, MaxC),
        frame_window(floating(N), W, bbox(MinR, MaxR, MinC, MaxC), Win),
        findall(Option,
                option(Free, Newest, Options0, Banned, Box, Win, N, W, GS, Option),
                Options1),
        sort(Options1, Options),
        findall(Most, ( member(free(I, _, _, _), Free),
                        ( memberchk(o(M, I, _, _), Options) -> Most is -M ; Most = 0 ) ),
                Mosts),
        length(Free, K),
        Pairs is K*(K - 1)//2,
        try_options(Options, Free, Mosts, Pairs, Placed, Banned, Box, Upper, Goal, Ctx)
    ).

% Stop here, leaving out the words still free, if that can beat the target.
consider(Free, Placed, Upper, goal(Target, Current, Visited), Ctx) :-
    Ctx = ctx(_, _, _, Search, Out),
    length(Free, Dropped),
    value(Dropped, Upper, Most),
    best_so_far(Search, Target, Best),
    (   Most > Best
    ->  out_score(Out, Placed, Reward, Tie),
        note_best(Dropped, Reward, Tie, Placed, Out),
        value(Dropped, Reward, Value),
        (   Value > Best,
            new_or_better(Visited, Placed, Ctx, Value, Current)
        ->  reverse(Placed, Oldest),
            maplist(pw_item, Oldest, Items),
            findall(word(A, Ls, L), member(free(_, A, Ls, L), Free), Missing),
            nb_setarg(2, Search, found(Items, Missing, Value))
        ;   true
        )
    ;   true
    ).

new_or_better(Visited, Placed, ctx(_, W, _, _, _), Value, Current) :-
    (   visited(Visited, Placed, W)
    ->  Value > Current
    ;   true
    ).

% The layouts seen: a table of lists, updated in place. (library(nb_set) would
% do, but the browser build leaves it out.)
no_layouts(Visited) :-
    length(Buckets, 4093),
    maplist(=([]), Buckets),
    compound_name_arguments(Visited, visited, Buckets).

% Placed was in the table. If not, it is now.
visited(Visited, Placed, W) :-
    relative_cells(Placed, W, Key),
    term_hash(Key, Hash),
    I is Hash mod 4093 + 1,
    arg(I, Visited, Bucket),
    (   memberchk(Key, Bucket)
    ->  true
    ;   nb_setarg(I, Visited, [Key|Bucket]),
        fail
    ).

option(Free, _, Options, _, Box, _, N, W, GS, Option) :-
    member(o(_, I, Start, Dir), Options),
    memberchk(free(I, _, Letters, Len), Free),
    grown_box(Dir, Start, Len, W, Box, Box1),
    box_fits(Box1, N),
    counted_option(Letters, I, Start, Dir, W, GS, Option).
option(Free, Newest, _, Banned, _, Win, _, W, GS, Option) :-
    member(free(I, _, Letters, Len), Free),
    crossing_placement(Letters, Len, Newest, W, Win, Start, Dir),
    \+ memberchk(o(_, I, Start, Dir), Banned),
    counted_option(Letters, I, Start, Dir, W, GS, Option).

counted_option(Letters, I, Start, Dir, W, GS, o(M, I, Start, Dir)) :-
    check_word_fits(Letters, Start, Dir, W, GS),
    GS = gs(Grid, _),
    crossing_count(Letters, Start, Dir, W, Grid, Crossings),
    M is -Crossings.

try_options([], _, _, _, _, _, _, _, _, _).
try_options([Option|Rest], Free, Mosts, Pairs, Placed, Banned, Box, Upper, Goal, Ctx) :-
    Ctx = ctx(_, W, GS, Search, _),
    Option = o(M, I, Start, Dir),
    Crossings is -M,
    % The options still open have at most this many crossings, and two of the
    % words cross each other at most once.
    foldl(add_capped(Crossings), Mosts, Pairs, Bound),
    Goal = goal(Target, _, _),
    best_so_far(Search, Target, Best),
    arg(1, Search, Nodes),
    (   Upper + 12*Bound =< Best
    ->  true                            % nor can any later option
    ;   patch_nodes(Most), Nodes >= Most
    ->  true
    ;   Nodes1 is Nodes + 1,
        nb_setarg(1, Search, Nodes1),
        \+ \+ ( selectchk(free(I, Answer, Letters, Len), Free, Free1),
                assign_word(Answer, Letters, Len, Start, Dir, W, GS, PW, GS),
                extend_box(W, PW, Box, Box1),
                Upper1 is Upper + 12*Crossings,
                exclude(option_of(I), Rest, Options1),
                add_words(Free1, [PW|Placed], [PW], Options1, Banned, Box1, Upper1,
                          Goal, Ctx) ),
        try_options(Rest, Free, Mosts, Pairs, Placed, [Option|Banned], Box, Upper,
                    Goal, Ctx)
    ).

add_capped(Cap, Most, Sum0, Sum) :-
    Sum is Sum0 + min(Cap, Most).

option_of(I, o(_, I, _, _)).

best_so_far(Search, Target, Best) :-
    arg(2, Search, Found),
    ( Found = found(_, _, Value) -> Best = Value ; Best = Target ).

% A sorted list of p(Answer, Row, Col, Dir), with the bounding box starting at
% row 0, column 0: the same for a layout wherever it lies.
relative_cells(Placed, W, Words) :-
    layout_box(Placed, W, box(MinR, _, MinC, _)),
    findall(p(Answer, Row, Col, Dir),
            ( member(PW, Placed),
              pw_answer(PW, Answer),
              pw_dir(PW, Dir),
              pw_start(PW, S),
              Row is (S - 1) // W - MinR,
              Col is (S - 1) mod W - MinC ),
            Words0),
    msort(Words0, Words).

% ---------------------------------------------------------------------------
% Putting items back on the canvas
% ---------------------------------------------------------------------------

% Put items back at the same relative positions, moved so that the whole N x N
% window lies on the canvas. The first item starts the layout and every other
% has to touch what is already there and be legal, so items are retried until a
% pass places none. Lost holds those left over: a word that is no longer there
% joined them to the rest, or made it legal for two of their letters to be
% neighbours.
keep_items([First|Items], N, W, GS, Placed, Lost) :-
    items_offset([First|Items], N, W, Offset),
    put_item(First, Offset, W, GS, PW),
    put_items(Items, [], none, Offset, W, GS, [PW], Placed, Lost).

put_items([], Skipped0, Progress, Offset, W, GS, Placed0, Placed, Lost) :-
    (   Progress == some,
        Skipped0 = [_|_]
    ->  reverse(Skipped0, Skipped),
        put_items(Skipped, [], none, Offset, W, GS, Placed0, Placed, Lost)
    ;   Placed = Placed0,
        Lost = Skipped0
    ).
put_items([Item|Items], Skipped, Progress, Offset, W, GS, Placed0, Placed, Lost) :-
    (   touches(Item, Offset, W, GS),
        put_item(Item, Offset, W, GS, PW)
    ->  put_items(Items, Skipped, some, Offset, W, GS, [PW|Placed0], Placed, Lost)
    ;   put_items(Items, [Item|Skipped], Progress, Offset, W, GS, Placed0, Placed,
                  Lost)
    ).

put_item(item(Answer, Letters, Len, Start0, Dir), Offset, W, GS, PW) :-
    Start is Start0 + Offset,
    assign_word(Answer, Letters, Len, Start, Dir, W, GS, PW, GS).

touches(item(_, _, Len, Start0, Dir), Offset, W, gs(Grid, _)) :-
    Start is Start0 + Offset,
    ( Dir == across -> Step = 1 ; Step = W ),
    touches_(Len, Start, Step, Grid).

touches_(Len, Cell, Step, Grid) :-
    Len > 0,
    arg(Cell, Grid, Letter),
    (   nonvar(Letter)
    ->  true
    ;   Len1 is Len - 1,
        Cell1 is Cell + Step,
        touches_(Len1, Cell1, Step, Grid)
    ).

% With the bounding box ending at row N and column N, every row and column the
% window allows lies in 1..2N-1.
items_offset(Items, N, W, Offset) :-
    foldl(extend_box_item(W), Items, box(W, 0, W, 0), box(_, MaxR, _, MaxC)),
    Offset is (N - MaxR)*W + N - MaxC.

% ---------------------------------------------------------------------------
% Bounding box: box(MinR, MaxR, MinC, MaxC), 0-based
% ---------------------------------------------------------------------------

layout_box(Placed, W, Box) :-
    foldl(extend_box(W), Placed, box(W, 0, W, 0), Box).

extend_box(W, PW, Box0, Box) :-
    pw_dir(PW, Dir),
    pw_start(PW, Start),
    pw_len(PW, Len),
    grown_box(Dir, Start, Len, W, Box0, Box).

extend_box_item(W, item(_, _, Len, Start, Dir), Box0, Box) :-
    grown_box(Dir, Start, Len, W, Box0, Box).

grown_box(across, Start, Len, W, box(MinR0, MaxR0, MinC0, MaxC0),
          box(MinR, MaxR, MinC, MaxC)) :-
    Row is (Start - 1) // W,
    Col is (Start - 1) mod W,
    MinR is min(MinR0, Row),
    MaxR is max(MaxR0, Row),
    MinC is min(MinC0, Col),
    MaxC is max(MaxC0, Col + Len - 1).
grown_box(down, Start, Len, W, box(MinR0, MaxR0, MinC0, MaxC0),
          box(MinR, MaxR, MinC, MaxC)) :-
    Row is (Start - 1) // W,
    Col is (Start - 1) mod W,
    MinR is min(MinR0, Row),
    MaxR is max(MaxR0, Row + Len - 1),
    MinC is min(MinC0, Col),
    MaxC is max(MaxC0, Col).

box_fits(box(MinR, MaxR, MinC, MaxC), N) :-
    MaxR - MinR < N,
    MaxC - MinC < N.
