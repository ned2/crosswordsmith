% gridgen.pl - the scored grid generator (design-spec §8.3a, DP-12): the engine
% behind the `grids` verb. It makes blank blocked grids and knows nothing about
% words: a SLOT here is a run of white squares that will later hold one answer.
%
%   rubric dict -> search a pool of distinct legal grids -> score each
%               -> take the best K, skipping near-copies -> result dict
%
% The search is random row by row with backtracking. Only the rows down to the
% middle are chosen; 180-degree symmetry gives the rest. A column slot is
% checked at the row that closes it, so a bad branch dies early. Every find
% restarts from an empty grid, because neighbouring solutions are near-copies.
%
% A row is an integer, bit C set = column C is white. For the two `half`
% checking levels the grid is built on a LATTICE: the squares whose row parity
% is DR and column parity is DC are always black. Rows and columns off that
% parity are "live" (they hold slots); in a "dead" row every white square is
% crossed only by a column slot. With `full` checking there is no lattice.
%
% The search applies the rules itself, because lint costs far more than finding
% a grid. `stockgrid_validate/4` (lint's rules) still has the last word on every
% grid that is returned, so a mistake in the search could never emit an illegal
% one; the test suite also holds a whole pool to it.
%
% Exports: gridgen_solve/2 (CLI seam) and gridgen_run/3 (the file-free engine
% entry). Internals are reached by tests as crosswordsmith_gridgen:Pred(...).

:- module(crosswordsmith_gridgen,
          [ gridgen_solve/2,
            gridgen_run/3
          ]).

% All library imports carry explicit import lists so a
% qsave_program(..., [autoload(false)]) build resolves them (P11/C5).
:- use_module(library(json), [json_read_dict/2, json_write_dict/2]).
:- use_module(library(aggregate), [aggregate_all/3]).
:- use_module(library(apply), [foldl/4, maplist/2, maplist/3, maplist/4]).
:- use_module(library(assoc),
              [empty_assoc/1, get_assoc/3, put_assoc/4]).
:- use_module(library(lists),
              [append/3, member/2, memberchk/2, nth0/3, nth0/4, numlist/3,
               reverse/2, sum_list/2]).
:- use_module(library(option), [option/3]).

:- use_module(crosswordsmith(core),
              [ prng_draw/1, prng_seed_state/1, verbose_report/2 ]).
:- use_module(crosswordsmith(stockgrid),
              [ stockgrid_validate/4 ]).


% --- tuning ------------------------------------------------------------------

default_seed(1).                  % no --seed: the same as --seed 1 (INV-2)
default_budget(3_000_000_000).    % inferences, checked between attempts
% row_tries(+DR, -T): random fills tried per row before backing up. Rows without
% a lattice fail far more often, and giving up on them early wastes the rows above.
row_tries(none, 8) :- !.
row_tries(_, 4).
max_dead_row_extra(4).            % blocks added to a dead row's lattice blocks
lattice_patience(500).            % failed attempts before trying the next lattice
max_row_blocks(N, B) :- B is N // 3.


% --- entry points ------------------------------------------------------------

%!  gridgen_solve(+File:atom, +Options:list) is semidet.
%
%   The `grids` CLI seam: read the rubric File, run gridgen_run/3 and write
%   the result on current output. Fewer grids than asked for is reported on
%   stderr but succeeds; no grid at all is reported and FAILS with nothing
%   written (AC-GRID-6). Throws gridgen_* errors on a bad rubric.
gridgen_solve(File, Options) :-
    setup_call_cleanup(open(File, read, S),
                       catch(json_read_dict(S, Dict), error(syntax_error(_), _),
                             throw(error(gridgen_not_json(File), _))),
                       close(S)),
    gridgen_run(Dict, Options, outcome(Result, Stop)),
    _{grids:Grids, pool:Pool, seed:Seed} :< Result,
    length(Grids, Found),
    option(count(K), Options, 10),
    report_shortfall(Found, K, Pool, Stop),
    Found > 0,
    verbose_report("grids: ~w chosen from ~w legal grids (seed ~w)~n",
                   [Found, Pool, Seed]),
    current_output(Out),
    json_write_dict(Out, Result),
    nl(Out).

report_shortfall(Found, K, _, _) :- Found >= K, !.
report_shortfall(Found, K, Pool, Stop) :-
    (   Stop == budget
    ->  format(user_error,
               "grids: found ~w of ~w grids; the budget ended after ~w legal grids (raise --budget, or loosen the rubric's rules)~n",
               [Found, K, Pool])
    ;   format(user_error,
               "grids: found ~w of ~w grids; the rest of the pool of ~w was too similar (raise --pool, or loosen the rubric's variety)~n",
               [Found, K, Pool])
    ).

%!  gridgen_run(+Rubric:dict, +Options:list, -Outcome) is det.
%
%   The file-free engine entry. Rubric is the parsed rubric object. Options:
%   count(K) (default 10), pool(M) (default 1000), budget(B) and seed(N), where
%   -1 for the last two means the engine default. Outcome is
%   outcome(Result, Stop): Result is the output dict {rubric, seed, pool,
%   grids}, best grid first; Stop is `pool` when the pool was filled and
%   `budget` when the budget ended first. Reseeds core's PRNG stream. Throws
%   error(gridgen_rubric(Where, Problem), _) on a bad rubric, before searching.
gridgen_run(RubricDict, Options, outcome(Result, Stop)) :-
    parse_rubric(RubricDict, rubric(Name, N, Rules, Terms, Variety)),
    option(count(K), Options, 10),
    option(pool(M), Options, 1000),
    option(budget(B0), Options, -1),
    option(seed(S0), Options, -1),
    ( B0 == -1 -> default_budget(Budget) ; Budget = B0 ),
    ( S0 == -1 -> default_seed(Seed) ; Seed = S0 ),
    prng_seed_state(Seed),
    search_pool(N, Rules, M, Budget, Pool, Stop),
    length(Pool, PoolSize),
    maplist(score_grid(N, Terms), Pool, Scored),
    sort(Scored, Ranked),                 % -Score first, then the rows: fixed ties
    Rules = rules(Checking, _, _, _, _),
    choose_varied(Ranked, K, N, Checking, Variety, Chosen),
    grid_dicts(Chosen, 1, Name, Seed, N, Grids),
    Result = _{rubric:Name, seed:Seed, pool:PoolSize, grids:Grids}.

grid_dicts([], _, _, _, _, []).
grid_dicts([scored(Neg, Rows, _, Features)|Cs], I, Name, Seed, N, [D|Ds]) :-
    format(string(GridName), "~w-s~w-~|~`0t~d~3+", [Name, Seed, I]),
    Score is -Neg,
    maplist(row_string(N), Rows, Mask),
    D = _{name:GridName, size:N, symmetry:"rot180", mask:Mask,
          score:Score, features:Features},
    I1 is I + 1,
    grid_dicts(Cs, I1, Name, Seed, N, Ds).


% --- the rubric --------------------------------------------------------------
% rubric(Name, N, rules(Checking, MinLen, MinSlots, MaxSlots, MaxBlocks),
%        [term(Feature, Range, Shape, Weight, Echo), ...],
%        variety(MinDiff, MaxSame))
% Every object rejects keys it does not know: a misspelt rule that was quietly
% ignored would look like a rule that was obeyed (INV-3).

parse_rubric(D, rubric(Name, N, Rules, Terms, Variety)) :-
    known_keys(D, rubric, [name, size, rules, score, variety]),
    need(D, rubric, name, RawName),
    (   string(RawName), RawName \== "" -> atom_string(Name, RawName)
    ;   bad(name, "must be a non-empty string") ),
    need(D, rubric, size, N),
    (   integer(N), N >= 9, N =< 23, N mod 2 =:= 1 -> true
    ;   bad(size, "must be an odd whole number from 9 to 23") ),
    need(D, rubric, rules, RD),
    parse_rules(RD, N, Rules),
    need(D, rubric, score, SD),
    (   is_list(SD), SD = [_|_] -> maplist(parse_term(N), SD, Terms)
    ;   bad(score, "must be a non-empty list of terms") ),
    (   get_dict(variety, D, VD) -> true ; VD = _{} ),
    parse_variety(VD, Variety).

parse_rules(D, N, rules(Checking, MinLen, MinSlots, MaxSlots, MaxBlocks)) :-
    known_keys(D, rules, [checking, minLength, minSlots, maxSlots, maxBlocks]),
    need(D, rules, checking, C0),
    (   string(C0), atom_string(Checking, C0),
        memberchk(Checking, [full, half, 'half-rounded-down'])
    ->  true
    ;   bad('rules.checking', "must be \"full\", \"half\" or \"half-rounded-down\"") ),
    count_key(D, rules, minLength, 3, MinLen),
    (   MinLen >= 3, MinLen =< N -> true
    ;   bad('rules.minLength', "must be from 3 to the grid size") ),
    count_key(D, rules, minSlots, 0, MinSlots),
    count_key(D, rules, maxSlots, inf, MaxSlots),
    count_key(D, rules, maxBlocks, inf, MaxBlocks),
    (   MaxSlots \== inf, MinSlots > MaxSlots
    ->  bad('rules.minSlots', "must not be greater than maxSlots")
    ;   true ).

parse_term(N, D, term(Feature, Lo-Hi, Shape, Weight, Echo)) :-
    known_keys(D, score, [feature, weight, target, above, minLength, maxLength]),
    need(D, score, feature, F0),
    (   string(F0), atom_string(Feature, F0), feature(Feature) -> true
    ;   findall(F, feature(F), Fs), atomic_list_concat(Fs, ', ', Known),
        format(string(Msg), "unknown feature ~q; choose from ~w", [F0, Known]),
        bad('score.feature', Msg) ),
    need(D, score, weight, Weight),
    ( integer(Weight) -> true ; bad('score.weight', "must be a whole number") ),
    (   Feature \== slots,
        ( get_dict(minLength, D, _) ; get_dict(maxLength, D, _) )
    ->  bad('score.minLength/maxLength', "only the slots feature takes a length range")
    ;   true ),
    count_key(D, score, minLength, 0, Lo),
    count_key(D, score, maxLength, N, Hi),
    (   Lo =< Hi -> true
    ;   bad('score.minLength', "must not be greater than maxLength") ),
    count_key(D, score, target, none, Target),
    count_key(D, score, above, none, Above),
    (   Target \== none, Above \== none
    ->  bad(score, "a term takes target or above, not both")
    ;   Target \== none -> Shape = target(Target)
    ;   Above \== none -> Shape = above(Above)
    ;   Shape = plain ),
    Echo = D.

parse_variety(D, variety(MinDiff, MaxSame)) :-
    known_keys(D, variety, [minCellDifference, maxSameLengths]),
    count_key(D, variety, minCellDifference, 0, MinDiff),
    count_key(D, variety, maxSameLengths, inf, MaxSame),
    ( MaxSame == 0 -> bad('variety.maxSameLengths', "must be at least 1") ; true ).

known_keys(D, Where, Known) :-
    (   is_dict(D) -> true
    ;   bad(Where, "must be an object") ),
    dict_pairs(D, _, Pairs),
    (   member(K-_, Pairs), \+ memberchk(K, Known)
    ->  atomic_list_concat(Known, ', ', List),
        format(string(Msg), "unknown key ~q; known keys are ~w", [K, List]),
        bad(Where, Msg)
    ;   true ).

need(D, Where, Key, V) :-
    (   get_dict(Key, D, V) -> true
    ;   format(string(Msg), "needs a \"~w\"", [Key]), bad(Where, Msg) ).

% An optional whole number >= 0.
count_key(D, Where, Key, Default, V) :-
    (   get_dict(Key, D, V0)
    ->  (   integer(V0), V0 >= 0 -> V = V0
        ;   atomic_list_concat([Where, Key], '.', Path),
            bad(Path, "must be a whole number, 0 or more") )
    ;   V = Default ).

bad(Where, Msg) :- throw(error(gridgen_rubric(Where, Msg), _)).


% --- the pool: restart, keep what is new and legal ---------------------------

search_pool(N, Rules, M, Budget, Pool, Stop) :-
    findall(SP, search_params(N, Rules, SP), SPs0),
    lattice_rota(SPs0, SPs),
    statistics(inferences, I0),
    Limit is I0 + Budget,
    empty_assoc(Seen),
    pool_loop(M, SPs, 0, Limit, Seen, [], Pool, Stop).

% Published British grids are mostly on the (1,1) lattice, whose edge lines are
% all live (109 of the 149 in GNOME Crosswords), so it gets four finds in six.
% Those grids also fit given words best (DP-12).
lattice_rota([A, B, C], [A, B, A, A, C, A]) :- !.
lattice_rota(SPs, SPs).

% SPs is the lattice rota: the head is in use, and it goes to the back after a
% find, or after lattice_patience/1 failures so an impossible one cannot stall
% the others. Failures is that count.
pool_loop(0, _, _, _, _, Pool, Pool, pool) :- !.
pool_loop(M, [SP|SPs], Failures, Limit, Seen, Acc, Pool, Stop) :-
    statistics(inferences, I),
    (   I > Limit
    ->  Pool = Acc, Stop = budget
    ;   attempt(SP, Rows),
        arg(1, SP, N),
        connected(N, Rows),
        canonical(N, Rows, Key),
        \+ get_assoc(Key, Seen, _)
    ->  put_assoc(Key, Seen, true, Seen1),
        append(SPs, [SP], Rota),
        M1 is M - 1,
        pool_loop(M1, Rota, 0, Limit, Seen1, [Rows|Acc], Pool, Stop)
    ;   Failures1 is Failures + 1,
        lattice_patience(Max),
        (   Failures1 >= Max
        ->  append(SPs, [SP], Rota), Next = 0
        ;   Rota = [SP|SPs], Next = Failures1 ),
        pool_loop(M, Rota, Next, Limit, Seen, Acc, Pool, Stop)
    ).

% A grid and its transpose count as one: the key is the lesser of the two.
canonical(N, Rows, Key) :-
    transpose_rows(N, Rows, Cols),
    ( Rows @=< Cols -> Key = Rows ; Key = Cols ).

transpose_rows(N, Rows, Cols) :-
    Last is N - 1,
    numlist(0, Last, Is),
    maplist(column_bits(Rows), Is, Cols).
column_bits(Rows, C, Bits) :- column_bits(Rows, C, 0, 0, Bits).
column_bits([], _, _, Bits, Bits).
column_bits([W|Ws], C, R, B0, Bits) :-
    B1 is B0 \/ (((W >> C) /\ 1) << R),
    R1 is R + 1,
    column_bits(Ws, C, R1, B1, Bits).

connected(N, Rows) :-
    row_bits(N, Rows, White),
    Start is White /\ -White,
    flood(Start, White, N, White).

% legal(+Checking, +N, +Rows): lint's verdict on a finished grid.
legal(Checking, N, Rows) :-
    maplist(row_chars(N), Rows, Mask),
    lint_profile_for(Checking, Profile),
    stockgrid_validate(grid(generated, N, Mask), Profile, _, Fails),
    forall(member(fail(Rule, _, _), Fails), permitted_fail(Checking, Rule)).

lint_profile_for(full, american).
lint_profile_for(half, 'blocked-uk').
lint_profile_for('half-rounded-down', 'blocked-uk').
% blocked-uk rounds half up, so the looser level trips this one rule only.
permitted_fail('half-rounded-down', checked_half).

row_chars(N, W, Chars) :-
    Last is N - 1,
    findall(Ch, ( between(0, Last, C), ( W /\ (1 << C) =:= 0 -> Ch = '#' ; Ch = '.' ) ),
            Chars).
row_string(N, W, S) :- row_chars(N, W, Chars), string_chars(S, Chars).


% --- one attempt: rows 0..Mid, then the mirrored half ------------------------
% sp(N, Mid, DR, DC, Limits, ColOk, LiveRows, MidRows, DeadCols, DeadMidCols, Aim)
%   DR/DC      the lattice's dead row/column parities, or `none`
%   Limits     lim(MinSlots, MaxSlots, MaxBlocks)
%   ColOk      slot_ok/5 closure for column slots
%   LiveRows / MidRows      row tables (below) for a live row / the middle row
%   DeadCols / DeadMidCols  the columns a dead row / dead middle row may block
%   Aim        aim(Live, MidLive, Dead, MidDead): count_weights/3 lists, below
% The fourth lattice, (0,1), is left out: it only yields transposes of (1,0).

search_params(N, rules(Checking, MinLen, MinSlots, MaxSlots, MaxBlocks), SP) :-
    Mid is N // 2, Last is N - 1,
    lattice(Checking, DR, DC),
    max_row_blocks(N, B),
    row_table(N, B, slot_ok(DC, Checking, MinLen), LiveRows),
    middle_table(N, B, slot_ok(DC, Checking, MinLen), MidRows),
    findall(C, ( between(0, Last, C), live(DC, C) ), DeadCols),
    findall(C, ( between(0, Mid, C), live(DC, C) ), DeadMidCols),
    SP = sp(N, Mid, DR, DC, lim(MinSlots, MaxSlots, MaxBlocks),
            slot_ok(DR, Checking, MinLen), LiveRows, MidRows, DeadCols, DeadMidCols,
            Aim),
    block_aim(N, DR, DC, B, MinSlots, MaxSlots, Aim).

% block_aim/7: how many blocks to put in a row, on average. Drawing the number
% evenly from 0 up lands most grids outside the rubric's slot range, so the
% average is set to hit the middle of that range:
%   - on a lattice, a line cut C times holds C+1 slots, and the cuts in the
%     down slots are the blocks added to dead rows;
%   - with full checking, published grids have about one block per two slots.
% The 5/4 makes up for cuts that only shorten a slot at the edge.
block_aim(N, DR, DC, B, MinSlots, MaxSlots, aim(Live, MidLive, Dead, MidDead)) :-
    slot_goal(N, DR, MinSlots, MaxSlots, Goal),
    Last is N - 1,
    aggregate_all(count, ( between(0, Last, R), live(DR, R) ), LiveRows),
    aggregate_all(count, ( between(0, Last, C), live(DC, C) ), LiveCols),
    (   DR == none
    ->  Num is 5 * Goal, Den is 4 * 2 * N, DeadNum = 0, DeadDen = 1
    ;   Lines is LiveRows + LiveCols,
        Num is 5 * max(1, Goal - Lines), Den is 4 * Lines,
        DeadNum is Num * LiveCols, DeadDen is Den * (N - LiveRows) ),
    Half is (B + 1) // 2, Den2 is 2 * Den, DeadDen2 is 2 * DeadDen,
    max_dead_row_extra(X),
    count_weights(B, Num/Den, Live),
    count_weights(Half, Num/Den2, MidLive),
    count_weights(X, DeadNum/DeadDen, Dead),
    count_weights(1, DeadNum/DeadDen2, MidDead).

% The middle of the rubric's range; if an end is missing, the usual count (2N on
% a lattice, 5N with full checking) or the end that is given, if that is stricter.
slot_goal(N, DR, Min, Max, Goal) :-
    ( DR == none -> Usual is 5 * N ; Usual is 2 * N ),
    (   Max == inf -> Goal is max(Min, Usual)
    ;   Min =:= 0  -> Goal is min(Max, Usual)
    ;   Goal is (Min + Max) // 2 ).

% Weights for 0..Max with mean near M = Num/Den: ((M + 1/3)^K / K!)^3. That is
% Poisson's formula cubed (Conway-Maxwell-Poisson), which bunches the draws close
% to M: published grids cut nearly every line about equally often, where plain
% Poisson leaves many lines uncut and so gives too many full-width slots.
% Integers throughout, so that every platform draws the same grids.
count_weights(Max, Num/Den, Weights) :-
    findall(W, ( between(0, Max, K), factorial(K, F),
                 W is max(1, 1_000_000 * (3 * Num + Den) ** (3 * K) // ((3 * Den) ** K * F) ** 3) ),
            Weights).

factorial(0, 1) :- !.
factorial(K, F) :- K1 is K - 1, factorial(K1, F1), F is K * F1.

lattice(full, none, none) :- !.
lattice(_, 1, 1).
lattice(_, 1, 0).
lattice(_, 0, 0).

live(none, _) :- !.
live(Dead, I) :- I mod 2 =\= Dead.

% May a slot of length L start at line index P? On a lattice every second
% square of a slot is a crossing, so an even slot is exactly half crossed, and
% an odd one is over or under half depending on whether it starts on a live line.
slot_ok(Dead, Checking, MinLen, P, L) :-
    L >= MinLen,
    (   L mod 2 =:= 0 -> true
    ;   Checking == 'half-rounded-down' -> true
    ;   live(Dead, P) ).

% attempt(+SP, -Rows): one random descent; fails when it runs out of tries.
% A state is st(R, Tops, Rows, Across, Down, Blocks): the next row, the row of
% the last block above it in each column, the rows so far (last first), and the
% slots and blocks counted so far.
attempt(SP, Rows) :-
    SP = sp(N, Mid, _, _, lim(MinSlots, MaxSlots, MaxBlocks), _, _, _, _, _, _),
    length(Tops, N), maplist(=(-1), Tops),
    upper_rows(SP, st(0, Tops, [], 0, 0, 0), st(Mid, Tops1, Upper, A, D, B)),
    arg(3, SP, DR), row_tries(DR, T),
    between(1, T, _),
    random_row(SP, Mid, Middle),
    B1 is 2 * B + N - popcount(Middle),
    at_most(B1, MaxBlocks),
    close_columns(Tops1, 0, Mid, Middle, SP, Tops2, D, D1),
    maplist(mirror_row(N), Upper, Lower),
    Below is Mid + 1,
    lower_rows(Lower, Below, SP, Tops2, D1, D2),
    row_slots(Middle, AMid),
    Slots is 2 * A + AMid + D2,
    Slots >= MinSlots,
    at_most(Slots, MaxSlots),
    !,
    reverse(Upper, Top),
    append(Top, [Middle|Lower], Rows).

upper_rows(SP, st(Mid, Tops, Rows, A, D, B), Out) :-
    arg(2, SP, Mid), !,
    Out = st(Mid, Tops, Rows, A, D, B).
upper_rows(SP, st(R, Tops, Rows, A, D, B), Out) :-
    SP = sp(N, _, _, _, lim(_, MaxSlots, MaxBlocks), _, _, _, _, _, _),
    arg(3, SP, DR), row_tries(DR, T),
    between(1, T, _),
    random_row(SP, R, W),
    B1 is B + N - popcount(W),
    TwiceB is 2 * B1, at_most(TwiceB, MaxBlocks),
    close_columns(Tops, 0, R, W, SP, Tops1, D, D1),
    row_slots(W, AW),
    A1 is A + AW,
    % Every slot closed above the middle has a mirrored twin below it.
    Twice is 2 * (A1 + D1), at_most(Twice, MaxSlots),
    R1 is R + 1,
    upper_rows(SP, st(R1, Tops1, [W|Rows], A1, D1, B1), Out).

lower_rows([], N, SP, Tops, D0, D) :-
    close_columns(Tops, 0, N, 0, SP, _, D0, D).      % the bottom edge
lower_rows([W|Ws], R, SP, Tops, D0, D) :-
    close_columns(Tops, 0, R, W, SP, Tops1, D0, D1),
    R1 is R + 1,
    lower_rows(Ws, R1, SP, Tops1, D1, D).

at_most(_, inf) :- !.
at_most(X, Max) :- X =< Max.

% close_columns(+Tops, +C, +R, +W, +SP, -Tops1, +D0, -D): row R is W. Where W
% has a block, the run above it ends: fail unless it is a legal slot, and count
% it. A single white square is fine only in a dead column, where the row's slot
% covers it.
close_columns([], _, _, _, _, [], D, D).
close_columns([P|Ps], C, R, W, SP, [Q|Qs], D0, D) :-
    (   W /\ (1 << C) =\= 0
    ->  Q = P, D1 = D0
    ;   Q = R, L is R - P - 1,
        (   L =:= 0 -> D1 = D0
        ;   L =:= 1 -> arg(4, SP, DC), DC \== none, \+ live(DC, C), D1 = D0
        ;   arg(6, SP, ColOk), Start is P + 1,
            call(ColOk, Start, L),
            D1 is D0 + 1 )
    ),
    C1 is C + 1,
    close_columns(Ps, C1, R, W, SP, Qs, D1, D).

% The slots in a row: its runs of two or more white squares. (A dead row has none.)
row_slots(W, Count) :- Pairs is W /\ (W >> 1), Count is popcount(Pairs /\ \ (Pairs >> 1)).

mirror_row(N, W, V) :- mirror_row(N, W, 0, V).
mirror_row(0, _, V, V) :- !.
mirror_row(K, W, V0, V) :-
    V1 is (V0 << 1) \/ (W /\ 1), W1 is W >> 1, K1 is K - 1,
    mirror_row(K1, W1, V1, V).


% --- random rows -------------------------------------------------------------
% First the number of blocks is drawn (block_aim/7), then one arrangement with that many, all
% equally likely. For live rows this uses a table instead of a list of rows,
% because there are over a million rows at size 21 (DP-12):
%   Table = table(Row0, .., RowB), RowK = row(Opts0, .., OptsN)
%   OptsI = opts(Total, [Ways-End, ...])
% OptsI counts the ways to finish a row from column I, straight after a block
% or the edge, using exactly K more blocks. End is where the next white run
% stops: a block, or N for the edge. The run may be empty (End = I).

row_table(N, B, Ok, Table) :- build_table(0, B, N, N, Ok, side, [], Table).

% The middle row is its own mirror image, so only its left half is chosen, and
% K counts blocks there with a centre block as one. An End of `centre` is a run
% through the middle.
middle_table(N, B, Ok, Table) :-
    Mid is N // 2, Half is (B + 1) // 2,
    build_table(0, Half, N, Mid, Ok, middle, [], Table).

build_table(K, B, _, _, _, _, Built, Table) :-
    K > B, !,
    reverse(Built, Rows),
    compound_name_arguments(Table, table, Rows).
build_table(K, B, N, LastI, Ok, Kind, Built, Table) :-
    numlist(0, LastI, Is),
    ( Built = [Fewer|_] -> true ; Fewer = none ),
    maplist(table_opts(Kind, K, N, LastI, Ok, Fewer), Is, Opts),
    compound_name_arguments(Row, row, Opts),
    K1 is K + 1,
    build_table(K1, B, N, LastI, Ok, Kind, [Row|Built], Table).

table_opts(Kind, K, N, LastI, Ok, Fewer, I, opts(Total, Opts)) :-
    findall(Ways-End, table_opt(Kind, K, N, LastI, Ok, Fewer, I, Ways, End), Opts),
    aggregate_all(sum(W), member(W-_, Opts), Total).

table_opt(side, 0, N, _, Ok, _, I, 1, N) :-
    run_ok(Ok, I, N).
table_opt(side, K, N, _, Ok, Fewer, I, Ways, End) :-
    K > 0, Last is N - 1,
    between(I, Last, End), run_ok(Ok, I, End),
    ways_after(Fewer, End, Ways).
table_opt(middle, 0, N, _, Ok, _, I, 1, centre) :-
    L is N - 2 * I, call(Ok, I, L).
table_opt(middle, 1, _, Mid, Ok, _, I, 1, Mid) :-
    run_ok(Ok, I, Mid).
table_opt(middle, K, _, Mid, Ok, Fewer, I, Ways, End) :-
    K > 0, Last is Mid - 1,
    between(I, Last, End), run_ok(Ok, I, End),
    ways_after(Fewer, End, Ways).

ways_after(Fewer, End, Ways) :-
    A is End + 2,                       % column End+1, 1-based argument
    arg(A, Fewer, opts(Ways, _)), Ways > 0.

run_ok(_, I, I) :- !.
run_ok(Ok, I, End) :- L is End - I, call(Ok, I, L).

random_row(sp(N, Mid, DR, _, _, _, LiveRows, MidRows, DeadCols, DeadMidCols, Aim), R, W) :-
    Aim = aim(Live, MidLive, Dead, MidDead),
    (   live(DR, R)
    ->  (   R =:= Mid
        ->  draw_table_row(MidRows, MidLive, Runs), foldl(add_middle_run(N), Runs, 0, W)
        ;   draw_table_row(LiveRows, Live, Runs), foldl(add_run, Runs, 0, W) )
    ;   R =:= Mid
    ->  draw_count(MidDead, K), draw_some(K, DeadMidCols, White),
        foldl(add_mirrored_col(N), White, 0, W)
    ;   draw_count(Dead, K), draw_some(K, DeadCols, White),
        foldl(add_col, White, 0, W)
    ).

add_run(I-End, W0, W) :- W is W0 \/ ((1 << End) - (1 << I)).
add_middle_run(N, I-centre, W0, W) :- !, W is W0 \/ ((1 << (N - I)) - (1 << I)).
add_middle_run(N, I-End, W0, W) :-
    W is W0 \/ ((1 << End) - (1 << I)) \/ ((1 << (N - I)) - (1 << (N - End))).
add_col(C, W0, W) :- W is W0 \/ (1 << C).
add_mirrored_col(N, C, W0, W) :- W is W0 \/ (1 << C) \/ (1 << (N - 1 - C)).

% Runs is the row as [Start-End, ...]. A run that reaches the edge, the middle
% block, or the middle itself is the last one.
draw_table_row(Table, Weights, Runs) :-
    draw_count(Weights, K),
    K1 is K + 1,
    arg(K1, Table, Row), arg(1, Row, opts(Total, _)),
    Total > 0,                          % no such row: the caller tries again
    draw_runs(K1, 0, Table, Runs).

draw_count(Weights, K) :-
    sum_list(Weights, Total), draw_below(Total, X),
    nth_weight(Weights, X, 0, K).
nth_weight([W|Ws], X, K0, K) :-
    (   X < W -> K = K0
    ;   X1 is X - W, K1 is K0 + 1, nth_weight(Ws, X1, K1, K) ).

draw_runs(K, I, Table, [I-End|Runs]) :-
    arg(K, Table, Row),
    functor(Row, _, Width),
    A is I + 1, arg(A, Row, opts(Total, Opts)),
    draw_below(Total, X),
    pick_weighted(Opts, X, End),
    (   ( End == centre ; End =:= Width - 1 )
    ->  Runs = []
    ;   K1 is K - 1, I1 is End + 1,
        draw_runs(K1, I1, Table, Runs) ).

pick_weighted([Ways-End0|Opts], X, End) :-
    (   X < Ways -> End = End0
    ;   X1 is X - Ways, pick_weighted(Opts, X1, End) ).

draw_below(M, X) :- prng_draw(V), X is V mod M.

% Remove K random members of List.
draw_some(0, List, List) :- !.
draw_some(K, List, Rest) :-
    length(List, Len), draw_below(Len, X),
    nth0(X, List, _, List1),
    K1 is K - 1,
    draw_some(K1, List1, Rest).


% --- scoring -----------------------------------------------------------------
% scored(NegScore, Rows, Lengths, Features): standard order is best first.
% Features echoes each rubric term with its value and the points it gave.

score_grid(N, Terms, Rows, scored(Neg, Rows, Lengths, Features)) :-
    transpose_rows(N, Rows, Cols),
    line_slots(Rows, 0, Across),
    line_slots(Cols, 0, Down),
    append(Across, Down, Slots),
    findall(L, ( member(slot(_, Bits), Slots), L is popcount(Bits) ), Lengths0),
    msort(Lengths0, Lengths),
    maplist(score_term(grid(N, Rows, Across, Down, Lengths)), Terms, Points, Features),
    sum_list(Points, Score),
    Neg is -Score.

% The runs of two or more white squares in each line, as slot(Line, Bits).
line_slots([], _, []).
line_slots([W|Ws], I, Slots) :-
    line_runs(W, I, Slots, Slots1),
    I1 is I + 1,
    line_slots(Ws, I1, Slots1).

line_runs(0, _, Slots, Slots) :- !.
line_runs(W, I, Slots, Tail) :-
    Low is W /\ -W,
    Run is W /\ \ (W + Low),           % adding the low bit carries past the run
    Rest is W /\ \Run,
    ( Run =:= Low -> Slots = Slots1 ; Slots = [slot(I, Run)|Slots1] ),
    line_runs(Rest, I, Slots1, Tail).

score_term(Grid, term(Feature, Range, Shape, Weight, Echo), Points, Out) :-
    feature_value(Feature, Range, Grid, Value),
    shaped(Shape, Value, Amount),
    Points is Weight * Amount,
    put_dict(_{value:Value, points:Points}, Echo, Out).

shaped(plain, V, V).
shaped(target(T), V, A) :- A is abs(V - T).
shaped(above(T), V, A) :- A is max(0, V - T).

feature(slots).
feature(blocks).
feature(largestBlockGroup).
feature(distinctLengths).
feature(mostOfOneLength).
feature(weakLinks).

feature_value(slots, Lo-Hi, grid(_, _, _, _, Ls), V) :-
    aggregate_all(count, ( member(L, Ls), L >= Lo, L =< Hi ), V).
feature_value(blocks, _, grid(N, Rows, _, _, _), V) :-
    aggregate_all(sum(C), ( member(W, Rows), C is popcount(W) ), White),
    V is N * N - White.
feature_value(largestBlockGroup, _, grid(N, Rows, _, _, _), V) :-
    Full is (1 << N) - 1,
    findall(B, ( member(W, Rows), B is Full /\ \W ), BlockRows),
    row_bits(N, BlockRows, Blocks),
    largest_group(Blocks, N, 0, V).
feature_value(distinctLengths, _, grid(_, _, _, _, Ls), V) :-
    sort(Ls, Distinct), length(Distinct, V).
feature_value(mostOfOneLength, _, grid(_, _, _, _, Ls), V) :-
    sort(Ls, Distinct),
    aggregate_all(max(C), ( member(L, Distinct),
                            aggregate_all(count, member(L, Ls), C) ), V).
feature_value(weakLinks, _, grid(_, _, Across, Down, _), V) :-
    crossings(Across, Down, Adj, Count),
    All is (1 << Count) - 1,
    Last is Count - 1,
    aggregate_all(count,
                  ( between(0, Last, I),
                    Rest is All /\ \ (1 << I), Rest =\= 0,
                    Start is Rest /\ -Rest,
                    spread(Start, Rest, Adj, Reached),
                    Reached =\= Rest ),
                  V).

% The white squares as one integer, rows N+1 bits apart so that a shift by one
% cannot run on from the end of a row into the next.
row_bits(N, Rows, Bits) :- row_bits(Rows, N, 0, 0, Bits).
row_bits([], _, _, Bits, Bits).
row_bits([W|Ws], N, Shift, B0, Bits) :-
    B1 is B0 \/ (W << Shift),
    Shift1 is Shift + N + 1,
    row_bits(Ws, N, Shift1, B1, Bits).

largest_group(0, _, Max, Max) :- !.
largest_group(Blocks, N, Max0, Max) :-
    Start is Blocks /\ -Blocks,
    flood(Start, Blocks, N, Group),
    Max1 is max(Max0, popcount(Group)),
    Rest is Blocks /\ \Group,
    largest_group(Rest, N, Max1, Max).

% Everything joined edge to edge to S inside Blocks.
flood(S, Blocks, N, Group) :-
    St is N + 1,
    S1 is (S \/ (S << 1) \/ (S >> 1) \/ (S << St) \/ (S >> St)) /\ Blocks,
    ( S1 =:= S -> Group = S ; flood(S1, Blocks, N, Group) ).

% Adj = adj(Mask0, ...): slot I (across slots first) crosses the slots whose
% bits are set in MaskI.
crossings(Across, Down, Adj, Count) :-
    length(Across, NA), length(Down, ND),
    Count is NA + ND,
    maplist(crossing_mask(Down, NA), Across, AMs),
    maplist(crossing_mask(Across, 0), Down, DMs),
    append(AMs, DMs, Ms),
    compound_name_arguments(Adj, adj, Ms).

% Slot (I, Bits) crosses slot (J, Bits2) of the other direction iff each covers
% the other's line.
crossing_mask(Others, FirstIndex, Slot, Mask) :-
    crossing_mask(Others, FirstIndex, Slot, 0, Mask).
crossing_mask([], _, _, Mask, Mask).
crossing_mask([slot(J, Bits2)|Os], K, Slot, M0, Mask) :-
    Slot = slot(I, Bits),
    (   (Bits >> J) /\ 1 =:= 1, (Bits2 >> I) /\ 1 =:= 1
    ->  M1 is M0 \/ (1 << K)
    ;   M1 = M0 ),
    K1 is K + 1,
    crossing_mask(Os, K1, Slot, M1, Mask).

% Everything reachable from Start inside Allowed.
spread(Start, Allowed, Adj, Reached) :- spread(Start, Start, Allowed, Adj, Reached).
spread(0, Seen, _, _, Seen) :- !.
spread(Frontier, Seen, Allowed, Adj, Reached) :-
    I is lsb(Frontier), A is I + 1, arg(A, Adj, M),
    New is M /\ Allowed /\ \Seen,
    Seen1 is Seen \/ New,
    Frontier1 is (Frontier /\ \ (1 << I)) \/ New,
    spread(Frontier1, Seen1, Allowed, Adj, Reached).


% --- choosing a varied set ---------------------------------------------------
% Best first, taking a grid only if it is far enough from every one already
% taken. Greedy, so the top-scoring grid is always in the set.

choose_varied(Ranked, K, N, Checking, Variety, Chosen) :-
    choose_varied(Ranked, K, N, Checking, Variety, [], Chosen).

choose_varied([], _, _, _, _, _, []) :- !.
choose_varied(_, 0, _, _, _, _, []) :- !.
choose_varied([S|Ss], K, N, Checking, V, Taken, Chosen) :-
    S = scored(_, Rows, Lengths, _),
    V = variety(MinDiff, MaxSame),
    (   maplist(far_enough(MinDiff, Rows), Taken),
        aggregate_all(count, member(taken(_, _, Lengths), Taken), Same),
        at_most_others(Same, MaxSame),
        legal(Checking, N, Rows)
    ->  transpose_rows(N, Rows, Cols),
        Chosen = [S|Chosen1], K1 is K - 1,
        choose_varied(Ss, K1, N, Checking, V, [taken(Rows, Cols, Lengths)|Taken], Chosen1)
    ;   choose_varied(Ss, K, N, Checking, V, Taken, Chosen)
    ).

at_most_others(_, inf) :- !.
at_most_others(Same, Max) :- Same < Max.

far_enough(MinDiff, Rows, taken(Rows1, Cols1, _)) :-
    cell_difference(Rows, Rows1, D1), D1 >= MinDiff,
    cell_difference(Rows, Cols1, D2), D2 >= MinDiff.

cell_difference(As, Bs, D) :- cell_difference(As, Bs, 0, D).
cell_difference([], [], D, D).
cell_difference([A|As], [B|Bs], D0, D) :-
    D1 is D0 + popcount(A xor B),
    cell_difference(As, Bs, D1, D).


% --- error messages ----------------------------------------------------------
:- multifile prolog:error_message//1.
prolog:error_message(gridgen_not_json(File)) -->
    [ 'grids: ~w is not valid JSON'-[File] ].
prolog:error_message(gridgen_rubric(rubric, Problem)) --> !,
    [ 'grids: rubric problem: ~w'-[Problem] ].
prolog:error_message(gridgen_rubric(Where, Problem)) -->
    [ 'grids: rubric problem at ~w: ~w'-[Where, Problem] ].
