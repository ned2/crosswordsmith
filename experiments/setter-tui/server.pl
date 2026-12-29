% server.pl - SPIKE: the engine as a long-lived process speaking JSON lines.
%
%   swipl server.pl -- <dictionary file> [<worker threads>]
%
% One request per line on stdin; one event per line on stdout, tagged with the
% request's id. Every request but `cancel` gets one final event, `done` or `error`.
% A cancelled job that is still queued says so only when a worker reaches it.
%
%   {"id":1, "op":"search", "size":15, "words":["ADA",...], "want":18, "seconds":6,
%    "seed":1, "shown":[mask,...]}
%      -> {"id":1,"event":"grids","found":N,"grids":[{"score":..,"touching":..,
%          "mask":[..],"placed":[{dir,row,col,text}],"fill":[{dir,row,col,text}]},..]}
%         The whole set, best first, sent again whenever it changes, at most once a
%         second. None is close to a mask in "shown".
%      -> {"id":1,"event":"done","outcome":"ok"|"cancelled","found":N}
%   {"id":2, "op":"fill", "mask":[..], "words":[{dir,row,col,text}],
%    "letters":[{row,col,letter}], "ban":["AAA"], "seed":7}
%      -> {"id":2,"event":"done","outcome":"filled"|"infeasible"|"not_proven"
%          |"cancelled","fill":[..]}
%   {"id":3, "op":"cancel", "job":2}
%   {"id":4, "op":"stats"}
%
% The main thread only reads. A search is run by its own thread: every worker, with
% its own copy of the dictionary, builds grids from its own seed until the time is
% up, and the job's thread keeps choosing the best of them all. Cancelling signals
% the workers. A worker answers every task it takes exactly once, so a
% job is over only when none of its work is still running.

% The seed is a process-wide fact in core.pl. Fills run side by side here, so
% make it per-thread, before core.pl is loaded.
:- thread_local crosswordsmith_core:search_seed/1, crosswordsmith_core:prng_state/1.

:- prolog_load_context(directory, D), atom_concat(D, '/../../load.pl', L), consult(L).
:- use_module(library(json)).
:- use_module(library(main)).
:- use_module(library(prolog_autoload)).
:- use_module(library(lists)).
:- use_module(library(apply)).
:- use_module(library(thread)).
:- use_module(library(yall)).
:- use_module(library(readutil)).
:- use_module(joint).
:- use_module(match, [dict_masks/2]).
:- use_module(warm).

:- dynamic cancelled/1, workers/1, rubric_file/2.
:- thread_local current_job/1.

fill_budget(100_000_000_000).   % a fill the user asked for runs until cancelled
between_shows(1.0).             % seconds
:- prolog_load_context(directory, D),
   forall(member(N, [13, 15]),
          ( format(atom(F), '~w/../../rubrics/cryptic-~w.json', [D, N]), assertz(rubric_file(N, F)) )).

:- initialization(main, main).

% Every library is loaded before the workers start. Otherwise the first search loads them
% as it needs them, and a cancel that lands meanwhile leaves one half loaded and every
% later search broken.
main(Argv) :-
    autoload_all([verbose(false)]), set_prolog_flag(autoload, false),
    ( Argv = [Dict, NA] -> atom_number(NA, N) ; Argv = [Dict], N = 4 ),
    set_stream(user_input, encoding(utf8)),
    set_stream(user_output, encoding(utf8)),
    assertz(workers(N)),
    warm_dict(Dict, _),                         % write the cache once, first
    message_queue_create(_, [alias(tasks)]),
    message_queue_create(Ready),
    forall(between(1, N, _), thread_create(worker(Dict, Ready), _, [detached(true)])),
    forall(between(1, N, _), thread_get_message(Ready, ready)),
    say(_{id: 0, event: ready}),
    read_requests,
    halt(0).

read_requests :-
    read_line_to_string(user_input, Line),
    (   Line == end_of_file -> true
    ;   catch(( request(Line) -> true ; throw(bad_request) ), E, bad_request(Line, E)),
        read_requests ).

request(Line) :-
    atom_json_dict(Line, Req, []),
    atom_string(Op, Req.op),
    handle(Op, Req).

bad_request(Line, E) :-
    ( catch(atom_json_dict(Line, R, []), _, fail), is_dict(R), get_dict(id, R, Id) -> true ; Id = null ),
    message_to_codes_string(E, Text),
    say(_{id: Id, event: error, message: Text}).

message_to_codes_string(E, Text) :- format(string(Text), '~p', [E]).

handle(cancel, Req) :- !,
    Job = Req.job,
    assertz(cancelled(Job)),
    forall(( thread_property(T, status(running)), T \== main ),
           catch(thread_signal(T, stop_if_on(Job)), _, true)).
handle(stats, Req) :- !,
    statistics(stack, Stack), statistics(process_cputime, Cpu),
    say(_{id: Req.id, event: done, stack: Stack, cpu: Cpu}).
handle(search, Req) :- !,                             % read all of it here: a missing key must fail now
    Id = Req.id, Size = Req.size, Want = Req.want, Secs = Req.seconds, Seed = Req.seed,
    ( rubric_file(Size, File) -> true ; throw(no_grids_of_size(Size)) ),
    integer(Want), Want > 0, number(Secs), Secs > 0, integer(Seed),
    maplist(clean_word(Size), Req.words, Words0), list_to_set(Words0, Words),
    maplist(mask_of(Size), Req.shown, Shown),
    joint:read_rubric(File, Rubric),
    thread_create(search_job(Id, search(Size, File, Rubric, Words, Want, Secs, Seed, Shown)), _, [detached(true)]).
handle(fill, Req) :- !,
    maplist(string_chars, Req.mask, _),
    maplist(word_lock, Req.words, L1),
    maplist(letter_lock, Req.letters, L2),
    append(L1, L2, Locks),
    maplist([S, A]>>atom_string(A, S), Req.ban, Ban),
    Id = Req.id, Mask = Req.mask, Seed = Req.seed, integer(Seed),
    thread_create(fill_job(Id, fill(Mask, Locks, Ban, Seed)), _, [detached(true)]).
handle(Op, _) :- throw(unknown_op(Op)).

mask_of(N, Mask, Mask) :- length(Mask, N), maplist(row_of(N), Mask).
row_of(N, Row) :-
    string(Row), string_length(Row, N), string_chars(Row, Cs),
    forall(member(C, Cs), memberchk(C, ['.', '#'])).

clean_word(Size, S, A) :-
    string_codes(S, Cs), length(Cs, L),
    (   L >= 3, L =< Size, forall(member(C, Cs), between(0'A, 0'Z, C))
    ->  atom_codes(A, Cs)
    ;   throw(bad_word(S)) ).

word_lock(W, word(Dir, W.row, W.col, Text)) :- atom_string(Dir, W.dir), capitals(W.text, Text).
letter_lock(X, letter(X.row, X.col, Ch)) :- capitals(X.letter, Ch), atom_length(Ch, 1).
capitals(S, A) :-
    string_codes(S, Cs),
    ( forall(member(C, Cs), between(0'A, 0'Z, C)) -> atom_codes(A, Cs) ; throw(not_capitals(S)) ).

say(Dict) :-
    with_mutex(stdout, ( json_write_dict(user_output, Dict, [width(0)]),
                         nl(user_output), flush_output(user_output) )).

% --- workers -----------------------------------------------------------------

worker(DictFile, Ready) :-
    warm_dict(DictFile, Dict),
    dict_masks(Dict, DM),
    findall(N-T, ( rubric_file(N, _), joint_tables(N, [], T) ), Tables),
    thread_send_message(Ready, ready),
    worker_loop(engine(Dict, DM, Tables)).

worker_loop(Engine) :-
    repeat,
    thread_get_message(tasks, task(Job, Reply, Tag, Task)),
    run_task(Job, Task, Engine, Answer),
    thread_send_message(Reply, answer(Tag, Answer)),
    trim_stacks,
    fail.

% A signal that arrives when this thread is no longer on that job does nothing.
stop_if_on(Job) :- ( current_job(Job) -> throw(stopped(Job)) ; true ).

run_task(Job, Task, Engine, Answer) :-
    catch(setup_call_cleanup(
              assertz(current_job(Job)),
              ( cancelled(Job) -> Answer0 = stopped
              ; once(do(Task, Engine, Answer0)) ),
              retractall(current_job(_))),
          E, ( E = stopped(_) -> Answer0 = stopped ; Answer0 = failed(E) )),
    !,
    Answer = Answer0.
run_task(_, Task, _, failed(no_answer(Task))).

do(search(Size, File, Words, Until, Seed, To), engine(Dict, DM, Tables), finished) :-
    memberchk(Size-Tabs, Tables),
    joint_search(Dict, DM, Tabs, Words,
                 [until(Until), seed(Seed), rubric(File), want(0), on_found(thread_send_message(To))], _, _).
do(fill(Mask, Locks, Ban, Seed), engine(Dict, _, _), filled(Outcome, Fill)) :-
    fill_budget(B),
    warm_fill(Dict, Mask, Locks, [budget(B), seed(Seed), ban(Ban)], Outcome, Fill).

% ask(+Job, +Tasks, -Answers): run the tasks on the workers, answers in order.
ask(Job, Tasks, Answers) :-
    setup_call_cleanup(
        message_queue_create(Q),
        ( forall(nth1(I, Tasks, T), thread_send_message(tasks, task(Job, Q, I, T))),
          length(Tasks, N), length(Answers, N),
          forall_answers(N, Q, Answers) ),
        message_queue_destroy(Q)).
forall_answers(0, _, _) :- !.
forall_answers(N, Q, Answers) :-
    thread_get_message(Q, answer(I, A)),
    nth1(I, Answers, A),
    N1 is N - 1, forall_answers(N1, Q, Answers).

% --- jobs --------------------------------------------------------------------

job(Id, Goal) :-
    catch(( once(Goal) -> true ; throw(job_failed) ), E,
          (   E == stopped -> say(_{id: Id, event: done, outcome: cancelled})
          ;   message_to_codes_string(E, Text), say(_{id: Id, event: error, message: Text}) )),
    retractall(cancelled(Id)).

check(Answers) :-
    ( memberchk(stopped, Answers) -> throw(stopped) ; true ),
    ( member(failed(E), Answers) -> throw(E) ; true ).

fill_job(Id, Task) :- job(Id, fill_run(Id, Task)).
fill_run(Id, Task) :-
    ask(Id, [Task], As), check(As),
    As = [filled(Outcome, Fill)],
    ( Outcome = bad_lock(L) -> throw(bad_lock(L)) ; true ),
    maplist(word_json, Fill, Out),
    say(_{id: Id, event: done, outcome: Outcome, fill: Out}).

search_job(Id, Search) :- job(Id, search_run(Id, Search)).
search_run(Id, Search) :-
    Search = search(Size, File, _, Words, _, Secs, Seed, _),
    get_time(T0), Until is T0 + Secs, workers(K),
    setup_call_cleanup(
        message_queue_create(Q),
        ( forall(between(1, K, I),
                 ( S is Seed*K + I,
                   thread_send_message(tasks, task(Id, Q, I, search(Size, File, Words, Until, S, Q))) )),
          collect(K, Q, Id, Search, T0, no, [], Found, [], Answers, [], Shown) ),
        message_queue_destroy(Q)),
    check(Answers),                                   % stopped: what was shown last stays
    show(Id, Search, Found, Shown, _),
    length(Found, N),
    say(_{id: Id, event: done, outcome: ok, found: N}).

% Until every worker has answered: gather what they find, and show the best of it
% when there is something New and the last time was long enough ago (Next).
collect(0, _, _, _, _, _, Found, Found, As, As, Shown, Shown) :- !.
collect(K, Q, Id, Search, Next, New, Found0, Found, As0, As, Shown0, Shown) :-
    (   ( New == no -> thread_get_message(Q, M) ; thread_get_message(Q, M, [deadline(Next)]) )
    ->  (   M = answer(_, A)
        ->  K1 is K - 1, collect(K1, Q, Id, Search, Next, New, Found0, Found, [A|As0], As, Shown0, Shown)
        ;   collect(K, Q, Id, Search, Next, yes, [M|Found0], Found, As0, As, Shown0, Shown) )
    ;   show(Id, Search, Found0, Shown0, Shown1),
        get_time(Now), between_shows(Gap), Next1 is Now + Gap,
        collect(K, Q, Id, Search, Next1, no, Found0, Found, As0, As, Shown1, Shown) ).

show(Id, search(_, _, Rubric, Words, Want, _, _, Before), Found, Shown0, Grids) :-
    choose_grids(Rubric, Found, Want, Before, N, Grids),
    (   Grids == Shown0 -> true
    ;   maplist(grid_json(Words), Grids, Out),
        say(_{id: Id, event: grids, found: N, grids: Out}) ).

grid_json(Words, grid(_, Touching, Score, Mask, Fill), Json) :-
    findall(W, ( member(W, Fill), W = word(_, _, _, T), memberchk(T, Words) ), Placed0),
    maplist(word_json, Placed0, Placed), maplist(word_json, Fill, Out),
    Json = _{score: Score, touching: Touching, mask: Mask, placed: Placed, fill: Out}.

word_json(word(Dir, R, C, T), _{dir: Dir, row: R, col: C, text: T}).
