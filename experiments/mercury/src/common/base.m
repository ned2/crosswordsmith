% base.m - what every Mercury version shares: words, the memo of crossings, the
% random generator, the node counter and the path digest.
%
% The node counter and the generator must survive backtracking, as nb_setarg/3 and
% the dynamic facts do in Prolog. They are untrailed mutables; the default (trailed)
% would be silently undone in a .tr grade.
:- module base.
:- interface.
:- import_module pairs.
:- import_module char, io, list, uint64.

:- type dir ---> across ; down.
:- type entry ---> entry(e_id :: int, e_letters :: list(char), e_len :: int).
:- type triple ---> t(int, int, dir).           % word ID, start cell on the grid, direction
:- type problem ---> problem(p_words :: list(entry), p_memo :: memo).
:- type max_nodes ---> nodes(int) ; unlimited.

:- pred new_problem(list(list(char))::in, problem::out, io::di, io::uo) is det.

:- pred shares_letter(list(char)::in, list(char)::in) is semidet.

    % Nodes.
:- impure pred reset_nodes is det.
:- semipure pred get_nodes(int::out) is det.
:- impure pred add_node is det.

    % splitmix64, as core.pl.
:- pred seed(uint64::in, io::di, io::uo) is det.
:- pred prng_state(uint64::out, io::di, io::uo) is det.
:- impure func draw = uint64.
:- impure pred set_state(uint64::in) is det.
:- impure pred seeded_permutation(list(T)::in, list(T)::out) is det.

    % Digest (check builds only).
:- pred digest_reset(io::di, io::uo) is det.
:- pred digest(uint64::out, int::out, io::di, io::uo) is det.
    % For the C version, which hashes for itself.
:- pred set_digest(uint64::in, int::in, io::di, io::uo) is det.
:- pred hash(int::in, io::di, io::uo) is det.
:- pred hash_node(list(int)::in, list(int)::in, io::di, io::uo) is det.
:- pred hash_place(int::in, int::in, dir::in, io::di, io::uo) is det.
:- pred hash_layout(list(triple)::in, io::di, io::uo) is det.

:- func dirbit(dir) = int.

    % The scoring weights and the per-word target in arrange.pl.
:- func word_reward(int, int) = int.            % length, checked cells

:- implementation.
:- import_module int, require.

new_problem(Words, problem(Entries, new_memo(list.length(Words))), !IO) :-
    list.map_foldl((pred(Ls::in, entry(I, Ls, list.length(Ls))::out, I::in, I+1::out) is det),
        Words, Entries, 1, _).

shares_letter([L | Ls], Others) :-
    ( if list.member(L, Others) then true else shares_letter(Ls, Others) ).

%---------------------------------------------------------------------------%

:- mutable(node_count, int, 0, ground, [untrailed]).
reset_nodes :- impure set_node_count(0).
get_nodes(N) :- semipure get_node_count(N).
add_node :- semipure get_node_count(N), impure set_node_count(N + 1).

:- mutable(prng, uint64, 0u64, ground, [untrailed, attach_to_io_state]).
seed(S, !IO) :- set_prng(S, !IO).
prng_state(S, !IO) :- get_prng(S, !IO).

set_state(S) :- impure set_prng(S).
draw = V :-
    semipure get_prng(S0),
    S1 = S0 + 0x9E3779B97F4A7C15_u64,
    impure set_prng(S1),
    Z1 = (S1 `xor` (S1 >> 30)) * 0xBF58476D1CE4E5B9_u64,
    Z2 = (Z1 `xor` (Z1 >> 27)) * 0x94D049BB133111EB_u64,
    V = Z2 `xor` (Z2 >> 31).

    % Same draws and same picks as core.pl. Prolog finds the survivor with a
    % Fenwick tree; the lists here are at most 80 long, so walk instead.
seeded_permutation(List, Perm) :- impure permute(list.length(List), List, Perm).

:- impure pred permute(int::in, list(T)::in, list(T)::out) is det.
permute(_, [], []).
permute(N, Items @ [_ | _], [X | Perm]) :-
    impure V = draw,
    Rank = uint64.cast_to_int(V mod uint64.cast_from_int(N)),
    take_nth(Rank, Items, X, Rest),
    impure permute(N - 1, Rest, Perm).

:- pred take_nth(int::in, list(T)::in, T::out, list(T)::out) is det.
take_nth(_, [], _, _) :- unexpected($pred, "rank out of range").
take_nth(N, [X | Xs], Y, Rest) :-
    ( if N = 0 then Y = X, Rest = Xs else take_nth(N - 1, Xs, Y, Rest0), Rest = [X | Rest0] ).

%---------------------------------------------------------------------------%

:- mutable(digest_state, uint64, 0u64, ground, [untrailed, attach_to_io_state]).
:- mutable(plain_nodes, int, 0, ground, [untrailed, attach_to_io_state]).

digest_reset(!IO) :- set_digest_state(0xCBF29CE484222325_u64, !IO), set_plain_nodes(0, !IO).
digest(D, P, !IO) :- get_digest_state(D, !IO), get_plain_nodes(P, !IO).
set_digest(D, P, !IO) :- set_digest_state(D, !IO), set_plain_nodes(P, !IO).
hash(V, !IO) :-
    get_digest_state(D, !IO),
    set_digest_state((D `xor` uint64.cast_from_int(V)) * 0x100000001B3_u64, !IO).
hash_node(Ones, Twos, !IO) :-
    get_plain_nodes(P, !IO), set_plain_nodes(P + 1, !IO),
    hash(1000001, !IO), list.foldl(hash, Ones, !IO),
    hash(1000002, !IO), list.foldl(hash, Twos, !IO).
hash_place(ID, Start, Dir, !IO) :- hash(Start * 2 + dirbit(Dir), !IO), hash(ID, !IO).
hash_layout(Ts, !IO) :-
    hash(1000003, !IO),
    list.foldl((pred(t(ID, S, D)::in, IO0::di, IO::uo) is det :-
        hash(ID, IO0, IO1), hash(S * 2 + dirbit(D), IO1, IO)), Ts, !IO).

dirbit(across) = 0.
dirbit(down) = 1.

word_reward(Len, Checked) = 5 * int.min(Checked, (Len + 1) // 2) + Checked.
