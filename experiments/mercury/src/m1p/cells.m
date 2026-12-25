% cells.m - persistent: a balanced-tree array (bt_array).
:- module cells.
:- interface.
:- type store(T).
:- func new(int, T) = store(T).                 % indexes 1..Size
:- func get(store(T), int) = T.
    % fork/2 then any number of put/4: an update that leaves the old store intact
    % (for the trailed version: intact again once the search backtracks).
:- pred fork(store(T)::in, store(T)::out) is det.
:- pred put(int::in, T::in, store(T)::in, store(T)::out) is det.
:- implementation.

:- import_module bt_array.
:- type store(T) == bt_array(T).
new(N, X) = bt_array.init(0, N, X).   % a lower bound of 1 hits a bug in actual_position
get(S, I) = bt_array.lookup(S, I).
fork(S, S).
put(I, X, S, bt_array.set(S, I, X)).
