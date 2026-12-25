% cells.m - one array updated in place; the trail restores it on backtracking.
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

:- import_module array, int.
:- type store(T) ---> store(array(T)).
    % put/4 updates in place although its modes say in/out: Mercury's unique modes
    % cannot follow an array through nondeterministic code inside a record. Safe
    % here because the old value is never read after a put, except as described above.
new(N, X) = store(A) :- array.init(N + 1, X, A0), A = copy_of(A0).
get(store(A), I) = array.lookup(A, I).
:- pragma inline(func(get/2)).
:- pragma foreign_decl("C", "#include ""mercury_library_types.h""").
:- func copy_of(array(T)) = array(T).
:- pragma foreign_proc("C", copy_of(A::in) = (B::out),
    [promise_pure, will_not_call_mercury, thread_safe, will_not_modify_trail],
"
    MR_ArrayType *a = (MR_ArrayType *) A, *b;
    MR_Word w;
    MR_incr_hp_msg(w, a->size + 1, MR_ALLOC_ID, NULL);
    b = (MR_ArrayType *) w;
    MR_memcpy(b, a, (a->size + 1) * sizeof(MR_Word));
    B = b;
").
:- pred update(int::in, T::in, array(T)::in, array(T)::out) is det.
:- pragma require_feature_set([trailing]).
fork(S, S).
put(I, X, store(A), store(B)) :- update(I, X, A, B).
    % As tr_array.set in extras/trailed_update.
:- pragma foreign_proc("C", update(I::in, X::in, A::in, B::out),
    [promise_pure, will_not_call_mercury],
"
    MR_ArrayType *a = (MR_ArrayType *) A;
    if ((MR_Unsigned) I >= (MR_Unsigned) a->size) MR_fatal_error(""store.put"");
    MR_trail_current_value(&a->elements[I]);
    a->elements[I] = X;
    B = A;
").
