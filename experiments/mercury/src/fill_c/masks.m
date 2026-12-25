% masks.m - sets of words as bit masks, in C, allocated as memory the garbage collector need not scan.
:- module masks.
:- interface.
:- import_module array.
:- type bits.
:- func from_words(array(uint64)) = bits.
    % The common words of two masks, with their number.
:- pred restrict(bits::in, bits::in, int::out, bits::out) is det.
    % support(SLetters, S, TLetters, T, Supp): the words of T's length whose letter
    % in the shared cell is one S still allows. T only gives the size.
:- pred support(array(bits)::in, bits::in, array(bits)::in, bits::in, bits::out) is det.
    % The first member at or after a position.
:- pred next_bit(bits::in, int::in, int::out) is semidet.
:- implementation.
:- import_module int.
:- pragma foreign_decl("C", "
typedef struct { MR_Integer n; uint64_t w[1]; } Mask;
extern Mask *mask_new(MR_Integer n);
").
:- pragma foreign_type("C", bits, "Mask *").
:- pragma foreign_code("C", "
Mask *mask_new(MR_Integer n) {
    MR_Word p;
    MR_incr_hp_atomic_msg(p, 1 + (n ? n : 1), MR_ALLOC_ID, 0);
    Mask *m = (Mask *) p; m->n = n; return m;
}").
:- pragma foreign_proc("C", from_words(A::in) = (M::out), [promise_pure, will_not_call_mercury, thread_safe], "
    M = mask_new(A->size);
    for (MR_Integer i = 0; i < A->size; i++) M->w[i] = (uint64_t) A->elements[i];
").
:- pragma foreign_proc("C", restrict(A::in, B::in, N::out, C::out), [promise_pure, will_not_call_mercury, thread_safe], "
    C = mask_new(A->n); N = 0;
    for (MR_Integer i = 0; i < A->n; i++) N += __builtin_popcountll(C->w[i] = A->w[i] & B->w[i]);
").
:- pragma foreign_proc("C", support(SL::in, S::in, TL::in, T::in, Supp::out), [promise_pure, will_not_call_mercury, thread_safe], "
    Supp = mask_new(T->n);
    for (MR_Integer i = 0; i < T->n; i++) Supp->w[i] = 0;
    for (int l = 0; l < 26; l++) {
        const Mask *sl = (const Mask *) SL->elements[l], *tl = (const Mask *) TL->elements[l];
        for (MR_Integer i = 0; i < S->n; i++) if (S->w[i] & sl->w[i]) {
            for (MR_Integer j = 0; j < T->n; j++) Supp->w[j] |= tl->w[j];
            break;
        }
    }
").
:- pragma foreign_proc("C", next_bit(M::in, From::in, Bit::out), [promise_pure, will_not_call_mercury, thread_safe], "
    MR_Integer i = From >> 6; SUCCESS_INDICATOR = MR_FALSE; Bit = 0;
    if (i < M->n) {
        uint64_t x = M->w[i] & (~(uint64_t) 0 << (From & 63));
        while (x == 0 && ++i < M->n) x = M->w[i];
        if (x) { Bit = (i << 6) + __builtin_ctzll(x); SUCCESS_INDICATOR = MR_TRUE; }
    }
").
