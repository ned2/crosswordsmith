% masks.m - sets of words as bit masks, as Mercury arrays of uint64.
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
:- import_module int, uint64.
:- type bits == array(uint64).
from_words(A) = A.

support(SLetters, S, TLetters, T, Supp) :-
    array.init(array.size(T), 0u64, Supp0),
    support_loop(0, SLetters, S, TLetters, Supp0, Supp).

:- pred support_loop(int::in, array(bits)::in, bits::in, array(bits)::in, bits::array_di, bits::array_uo) is det.
support_loop(L, SLetters, SBits, TLetters, !Supp) :-
    ( if L < 26 then
        ( if meets(array.size(SBits) - 1, SBits, array.lookup(SLetters, L)) then
            or_into(array.size(!.Supp) - 1, array.lookup(TLetters, L), !Supp)
        else true ),
        support_loop(L + 1, SLetters, SBits, TLetters, !Supp)
    else true ).

:- pred meets(int::in, bits::in, bits::in) is semidet.
meets(I, A, B) :-
    I >= 0,
    array.unsafe_lookup(A, I, X), array.unsafe_lookup(B, I, Y),
    ( if X /\ Y = 0u64 then meets(I - 1, A, B) else true ).

:- pred or_into(int::in, bits::in, bits::array_di, bits::array_uo) is det.
or_into(I, A, !B) :-
    ( if I >= 0 then
        array.unsafe_lookup(A, I, X), array.unsafe_lookup(!.B, I, Y),
        array.unsafe_set(I, X \/ Y, !B),
        or_into(I - 1, A, !B)
    else true ).

restrict(A, B, Count, C) :-
    array.init(array.size(A), 0u64, C0),
    restrict_loop(array.size(A) - 1, A, B, 0, Count, C0, C).

:- pred restrict_loop(int::in, bits::in, bits::in, int::in, int::out, bits::array_di, bits::array_uo) is det.
restrict_loop(I, A, B, !Count, !C) :-
    ( if I >= 0 then
        array.unsafe_lookup(A, I, X), array.unsafe_lookup(B, I, Y),
        Z = X /\ Y,
        array.unsafe_set(I, Z, !C),
        !:Count = !.Count + popcount(Z),
        restrict_loop(I - 1, A, B, !Count, !C)
    else true ).

    % uint64.num_ones is a loop over the bits.
:- func popcount(uint64) = int.
:- pragma foreign_proc("C", popcount(X::in) = (N::out),
    [promise_pure, will_not_call_mercury, thread_safe], "N = __builtin_popcountll(X);").
:- func ctz(uint64) = int.
:- pragma foreign_proc("C", ctz(X::in) = (N::out),
    [promise_pure, will_not_call_mercury, thread_safe], "N = __builtin_ctzll(X);").

next_bit(Bits, From, Bit) :-
    I = From >> 6,
    I < array.size(Bits),
    array.lookup(Bits, I, X),
    Y = X /\ (0xFFFFFFFFFFFFFFFF_u64 << (From /\ 63)),
    ( if Y = 0u64 then next_bit(Bits, (I + 1) << 6, Bit) else Bit = (I << 6) + ctz(Y) ).

