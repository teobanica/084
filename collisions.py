"""Small exact rank collisions. Run python3 collisions.py with assertions enabled.

A projection is stored as a Counter of (block size, rank) pairs. The
script checks the power sums used in the proof. The first distinguishing
degrees printed below are the predictions of the diagram arguments.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial


def dimension(A):
    return sum(c*d*d for (d, l), c in A.items())


def size(A):
    return sum(c*d*l for (d, l), c in A.items())


def flip(A):
    return Counter({(d, d-l): c for (d, l), c in A.items()})


def z(A, g, j):
    return sum(c*F(d)**(2-2*g)*F(2*l-d, d)**j for (d, l), c in A.items())


def rank_collision(d, a, m):
    # Integer-valued binomial moments span the low powers.
    seen = {}
    for ranks in combinations_with_replacement(range(d+1), a):
        key = tuple(sum(comb(l, j) for l in ranks) for j in range(1, m))
        if key in seen and sum(l**m for l in ranks) != sum(l**m for l in seen[key]):
            return seen[key], ranks
        seen[key] = ranks
    raise AssertionError("Increase d or a")


def padded(d, m, ranks1, ranks2):
    A, B = [Counter((d, l) for l in ranks) for ranks in (ranks1, ranks2)]
    N = dimension(A)
    assert dimension(B) == N and size(A) == size(B) and A != B
    # After this choice, adding any positive number of rank-zero
    # scalar blocks makes the common normalized trace strictly below 1/2.
    if 2*size(A) > N:
        A, B = flip(A), flip(B)
    assert 2*size(A) <= N
    for j in range(m+1):
        gap = sum(l**j * (A[d, l] - B[d, l]) for l in range(d+1))
        assert (gap != 0) == (j == m)
        for g in range(3):
            assert (z(A, g, j) != z(B, g, j)) == (j == m)
    # The padding contributes the identical summand t*(-1)^j in every
    # genus. Check the first 32 dimensions explicitly in addition.
    for t in range(1, 33):
        a, b = [U + Counter({(1, 0): t}) for U in (A, B)]
        assert dimension(a) == dimension(b) == N+t
        assert 2*size(a) == 2*size(b) < N+t
        assert a != b and a != flip(b)
        for j in range(m+1):
            assert z(a, 0, j)-z(b, 0, j) == z(A, 0, j)-z(B, 0, j)
    print(f"d={d}, a={sum(A.values())}, m={m}, all N >= {N+1}, degree {2*m}")


def signed_collision(J, m):
    # The test alphabet is a subset of the integer l1 ball of radius J.
    # binom(i+(j-1)/2,j) is odd as a polynomial of i for odd j.
    seen = {}
    for u in product((-1, 0, 1), repeat=J):
        key = tuple(sum(a*comb(i+j//2, j) for i, a in enumerate(u, 1))
                    for j in range(1, m, 2))
        if key in seen:
            w = tuple(a-b for a, b in zip(u, seen[key]))
            if sum(a*i**m for i, a in enumerate(w, 1)):
                return w
        seen[key] = u
    raise AssertionError("Increase J")


def half(w, m):
    J = len(w)
    def block(d):
        return Counter({(d, d//2 + (i if a > 0 else -i)): abs(a)
                        for i, a in enumerate(w, 1) if a})
    def power(j):
        return sum(a*i**j for i, a in enumerate(w, 1))
    assert m >= 3 and m%2 and power(m)
    assert all(power(j) == 0 for j in range(1, m, 2))
    L, R = block(2*J), block(2*J+2)
    A, B = L+R, L+flip(R)
    N = dimension(A)
    assert N == dimension(B) == 2*size(A) == 2*size(B)
    assert A != B and A != flip(B)
    for j in range(m+4):
        for g in range(4):
            if j%2 == 0:
                assert z(A, g, j) == z(B, g, j)
                continue
            a, b = [F(d)**(2-2*g)*F(2, d)**j*power(j) for d in (2*J, 2*J+2)]
            assert z(A, g, j) == a+b and z(B, g, j) == a-b
            if j < m:
                assert not a and not b
    square_gap = z(A, 0, m)**2 - z(B, 0, m)**2
    assert square_gap == 4*z(L, 0, m)*z(R, 0, m) > 0
    # Equal multiplicities of scalar 0 and 1 preserve all odd sums.
    for t in (1, 2, 17):
        extra = Counter({(1, 0): t, (1, 1): t})
        assert 2*size(A+extra) == 2*size(B+extra) == N+2*t
        assert all(z(extra, 0, j) == 0 for j in range(1, m+1, 2))
    print(f"J={J}, m={m}, w={w}, even N >= {N}, degree {4*m-1}, square gap {square_gap}")


def transfer(d, m, A, B):
    # Theorem 12.6. A second center can be necessary when m is even.
    assert len(A) == len(B) and m >= 2
    a = len(A)
    def gap(j):
        return sum(i**j for i in A) - sum(i**j for i in B)
    assert gap(m) and all(gap(j) == 0 for j in range(m))
    b = d
    if not m % 2 and 2*gap(m+1) == (m+1)*b*gap(m):
        b += 1
    k = m if m % 2 else m+1
    L = Counter((b, i) for i in A) + Counter((b, b-i) for i in B)
    assert 2*size(L) == dimension(L)
    P, Q = L+L, L+flip(L)
    assert P != Q and Q == flip(Q)
    assert dimension(P) == dimension(Q) == 4*a*b*b
    for j in range(k+4):
        if j % 2 == 0:
            assert z(P, 0, j) == z(Q, 0, j)
        else:
            assert z(Q, 0, j) == 0
            if j <= k:
                assert bool(z(P, 0, j)) == (j == k)
    print(f"d={d}, a={a}, m={m}, b={b}, first odd order {k}, degree {4*k-1}")


if __name__ == '__main__':
    print("Ordinary binomial-moment collisions with zero scalar padding")
    for d, a, m in [(5, 4, 3), (7, 6, 4), (9, 8, 5)]:
        padded(d, m, *rank_collision(d, a, m))
    print("Partial complements from signed binomial-moment collisions")
    for J, m in [(2, 3), (6, 5), (11, 7)]:
        half(signed_collision(J, m), m)
    print("Partial complements from (x-1)^(2J-1)(x+1)")
    for J in (3, 5, 7):
        m = 2*J-1
        w = tuple((-1)**(J-i)*(comb(m, J-i)-comb(m, J-i-1) if i<J else 1)
                  for i in range(1, J+1))
        assert sum(w_i*i**m for i, w_i in enumerate(w, 1)) == factorial(m)
        half(w, m)

    print("Transfer to a single block size")
    for d, a, m in [(2, 2, 2), (5, 4, 3), (7, 6, 4), (9, 8, 5)]:
        transfer(d, m, *rank_collision(d, a, m))
    for m in (4, 6, 8):
        A, B = [[i for i in range(k, m+1, 2) for _ in range(comb(m, i))]
                for k in (0, 1)]
        transfer(m, m, A, B)
