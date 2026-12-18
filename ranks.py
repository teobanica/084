"""Half-rank reconstruction from the invariants of Theorem 9.1.

Use fractions throughout. Test the example in Section 9, exhaustive small
rank lists and the binomial families of Section 12.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial
from sympy import Matrix


def z(ranks, g, j):
    return sum(F(d)**(2-2*g) * F(2*t-d,d)**j for d,row in ranks for t in row)


def flip(ranks):
    return tuple((d, tuple(d-t for t in row[::-1])) for d,row in ranks)


def recover(ranks):
    # The unmarked algebra is given. Input data are even sums and an
    # outer product of odd sums; no signs of the latter are used.
    sizes = [d for d,row in ranks]
    s = len(sizes)
    L = max(sizes)
    even = {(g,j): z(ranks,g,j) for g in range(s) for j in range(0,L+1,2)}
    odd = {(g,j): z(ranks,g,j) for g in range(s) for j in range(1,L+1,2)}
    products = {(i,j): x*y for i,x in odd.items() for j,y in odd.items()}
    keys = list(odd)
    del odd
    pivot = next((i for i in keys if products[i,i]),None)
    restored = dict(even)
    if pivot is None:
        restored.update({i:0 for i in keys})
    else:
        from math import isqrt
        val = products[pivot,pivot]
        root = F(isqrt(val.numerator),isqrt(val.denominator))
        assert root**2 == val
        restored.update({i: products[i,pivot]/root for i in keys})
    V = Matrix([[F(d)**(2-2*g) for d in sizes] for g in range(s)])
    moments = V.inv()*Matrix([[restored[g,j] for j in range(L+1)] for g in range(s)])
    out = []
    for i,d in enumerate(sizes):
        A = Matrix([[F(2*t-d,d)**j for t in range(d+1)] for j in range(d+1)])
        mult = A.inv()*moments[i,:d+1].T
        assert all(m.is_Integer and m>=0 for m in mult)
        out.append((d,tuple(t for t,m in enumerate(mult) for _ in range(m))))
    return tuple(out)


def small():
    count = 0
    for blocks in [((1,4),(2,3)), ((2,2),(3,4)), ((3,2),(4,2)), ((4,4),)]:
        choices = [combinations_with_replacement(range(d+1),n) for d,n in blocks]
        for rows in product(*choices):
            ranks = tuple((d,row) for (d,_),row in zip(blocks, rows))
            if z(ranks,0,1):
                continue
            assert recover(ranks) in (ranks,flip(ranks))
            count += 1
    print('Half-rank lists reconstructed up to a single flip:',count)


def example():
    P = ((3,(1,1,1,3)),(4,(1,1,4)))
    Q = ((3,(1,1,1,3)),(4,(0,3,3)))
    assert P != Q and Q != flip(P)
    for A in P,Q:
        assert z(A,0,0) == 84 and not z(A,0,1) and not z(A,1,1)
        assert recover(A) in (A,flip(A))
    for (d,u),(_,v) in zip(P,Q):
        assert Counter(abs(2*t-d) for t in u) == Counter(abs(2*t-d) for t in v)
    a,b = z(P,0,3),z(Q,0,3)
    assert (a,b,a*a-b*b) == (20,-4,384)
    print('N=84. Third sums and difference of squares:',a,b,a*a-b*b)


def binomial():
    for k in range(1,21):
        d = 2*k
        for j in range(d+1):
            delta = sum((-1)**t * comb(d,t) * F(t-k,k)**j for t in range(d+1))
            assert delta == (0 if j<d else F(factorial(d),k**d))
    print('Binomial power-sum differences agree for k=1,...,20.')


if __name__ == '__main__':
    small()
    example()
    binomial()
