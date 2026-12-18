"""Check the Gram matrices by summing explicitly over ordinary matrix units."""
from fractions import Fraction
from itertools import product
from math import prod
from partitions import NC, join_blocks


def basis(a):
    # E_rc in summand t has squared norm a[t] for tau = N tr.
    return [(t, r, c) for t, d in enumerate(a) for r in range(d) for c in range(d)]


def value(q, units, a):
    # Product of ordered traces. Each block gives a[t] for a closed sequence
    # of composable matrix units in a single summand t, and zero otherwise.
    v = 1
    for b in q:
        for i, j in zip(b, b[1:] + b[:1]):
            if units[i][0] != units[j][0] or units[i][2] != units[j][1]:
                return 0
        v *= a[units[b[0]][0]]
    return v


def check(a, kmax):
    f = basis(a)
    N = len(f)
    for k in range(1, kmax+1):
        nc = NC(k)
        G = [[Fraction(0) for _ in nc] for _ in nc]
        for units in product(f, repeat=k):
            # Dividing by the product of squared norms is equivalent to
            # evaluating both tensors on the orthonormal matrix units.
            den = prod(a[t] for t, r, c in units)
            v = [(i, m) for i, q in enumerate(nc) if (m := value(q, units, a))]
            for i, x in v:
                for j, y in v:
                    G[i][j] += Fraction(x*y, den)
        assert G == [[N**join_blocks(q, r, k) for r in nc] for q in nc]
        # Include every rank pattern by taking standard diagonal projections.
        for ranks in product(*(range(d+1) for d in a)):
            proj = [(t, r, r) for t, d in enumerate(ranks) for r in range(d)]
            m = sum(a[t]*d for t, d in enumerate(ranks))
            for q in nc:
                assert sum(value(q, v, a) for v in product(proj, repeat=k)) == m**len(q)
    print('C(F) of type', a, ': N =', N, ', Gram matrix and all diagonal rank patterns checked up to k =', kmax)


if __name__ == '__main__':
    for sizes in [(1, 1, 1, 1), (2,), (2, 1), (2, 2), (3,), (2, 1, 1)]:
        check(sizes, 4)
