"""Noncrossing partitions, fattening, loops and the three connected counts."""
from math import factorial
from partitions import NC, NC2, P2, P2alt, join_blocks


def fatten(p, k):
    out = []
    for b in p:
        for i, j in zip(b, b[1:] + b[:1]):
            out.append(tuple(sorted((2*i+1, 2*j))))
    return tuple(sorted(out))


if __name__ == '__main__':
    for k in range(1, 6):
        nc, nc2 = NC(k), NC2(2*k)
        fat = [fatten(q, k) for q in nc]
        assert sorted(fat) == sorted(nc2)
        assert set(nc2) <= set(P2alt(k))
        for q, fq in zip(nc, fat):
            for r, fr in zip(nc, fat):
                assert join_blocks(fq, fr, 2*k) == k + 2*join_blocks(q, r, k) - len(q) - len(r)
        print('k =', k, ': fattening and loop formula checked on', len(nc), 'noncrossing partitions')
    print('connected diagrams, joining with 12|34|... to the 1 block partition, k = 1,...,5')
    for name, f, predicted in [('NC_2(2k)', lambda k: NC2(2*k), lambda k: 1),
                               ('matching pairings', P2alt, lambda k: factorial(k-1)),
                               ('P_2(2k)', lambda k: P2(2*k), lambda k: 2**(k-1)*factorial(k-1))]:
        res = []
        for k in range(1, 6):
            sigma = tuple((2*i, 2*i+1) for i in range(k))
            count = sum(join_blocks(q, sigma, 2*k) == 1 for q in f(k))
            assert count == predicted(k)
            res.append(count)
        print(' ', name, res)
