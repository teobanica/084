"""Finite partition calculus. Positions are numbered 0,...,k-1 in the code."""
from functools import lru_cache
from itertools import combinations, permutations
import sympy as sp


def set_partitions(k):
    if not k:
        yield ()
        return
    for p in set_partitions(k - 1):
        for i in range(len(p)):
            yield p[:i] + (p[i] + (k - 1,),) + p[i+1:]
        yield p + ((k - 1,),)


def is_crossing(p):
    for b, c in combinations(p, 2):
        for i, j in combinations(b, 2):
            if any(i < x < j for x in c) and any(x < i or x > j for x in c):
                return True
    return False


def P(k):
    return sorted(set_partitions(k))


def NC(k):
    return [p for p in P(k) if not is_crossing(p)]


def pairings(points):
    if not points:
        yield ()
        return
    for i in range(1, len(points)):
        for p in pairings(points[1:i] + points[i+1:]):
            yield ((points[0], points[i]),) + p


def P2(k):
    return list(pairings(tuple(range(k))))


def P2alt(k):
    return sorted(tuple(sorted(tuple(sorted((2*i, 2*j+1)))
                               for i, j in enumerate(perm)))
                  for perm in permutations(range(k)))


@lru_cache(None)
def NC2(k):
    # The partner of 0 splits the remaining points into two intervals.
    if not k:
        return [()]
    if k % 2:
        return []
    return [((0, i),) + tuple((a+1, b+1) for a, b in left)
            + tuple((a+i+1, b+i+1) for a, b in right)
            for i in range(1, k, 2)
            for left in NC2(i-1) for right in NC2(k-i-1)]


def join_blocks(p, q, k):
    # Join in the lattice of ALL partitions.
    parent = list(range(k))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for part in (p, q):
        for b in part:
            for i in b[1:]:
                parent[find(i)] = find(b[0])
    return len({find(i) for i in range(k)})


def gram(parts, k, N):
    return sp.Matrix([[N**join_blocks(p, q, k) for q in parts] for p in parts])


def weingarten(parts, k, N):
    return gram(parts, k, N).inv(method='DM').applyfunc(sp.factor)
