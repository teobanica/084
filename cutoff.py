"""Check the degree bounds for X, Y, r by direct ribbon-graph enumeration.

Run python3 cutoff.py with assertions enabled. No external packages needed.
Every partition is included, even if an isolated block or a lone odd face
would make the Haar term zero. Only the degree bounds are tested here.
"""
from collections import Counter
from itertools import combinations, product
from math import comb


def words(n):
    if n == 0:
        yield ''
    else:
        for c in 'XYr':
            cost = 1 + (c == 'Y')
            if cost <= n:
                for rest in words(n - cost):
                    yield c + rest


def canonical(w):
    # Rotation and reflection preserve the component statistics. A reversed
    # Y still interchanges its two edges, and each r retains both marks.
    return min(s[i:] + s[:i] for s in (w, w[::-1]) for i in range(len(s)))


def nc(lo, hi):
    """First block and independent noncrossing partitions in its gaps."""
    if lo == hi:
        yield ()
        return
    for j in range(hi - lo):
        for rest in combinations(range(lo+1, hi), j):
            block = (lo,) + rest
            gaps = (nc(i+1, t) for i, t in zip(block, block[1:] + (hi,)))
            for pieces in product(*gaps):
                yield (block,) + sum(pieces, ())


def sides(w):
    left, right = [], []
    m = e = 0
    for c in w:
        if c == 'r':
            # Mark i has label -i-1 at both ends.
            m += 1
            left.append(-m)
            right.append(-m)
        else:
            run = range(e, e + 1 + (c == 'Y'))
            left.extend(run)
            right.extend(reversed(run))
            e += len(run)
    return left, right, e, m


def vertex_data(partition, side, e):
    """Cyclic successors and sets of marks after each edge, as bit masks."""
    nxt, marks = [0]*e, [0]*e
    isolated = []
    for block in partition:
        seq = [side[i] for i in block]
        start = next((i for i, t in enumerate(seq) if t >= 0), None)
        if start is None:
            isolated.append(len(seq))
            continue
        i = seq[start]
        for j in seq[start+1:] + seq[:start+1]:
            if j < 0:
                marks[i] |= 1 << (-j-1)
            else:
                nxt[i] = j
                i = j
    return tuple(nxt), tuple(marks), tuple(isolated)


def cycles(perm):
    seen = set()
    for i in range(len(perm)):
        if i not in seen:
            orbit = []
            while i not in seen:
                orbit.append(i)
                seen.add(i)
                i = perm[i]
            yield orbit


def topology(p, q):
    """On edge labels, the two vertices act by p,q and faces by p^-1 q."""
    group = list(range(len(p)))
    vertices = list(cycles(p)) + list(cycles(q))
    for block in vertices:
        a = group[block[0]]
        for j in block[1:]:
            b = group[j]
            if a != b:
                group = [a if x == b else x for x in group]
    inv = [0]*len(p)
    for i, j in enumerate(p):
        inv[j] = i
    faces = {c: [] for c in group}
    for face in cycles([inv[j] for j in q]):
        faces[group[face[0]]].append(face)
    for c, loops in faces.items():
        edges = group.count(c)
        v = sum(group[block[0]] == c for block in vertices)
        defect = 2 - v + edges - len(loops)
        assert defect >= 0 and defect % 2 == 0
        yield v, edges, defect//2, loops


def check(shape, left, right, m, n):
    # Isolated vertices have known factors. A component with edges gives
    # D(g,i), 0<=i<=marked, or Z(g,odd) at half rank.
    unpaired = repeated = False
    odd_parts = []
    for v, e, g, loops in shape:
        assert e >= 2*g + 1
        marked = odd = row = col = 0
        for loop in loops:
            count = 0
            for i in loop:
                row |= left[i]
                col |= right[i]
                count += left[i].bit_count() + right[i].bit_count()
            marked += count > 0
            odd += count % 2
            repeated |= count > 1
        unpaired |= row != col
        assert e >= 2*g + marked + v - 2
        if m >= 2:
            assert marked <= m + v - 2
        else:
            assert marked <= 2*m
        for j in range(1, marked+1):
            assert 2*g + (3 if j == 2 else 2*j) <= e+m <= n
        if odd % 2:
            odd_parts.append((v, e, g, odd, row, col))
        elif odd:
            assert 2*g + (3 if odd == 2 else 2*odd) <= e+m
    partial = False
    for (u, a, g, i, r1, c1), (v, b, h, j, r2, c2) in combinations(odd_parts, 2):
        k = (i+j)//2
        assert u+v >= 2*k - m + 3
        assert a+b+m >= 2*(g+h) + 4*k - 1
        unmatched = ((r1 | r2) ^ (c1 | c2)).bit_count()
        assert unmatched <= 2*m - 2*k
        partial |= unmatched > 0
    return unpaired, repeated, len(odd_parts) >= 2, partial


def scan(word, partitions):
    left, right, e, m = sides(word)
    n = e + m
    # Group only identical edge permutations. Keep all marks, including
    # repeated and unmatched ones, and count diagrams with multiplicity.
    data = []
    for side in (left, right):
        profiles = {}
        for pi in partitions:
            perm, marks, isolated = vertex_data(pi, side, e)
            key = marks, bool(isolated)
            profiles.setdefault(perm, Counter())[key] += 1
        data.append(profiles)
    results = [0]*6
    for p, a in data[0].items():
        for q, b in data[1].items():
            shape = tuple(topology(p, q))
            for (marks, iso), x in a.items():
                for (other, ext), y in b.items():
                    flags = check(shape, marks, other, m, n)
                    for i, flag in enumerate((True, iso or ext) + flags):
                        if flag:
                            results[i] += x*y
    assert results[0] == len(partitions)**2
    return results


def equality_examples():
    # Two tight odd products with neither factor equal to Z(0,1).
    examples = [
        ('XrXYXYr', ((1,2,3,4), (0,5), (6,7,8)),
         ((2,3,4), (0,1,5,6,7,8)), [(0,3), (1,1)]),
        ('XrXYrXXYr', ((1,2,6), (3,4,5), (0,7), (8,9,10)),
         ((2,3,4,5,6), (0,1,7,8,9,10)), [(0,3), (0,3)])]
    for w, pi, nu, target in examples:
        r, s, e, m = sides(w)
        n = e + m
        for part in (pi, nu):
            assert sorted(sum(part, ())) == list(range(n))
            for a, b in combinations(part, 2):
                for i, j in combinations(a, 2):
                    assert len({i < t < j for t in b}) == 1
        p, a, _ = vertex_data(pi, r, e)
        q, b, _ = vertex_data(nu, s, e)
        shape = tuple(topology(p, q))
        assert check(shape, a, b, m, n) == (True, False, True, False)
        assert sorted((g, len(loops)) for v, t, g, loops in shape) == target
        assert sum(len(loops) for v, t, g, loops in shape) == 2*m
        assert 2*sum(g for g, j in target) + 4*m - 1 == n
        print('Tight odd product at degree', n, 'for', w, target)


def main():
    total = [0]*6
    raw = reps = 0
    for n in range(1, 7):
        ps = list(nc(0, n))
        assert len(ps) == comb(2*n, n)//(n+1)
        classes = Counter(canonical(w) for w in words(n))
        for w in sorted(classes):
            counts = scan(w, ps)
            total = [a+b for a, b in zip(total, counts)]
        raw += sum(classes.values())
        reps += len(classes)
        print(n, 'positions,', sum(classes.values()), 'words,', len(classes),
              'representatives,', len(classes)*len(ps)**2, 'diagram pairs')
    print(raw, 'words,', reps, 'representatives')
    for count, item in zip(total, ('all diagram pairs', 'with isolated vertices',
                                   'with unmatched marks on a component',
                                   'with multiple marks on a face',
                                   'with a pair of odd components',
                                   'with unmatched marks on such a pair')):
        assert count
        print(count, item)
    equality_examples()
    print('All degree inequalities verified.')


if __name__ == '__main__':
    main()
