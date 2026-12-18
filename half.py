"""Leading diagrams for half-rank reconstruction. Run python3 half.py.

A letter r inserts the symmetry 2P-1 on each side. Each Z(g,j) counts a
connected component of genus g with j odd faces. We enumerate directly in
the two noncrossing partition bases, independently of any cutting rule.
The check concerns the top coefficient after excluding terms containing
known factors. It counts diagrams, not the values of the Weingarten entries.
The signs follow from the parity of the total vertex count.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb


@lru_cache(None)
def nc(start, end, cap):
    """NC on [start,end), with at most cap blocks."""
    if start == end:
        return ((),)
    if not cap:
        return ()
    if cap == 1:
        return ((tuple(range(start, end)),),)
    out = []
    for count in range(end-start):
        for rest in combinations(range(start+1, end), count):
            b = (start,) + rest
            gaps = [(i+1, j) for i,j in zip(b,b[1:]+(end,)) if i+1 < j]
            if len(gaps) >= cap:
                continue
            for pieces in product(*(nc(i,j,cap-len(gaps)) for i,j in gaps)):
                blocks = sum(pieces, ())
                if len(blocks) < cap:
                    out.append((b,) + blocks)
    return tuple(out)


def slots(word):
    a,b = [],[]
    e = 0
    for ch in word:
        if ch == 'r':
            a.append(None)
            b.append(None)
        else:
            assert ch in ('X','Y')
            edges = list(range(e,e+(1 if ch == 'X' else 2)))
            a.extend(edges)
            b.extend(reversed(edges))
            e += len(edges)
    return a,b,e


def permutations(partitions, labels, e, cap):
    """Record cycles on edges, and which edge exits carry a mark."""
    data = [[] for _ in range(cap+1)]
    for p in partitions:
        nxt,prev = [0]*e, [0]*e
        marks = 0
        for block in p:
            b = [labels[i] for i in block]
            if any(i is None and j is None for i,j in zip(b, b[1:]+b[:1])):
                # An isolated marked block or adjacent marks cannot
                # contribute the full degree in the relative ranks.
                break
            for j,i in enumerate(b):
                if i is None:
                    continue
                f = b[(j+1)%len(b)]
                if f is None:
                    marks |= 1<<i
                    f = b[(j+2)%len(b)]
                nxt[i] = f
                prev[f] = i
        else:
            data[len(p)].append((nxt,prev,marks))
    return data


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


def signature(left, right, e):
    """Return all component genera and mark counts if every mark is alone."""
    p,ip,m = left
    q,_,n = right
    if m & n:
        return
    marks = m | n
    face = [ip[j] for j in q]
    # Check only marked faces first. Most terms fail here.
    while marks:
        start = (marks & -marks).bit_length()-1
        marks ^= 1<<start
        i = face[start]
        while i != start:
            if marks & (1<<i):
                return
            i = face[i]
    group = list(range(e))
    for perm in (p,q):
        for i,j in enumerate(perm):
            a,b = group[i],group[j]
            if a != b:
                group = [a if x == b else x for x in group]
    chi = Counter()
    odd = Counter()
    for i,a in enumerate(group):
        chi[a] -= 1
        odd[a] += ((m | n) >> i) & 1
    for perm in (p,q,face):
        for orbit in cycles(perm):
            chi[group[orbit[0]]] += 1
    assert all(t <= 2 and t%2 == 0 for t in chi.values())
    return tuple(sorted((1-t//2,odd[a]) for a,t in chi.items()))


@lru_cache(None)
def scan(word, vmax):
    row,col,e = slots(word)
    k = word.count('r')
    cap = vmax-1
    ps = nc(0,len(row),cap)
    n = len(row)
    for r in range(1,cap+1):
        assert sum(len(x)==r for x in ps) == comb(n,r)*comb(n,r-1)//n
    left = permutations(ps,row,e,cap)
    right = permutations(ps,col,e,cap)
    nc.cache_clear()
    result = Counter()
    for a in range(1,vmax):
        for b in range(1,vmax+1-a):
            for p,q in product(left[a],right[b]):
                s = signature(p,q,e)
                if s and all(j for g,j in s) and (0,1) not in s:
                    assert sum(j for g,j in s) == 2*k
                    result[s,a+b] += 1
    return result


def ordinary_count(word):
    # An ordinary gap has m >= 1 copies of Y, then one r.
    count = 1
    for gap in word.split('X'):
        if gap.endswith('r') and len(gap)>1:
            count *= 4*(len(gap)-1)
    return count


def show(word, top):
    terms = []
    for (s,v), count in sorted(top.items()):
        term = ' '.join('Z(%s,%s)' % t for t in s)
        terms.append('%d x %s (v=%d)' % (count,term,v))
    print('%-16s%s' % (word, ' + '.join(terms)))


def even(word, g):
    k = word.count('r')
    vmax = k+2 if k>1 else 4
    top = {}
    for (s,v), count in scan(word,vmax).items():
        if len(s)==1 and s[0][0]>=g:
            assert s == ((g,2*k),)
            assert v == (k+2 if k>1 else 2)
            top[s,v] = count
        if len(s)==2 and all(j%2 for a,j in s):
            assert sum(a for a,j in s) < (g+1 if k>1 else g)
    assert len(top) == 1
    assert sum(top.values()) == (ordinary_count(word) if k>1 else 1)
    show(word,top)


def odd(word, p, a, b):
    k = word.count('r')
    q = k-1-p
    top = {}
    for (s,v), count in scan(word,k+3).items():
        if len(s)==1 and s[0][0]>=a+b:
            raise AssertionError((word,s,v))
        if len(s)==2 and all(j%2 for h,j in s) and sum(h for h,j in s)>=a+b:
            assert v == k+3
            top[s,v] = count
    allowed = {tuple(sorted(((i,2*p+1),(a+b-i,2*q+1))))
               for i in (range(1,a+1) if p==0 and q>0 else [a])}
    assert {s for s,v in top} == allowed, (word,top,allowed)
    assert all(n == 2*ordinary_count(word) for n in top.values())
    show(word,top)
    # Check the only possible unmarked component at the same order:
    # one trace edge. Deleting half of a Y turns its partner into X.
    if k>1:
        for i,ch in enumerate(word):
            if ch == 'r':
                continue
            reduced = word[:i]+('X' if ch=='Y' else '')+word[i+1:]
            for s,v in scan(reduced,k+2):
                if len(s)==2 and all(j%2 for h,j in s):
                    assert sum(h for h,j in s) < a+b



if __name__ == '__main__':
    print("Counts of top diagrams, with v the total number of vertices")
    for g in range(5):
        even('Y'*(g+1)+'r',g)
    even('XYrXYr',0)
    even('XYYrXYr',1)
    even('XYrXYrXYr',0)
    for a,b in [(1,1),(1,2),(2,2)]:
        odd('X'+'Y'*a+'r'+'Y'*b+'X',0,a,b)
    for a,b in [(1,0),(1,1),(2,0)]:
        odd('XrX'+'Y'*a+'X'+'Y'*(b+1)+'r',0,a,b)
    odd('XrXYrXXYr',1,0,0)
    odd('XrXYXYrXYr',0,1,0)
    odd('XrXYYrXXYr',1,1,0)
    print("All checks passed, including one-edge deletions for odd products.")
