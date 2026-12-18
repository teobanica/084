"""Exact checks for the trace formulas. Run python3 traces.py."""
from itertools import product
import sympy as sp
from moments import inverse
from partitions import NC, weingarten
from spaces import basis, value
from math import prod

N, s = sp.symbols("N s")
def permutation(blocks):
    return {i: j for b in blocks for i, j in zip(b, b[1:] + b[:1])}

def cycles(p, orbit):
    left = orbit.copy()
    count = 0
    while left:
        count += 1
        i = next(iter(left))
        while i in left:
            left.remove(i)
            i = p[i]
    return count

def genera(pi, nu, sigma):
    # Transport the cycles, keeping their orientation.
    a = permutation([tuple(sigma[i] for i in b) for b in pi])
    b = permutation(nu)
    inv = {v: i for i, v in a.items()}
    c = {i: inv[b[i]] for i in b}
    left = set(a)
    out = []
    while left:
        orbit = {min(left)}
        while True:
            new = orbit | {a[i] for i in orbit} | {b[i] for i in orbit}
            if new == orbit:
                break
            orbit = new
        left -= orbit
        chi = sum(cycles(p, orbit) for p in (a, b, c)) - len(orbit)
        assert chi <= 2 and chi % 2 == 0
        out.append(1-chi//2)
    return out

def moment(k, r):
    # h(Y^r X^(k-2r)) for k <= 4.
    sigma = [i ^ 1 if i < 2*r else i for i in range(k)]
    parts = NC(k)
    W = inverse(parts, k, N)
    return sp.factor(sp.together(sum(W[i,j]*sp.prod([N,s][g] for g in genera(pi,nu,sigma))
                         for i, pi in enumerate(parts)
                         for j, nu in enumerate(parts))))

def trace_permutation(word):
    sigma = []
    for m in word:
        j = len(sigma)
        sigma.extend(j + (i + (-1 if m>0 else 1)) % abs(m) for i in range(abs(m)))
    return sigma

def connected(pi, word):
    edges = [list(b) for b in pi]
    offset = 0
    for m in word:
        edges.append(list(range(offset,offset+abs(m))))
        offset += abs(m)
    comp = {0}
    while True:
        new = comp.union(*(b for b in edges if comp.intersection(b)))
        if comp == new:
            return len(comp) == offset
        comp = new

def compositions(k):
    if k == 0:
        yield ()
    for m in range(1,k+1):
        for tail in compositions(k-m):
            for d in ([m] if m<3 else [m,-m]):
                yield (d,)+tail

def check_cumulants(k):
    # Each tuple lists the genera contributing to one connected invariant
    # partition. Zero genera can be omitted because b_0 = 1.
    parts = [(p,{frozenset(b) for b in p}) for p in NC(k)]
    count = 0
    for w in compositions(k):
        count += 1
        sigma = trace_permutation(w)
        actual = []
        for pi, blocks in parts:
            if all(frozenset(sigma[i] for i in b) in blocks for b in pi) and connected(pi,w):
                actual.append(tuple(sorted(g for g in genera(pi,pi,sigma) if g)))
        r = sum(abs(m)>1 for m in w)
        g = r if r < len(w) else r-1
        expected = [(g,) if g else ()]
        if (len(w)==1 and r==1) or (len(w)==r==2 and (w[0]==-w[1] or w==(2,2))):
            expected.append(())
        assert sorted(actual) == sorted(expected), (w,actual,expected)
    return count

def check_covariances(sizes, P, Q):
    """Expand actual matrix units in the overlap slot, without genus rules."""
    dim = sum(a*a for a in sizes)
    units = basis(sizes)
    assert all(x.H==x and x*x==x for x in P+Q)
    m, p = [sum(a*b.trace() for a,b in zip(sizes,F)) for F in (P,Q)]
    mean = m*p/dim
    inner = sum(a*(b*c).trace() for a,b,c in zip(sizes,P,Q))-mean
    central = sum(b.trace()*c.trace() for b,c in zip(P,Q))-mean
    for degree, cov in [(1,inner/(dim-1)), (2,(dim*central-2*inner)/((dim-1)*(dim-2)))]:
        k = degree+1
        parts = NC(k)
        W = weingarten(parts,k,dim)
        def vector(idx, projection):
            return sp.Matrix([sum(projection[t][i,j]*value(pi,idx+((t,i,j),),sizes)
                                  for t,i,j in units) for pi in parts])
        total = 0
        for seq in product(units,repeat=degree):
            r = vector(seq,P)
            c = vector(seq[::-1],Q)
            total += (r.H*W*c)[0]/prod(sizes[t] for t,i,j in seq)
        assert sp.simplify(total - degree*mean - cov)==0

if __name__ == "__main__":
    pure = sp.diag(1,0)
    diag = sp.Matrix([[1,1],[1,1]])/2
    complex_p = sp.Matrix([[1,2*sp.I],[-2*sp.I,4]])/5
    check_covariances((2,), [pure], [pure])
    check_covariances((2,1), [complex_p,sp.eye(1)], [diag,sp.zeros(1)])
    check_covariances((2,2), [pure,complex_p], [complex_p,diag])
    check_covariances((1,1,1,1), [sp.eye(1)]*2+[sp.zeros(1)]*2, [sp.eye(1)]*2+[sp.zeros(1)]*2)
    print("Both covariances verified by matrix-unit sums on four finite algebras.")
    d = N*(N-s)/((N-1)*(N-2))
    Delta = N**2-3*N+1
    assert sp.cancel(3 - moment(3, 1) - d) == 0
    assert sp.cancel(6 - moment(4, 2) - d*N*(N-4)/Delta) == 0
    assert sp.cancel(7 - moment(4, 1).subs(s, N) - 1/Delta) == 0
    print("Exact trace moments verified: E(YX), E(Y^2), and E(YX^2) for s=N.")
    for g in range(1,4):
        k = 2*g+1
        sigma = trace_permutation((2,)*g+(1,))
        parts = NC(k)
        top = [(p,q) for p in parts for q in parts if g in genera(p,q,sigma)]
        full = (tuple(range(k)),)
        assert top == [(full,full)]
        print("Unique top genus term for g =",g,"among",len(parts)**2,"pairs.")
    print("Connected cumulants verified for",sum(check_cumulants(k) for k in range(1,9)),
          "words up to eight tensor positions.")

