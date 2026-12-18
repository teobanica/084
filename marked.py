"""Finite marked moments. Run python3 marked.py with assertions enabled."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod
import sympy as sp
from infinitesimal import contraction, labels, parts, slots
from moments import inverse
from partitions import weingarten
from spaces import basis, value


def puzzle():
    n,N = sp.symbols('n N')
    # Pin diagonal indices in the M_n model and count point labels in C^(n^2).
    # In both models undo the normalization of every block by multiplying by n.
    def terms(w):
        row,col,t = slots(w)
        k = len(row)
        for i,p in enumerate(parts(k)):
            for j,q in enumerate(parts(k)):
                a,b = contraction(labels(p,row),labels(q,col),t)
                yield i,j,len(p)+len(q)-a,len(p)+len(q)-b

    for k in range(2,7):
        for a in range(1,k):
            assert all(x == y for _,_,x,y in terms((1,)*a+(0,)*(k-a)))
    print('X^a R^b, a,b positive and a+b <= 6: equal term by term.')
    W = inverse(parts(4),4,N).subs(N,n**2)
    gap = sp.factor(sum(W[i,j]*(n**x-n**y) for i,j,x,y in terms((1,0,1,0))))
    target = n**4*(n-2)**2/((n+1)*(n**2-2)*(n**2-n-1)*(n**2+n-1))
    assert sp.cancel(gap-target) == 0
    print('XRXR, points minus matrices:',gap)


@lru_cache(None)
def weights(k,N):
    return weingarten(parts(k),k,N)


def moment(w,sizes,ranks):
    """Expand every P as a sum of diagonal units on each side independently."""
    units = basis(sizes)
    marked = [(t,i,i) for t,d in enumerate(ranks) for i in range(d)]
    row,col,t = slots(w)
    k = len(row)
    W = weights(k,len(units))

    def vector(ids,trace):
        v = Counter()
        for marks in product(marked,repeat=w.count(0)):
            it = iter(marks)
            seq = tuple(next(it) if j == -1 else trace[j] for j in ids)
            for i,p in enumerate(parts(k)):
                z = value(p,seq,sizes)
                if z:
                    v[i] += z
        return v

    sums = Counter()
    for trace in product(units,repeat=t):
        left = vector(row,trace)
        if left:
            right = left if row == col else vector(col,trace)
            den = prod(sizes[a] for a,_,_ in trace)
            for i,x in left.items():
                for j,y in right.items():
                    sums[i,j,den] += x*y
    return sum(W[i,j]*z/den for (i,j,den),z in sums.items())


def half_rank():
    for N in (4,8):
        points = ((1,)*N,(1,)*(N//2)+(0,)*(N//2))
        matrices = ((2,)*(N//4),(1,)*(N//4))
        for k in range(2,5):
            for w in product((0,1),repeat=k):
                if 0 in w and 1 in w:
                    assert moment(w,*points) == moment(w,*matrices), (w,N)
        print('Half rank, N =',N,'all mixed X,R words through length 4 agree.')


def weighted(sizes,A,B):
    N = sum(d*d for d in sizes)
    m = sum(d*r for d,r in zip(sizes,A))
    q = sp.Rational(m,N)
    YX = moment((2,1),sizes,(0,)*len(sizes))
    results = []
    for ranks in (A,B):
        assert sum(d*r for d,r in zip(sizes,ranks)) == m
        D02 = sum(r*r for r in ranks)
        D11 = sum(sp.Rational(r,d) for d,r in zip(sizes,ranks))
        YXr = moment((2,1,0),sizes,ranks) - m*q*YX
        XRXR = moment((1,0,1,0),sizes,ranks)
        results.append((D02,D11,YXr,XRXR))
    (u,a,x,v),(w,b,y,z) = results
    full = parts(4).index(((0,1,2,3),))
    W = weights(4,N)[full,full]
    assert v-z == W*(1-2*q)**2*(u-w)
    print('N =',N,'m =',m,'(D_02, D_11, h(Y X r), h(X R X R)):',results)
    if u == w:
        assert (x-y)/(a-b) == W*(1-2*q)
        print('Slope in D_11 at fixed D_02:',(x-y)/(a-b))


if __name__ == '__main__':
    puzzle()
    half_rank()
    weighted((1,1,1,1,2), (1,1,0,0,0), (0,0,0,0,1))
    # Exchange four scalar summands against a full M_2, keeping D_02 fixed.
    weighted((1,1,1,1,2,3), (1,1,1,1,0,0), (0,0,0,0,2,0))
