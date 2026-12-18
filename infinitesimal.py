"""Both puzzle models, computed over Z[q]/(q^2) with q = 1/n.
Also compute full rational cumulants over Q(q) up to five tensor positions.

Letters: 0 means the unscaled overlap R. Positive j means Tr(u^j),
negative j its adjoint. Degrees 1 and 2 are self-adjoint.
P = Q has size n in C^(n^2), and is e_11 in M_n.
Run python3 infinitesimal.py from this directory.
"""
from functools import lru_cache
from partitions import NC, join_blocks

parts = lru_cache(None)(NC)


def words(k):
    if k == 0:
        yield ()
    for j in range(1, k+1):
        for suffix in words(k-j):
            choices = (0, 1) if j == 1 else (2,) if j == 2 else (j, -j)
            for letter in choices:
                yield (letter,) + suffix


def slots(w):
    # Number each trace index. A column points to the next trace row.
    # An R slot has no such identification.
    row, col = [], []
    t = 0
    for j in w:
        if j == 0:
            row.append(-1)
            col.append(-1)
        else:
            d = abs(j)
            row.extend(range(t, t+d))
            col.extend(t+(i+(1 if j > 0 else -1)) % d for i in range(d))
            t += d
    return row, col, t


def labels(pi, ids):
    return [tuple(ids[i] for i in b) for b in pi]


def contraction(left, right, t):
    """Exponents e such that a normalized contraction is n^(-e)."""
    blocks = left + right
    # In the point model each trace index ranges over n^2 points,
    # unless an R in its component restricts the range to n points.
    classes = list(range(t))
    marked = set()
    for b in blocks:
        indices = [i for i in b if i != -1]
        if indices:
            v = classes[indices[0]]
            for i in indices[1:]:
                v2 = classes[i]
                if v2 != v:
                    classes = [v if a == v2 else a for a in classes]
            if -1 in b:
                marked.add(indices[0])
    isolated = sum(b.count(-1) == len(b) for b in blocks)
    points = 2*len(set(classes)) - len({classes[i] for i in marked}) + isolated
    # In the matrix model each trace index corresponds to e_ab/sqrt(n).
    # Multiply the cyclic strings at all vertices. Column b of a factor
    # equals row a of the next. The two indices of e_11 are pinned to 1.
    # The n per vertex from n*Tr cancels the normalizing Gram factors.
    pin = 2*t
    classes = list(range(pin+1))
    for b in blocks:
        for i,j in zip(b,b[1:]+b[:1]):
            x = classes[pin if i == -1 else 2*i+1]
            y = classes[pin if j == -1 else 2*j]
            if x != y:
                classes = [x if v == y else v for v in classes]
    free = len(set(classes))-1
    return len(blocks)-points, t-free


@lru_cache(None)
def inverse_entries(k):
    # Normalized Gram entry q^d where d = |pi| + |nu| - 2|pi join nu|.
    # Inverting modulo q^2 gives I minus the degree-one part.
    out = []
    for i,pi in enumerate(parts(k)):
        for j,nu in enumerate(parts(k)):
            d = len(pi)+len(nu)-2*join_blocks(pi,nu,k)
            if d <= 1:
                out.append((i,j,d))
    return out


def moments(w):
    row,col,t = slots(w)
    k = len(row)
    left = [labels(pi,row) for pi in parts(k)]
    right = [labels(nu,col) for nu in parts(k)]
    sums = [[0,0],[0,0]]
    for i,j,d in inverse_entries(k):
        exponents = contraction(left[i], right[j], t)
        for coeff, e in zip(sums, exponents):
            assert e >= 0
            if e+d <= 1:
                coeff[e+d] += (-1)**d
    return sums


def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w)))


@lru_cache(None)
def cumulants(w):
    # Free moment-cumulant inversion over the same dual numbers.
    out = moments(w)
    for pi in parts(len(w)):
        if len(pi) == 1:
            continue
        terms = [cumulants(cyclic(tuple(w[i] for i in b))) for b in pi]
        for model in (0,1):
            a,c = 1,0
            for pair in terms:
                b,d = pair[model]
                a,c = a*b, a*d+c*b
            out[model][0] -= a
            out[model][1] -= c
    return tuple(tuple(entry) for entry in out)


def expected(w):
    # Each pair gives (limiting free cumulant, coefficient of 1/n).
    k = len(w)
    if 0 not in w:
        r = sum(abs(i)>1 for i in w)
        extra = int((k == r == 1) or
                    (k == r == 2 and (w[0]==-w[1] or w==(2,2))))
        return ((1+extra,0), (int(r==0 or k==1)+extra,0))
    if w.count(0) == k:
        return ((1,-k*(k-1)),)*2
    runs = sum(w[i]==0 and w[i-1]!=0 for i in range(k))
    return ((0,1), (0,int(runs==1 and all(i in (0,1) for i in w))))


def check_finite():
    """Invert the full normalized Gram matrix over Q(q), before expansion."""
    from collections import Counter
    from sympy import QQ, symbols
    from sympy.polys.matrices import DomainMatrix
    K = QQ.frac_field(symbols('q'))
    q = K.gens[0]

    @lru_cache(None)
    def finite(w):
        row,col,t = slots(w)
        k = len(row)
        left = [labels(pi,row) for pi in parts(k)]
        right = [labels(nu,col) for nu in parts(k)]
        powers = [Counter(), Counter()]
        for i,a in enumerate(left):
            for j,b in enumerate(right):
                for m,e in enumerate(contraction(a,b,t)):
                    assert e >= 0
                    powers[m][matrices[k][i][j],e] += 1
        out = [sum((c*z*q**e for (z,e),c in counts.items()), K.zero)
               for counts in powers]
        for pi in parts(len(w)):
            if len(pi) == 1:
                continue
            term = [K.one, K.one]
            for block in pi:
                factors = finite(cyclic(tuple(w[i] for i in block)))
                for m in (0,1):
                    term[m] *= factors[m]
            for m in (0,1):
                out[m] -= term[m]
        return tuple(out)

    matrices = {}
    count = 0
    for k in range(1,6):
        G = [[q**(len(a)+len(b)-2*join_blocks(a,b,k)) for b in parts(k)]
             for a in parts(k)]
        matrices[k] = DomainMatrix.from_list(G,K).inv().to_list()
        for word in words(k):
            w = cyclic(word)
            for x,(a,b) in zip(finite(w), cumulants(w)):
                diff = x - (a+b*q)
                assert diff.denom.get((0,),0) and all(j>=2 for (j,) in diff.numer)
            count += 1
    assert finite((0,2)) == (q/(1+q), -2*q**3/((1+q)*(1-2*q**2)))
    print('Full rational cumulants agree through first order on',count,'words.')
    print('Cov(R,Y) for points and matrices, q = 1/n:', finite((0,2)))


if __name__ == '__main__':
    total, mixed = 0,0
    for k in range(1,7):
        nw,nm = 0,0
        for w in words(k):
            got = cumulants(cyclic(w))
            assert got == expected(w), (w,got,expected(w))
            nw += 1
            nm += 0 < w.count(0) < len(w)
        print(k,'tensor positions:',nw,'words,',nm,'mixed')
        total += nw
        mixed += nm
    print('Both models verified modulo n^(-2) on',total,'words, including',mixed,'mixed.')
    print('Coefficients of 1/n in free cumulants: points, matrices')
    for w in ((0,0,0,0), (0,1), (0,2), (0,1,0,1), (0,0,1,1), (0,3,-2)):
        print(w,tuple(pair[1] for pair in cumulants(cyclic(w))))
    check_finite()
