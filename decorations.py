"""Full-block contractions for several overlaps in M_2, followed by the M_4 example.

Run python3 decorations.py. Each zero in a word gets the next pair (P_a,Q_a).
The other letters are signed trace powers as in infinitesimal.py.
"""
from itertools import product
from sympy import I, Matrix, Rational, S, conjugate, diag, expand, eye
from infinitesimal import slots, words


def projection(z):
    v = Matrix([1, z])
    return v*v.H / (v.H*v)[0]


d = 2
P = [projection(z) for z in (0, 1, I, 1+I, 2*I)]
Q = [projection(z) for z in (1, 0, I, 1-I, -I)]
units = tuple(product(range(d), repeat=2))


def edges(labels, projections):
    """Write the cyclic product as E_1 A_1 ... E_t A_t, with ordinary units E."""
    matrices = iter(projections)
    factors = [next(matrices) if j == -1 else j for j in labels]
    first = next(i for i,j in enumerate(labels) if j != -1)
    order, gaps = [], []
    for factor in factors[first:] + factors[:first]:
        if isinstance(factor, int):
            order.append(factor)
            gaps.append(eye(d))
        else:
            gaps[-1] = gaps[-1]*factor
    return list(zip(order, order[1:]+order[:1], (a.tolist() for a in gaps)))


def trace(edges, assignment):
    # Tr(E_ab A E_cd B ...) contributes A[b,c] between the two units.
    value = 1
    for j,k,A in edges:
        value *= A[assignment[j][1]][assignment[k][0]]
        if not value:
            break
    return value


def direct(w):
    row,col,t = slots(w)
    left,right = edges(row,P), edges(col,Q)
    total = 0
    for indices in product(units, repeat=t):
        a = trace(left,indices)
        if a:
            total += conjugate(a)*trace(right,indices)
    # Two copies of d Tr and 2t matrix units normalized by sqrt(d).
    return expand(S(d)**(2-t) * total)


def predicted(w):
    r = sum(abs(j)>1 for j in w)
    labels = iter(range(w.count(0)))
    reduced = [next(labels) if j == 0 else None for j in w if j in (0,1)]
    value = S(d)**(2-2*r)
    if None in reduced:
        start = reduced.index(None)+1
        reduced = reduced[start:]+reduced[:start]
    A,B = eye(d),eye(d)
    for j in reduced:
        if j is None:
            value *= (A.H*B).trace()/d
            A,B = eye(d),eye(d)
        else:
            A,B = A*P[j], B*Q[j]
    if None not in reduced:
        value = S(d)**(4-2*r) * conjugate(A.trace()/d) * (B.trace()/d)
    return expand(value)


def check_full():
    count = with_x = adjoint = nonreal = 0
    for k in range(2,7):
        for w in words(k):
            if not 0 < w.count(0) < len(w):
                continue
            a,b = direct(w),predicted(w)
            assert a == b, (w,a,b)
            count += 1
            with_x += 1 in w
            adjoint += min(w)<0
            nonreal += not a.is_real
    print('All',count,'mixed words through six tensor positions agree.')
    print(with_x,'with X,',count-with_x,'without X,',adjoint,'with adjoints,',
          nonreal,'nonreal values.')
    print('Word, matrix-unit sum, predicted value')
    for w in ((0,0,0,2), (0,1,0,0,1), (0,0,-3,1), (0,2,0,-3,0),
              (0,1,0,2,0,-3,0,1), (0,1,0,3,0,-3,0,1,0)):
        a,b = direct(w),predicted(w)
        assert a == b, (w,a,b)
        print(w,a,b,sep=' | ')


def check_H():
    p = diag(1,1,0,0)
    q1 = diag(1,0,1,0)
    q2 = Matrix([[1,0,1,0],[0,1,0,1],[1,0,1,0],[0,1,0,1]])/2
    for a in (p,q1,q2):
        assert a == a.H == a*a and a.trace() == 2
    values = [((p*q).trace(), (p*q*p*q).trace()) for q in (q1,q2)]
    assert values == [(1,1), (1,Rational(1,2))]
    print('M_4 example, unnormalized (Tr(PQ), Tr(PQPQ))',values)


if __name__ == '__main__':
    check_full()
    check_H()
