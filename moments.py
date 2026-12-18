"""The four laws, their exact moments, and the first strict differences."""
from math import comb
from fractions import Fraction
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from partitions import P, NC, P2, P2alt, NC2, gram

n, N, m, p = sp.symbols('n N m p', positive=True)


def inverse(parts, k, loop):
    G = gram(parts, k, loop)
    return DomainMatrix.from_Matrix(G).convert_to(sp.QQ.frac_field(loop)).inv().to_Matrix()


def wsum(parts, k, loop, left=None, right=None):
    W = inverse(parts, k, loop)
    l = sp.Matrix([left(q) if left else 1 for q in parts])
    r = sp.Matrix([right(q) if right else 1 for q in parts])
    return sp.factor(sp.together((l.T * W * r)[0]))


def wsum_num(parts, k, loop, lw, rw):
    # Fraction-free solution of G z = r. This avoids forming a big rational inverse.
    G = DomainMatrix.from_Matrix(gram(parts, k, loop)).convert_to(sp.ZZ)
    r = DomainMatrix.from_Matrix(sp.Matrix([rw(q) for q in parts])).convert_to(sp.ZZ)
    num, den = G.to_dense().solve_den(r.to_dense())
    return Fraction(int(sum(lw(q)*x for q, x in zip(parts, num.to_Matrix()))), int(den))


def free_sphere(k):
    return wsum(NC2(2*k), 2*k, n)


def complex_sphere(k):
    return wsum(P2alt(k), 2*k, n)


def hyper(parts, k):
    return wsum(parts, k, N, lambda q: m**len(q), lambda q: p**len(q))


def central(M):
    V = sp.factor(M[2] - M[1]**2)
    m3 = sp.factor(M[3] - 3*M[2]*M[1] + 2*M[1]**3)
    m4 = sp.factor(M[4] - 4*M[3]*M[1] + 6*M[2]*M[1]**2 - 3*M[1]**4)
    return V, m3, sp.factor(m4/V**2)


def agree(a, b):
    assert sp.cancel(sp.together(a-b)) == 0, (a, b)


if __name__ == '__main__':
    print('numbers of partitions, k = 1,...,5')
    for name, f in [('NC(k)', NC), ('NC_2(2k)', lambda k: NC2(2*k)),
                    ('P(k)', P), ('P_2 matching (k,k)', P2alt),
                    ('P_2(2k)', lambda k: P2(2*k))]:
        print(' ', name, [len(f(k)) for k in range(1, 6)])
    K = range(1, 5)
    fs = {k: free_sphere(k) for k in K}
    cs = {k: complex_sphere(k) for k in K}
    fh = {k: hyper(NC(k), k) for k in K}
    ch = {k: hyper(P(k), k) for k in K}
    rs = {k: sp.factor(sp.prod((2*j+1)/(n+2*j) for j in range(k))) for k in K}
    sub = {N: n**2, m: n, p: n}
    fhn = {k: sp.factor(fh[k].subs(sub)/n**k) for k in K}
    chn = {k: sp.factor(ch[k].subs(sub)/n**k) for k in K}
    print('free sphere      ', fs)
    print('free hyper/n     ', fhn)
    print('real sphere      ', rs)
    print('complex sphere   ', cs)
    print('class hyper/n    ', chn)

    for k in K:
        agree(fs[k], fhn[k])
        agree(cs[k], sp.prod((j+1)/(n+j) for j in range(k)))
        for nn in (5, 6, 8):
            assert wsum_num(P2(2*k), 2*k, nn, lambda q: 1, lambda q: 1) == rs[k].subs(n, nn)
        for NN, mm, pp in [(7, 3, 4), (9, 3, 3), (10, 4, 6)]:
            ex = sum(sp.Rational(comb(mm, j)*comb(NN-mm, pp-j), comb(NN, pp))*j**k
                     for j in range(min(mm, pp)+1))
            agree(ch[k].subs({N: NN, m: mm, p: pp}), ex)
    print('checks passed')
    laws = [('free', fs), ('real', rs), ('complex', cs), ('hyper', chn)]
    for name, M in laws:
        V, m3, kur = central(M)
        print(name, '| V =', V, '| skew^2 =', sp.factor(m3**2/V**3), '| kurt =', kur)
    V, m3, kur = central(fh)
    A, B = m*(N-m), p*(N-p)
    agree(fh[1], m*p/N)
    agree(V, A*B/(N**2*(N-1)))
    agree(m3, A*B*(N-2*m)*(N-2*p)/(N**3*(N-2)*(N-1)))
    print('free hypergeometric (N,m,p): V =', V)
    print(' mu3 =', m3)
    print(' kurt =', kur)
    kc = (N-1)*(N**3*(N+1)-6*N**2*(A+B)+3*(N+6)*A*B)/((N-2)*(N-3)*A*B)
    kf = (N-1)*(N**5-N**2*(5*N-2)*(A+B)+(2*N**2+15*N-6)*A*B)/((N-2)*(N**2-3*N+1)*A*B)
    classical = central(ch)[2]
    print('classical hypergeometric kurt =', classical)
    agree(kur, kf)
    agree(classical, kc)
    for k in (1, 2, 3):
        agree(ch[k], fh[k])
    gap = sp.prod(sp.ff(x, 2) for x in (m, N-m, p, N-p))/(sp.ff(N, 4)*(N**2-3*N+1))
    agree(ch[4]-fh[4], gap)
    agree(classical-kur, gap/V**2)
    print('fourth moment gap =', sp.factor(gap))
    print('differences with the free law, at the first order where they appear')
    for name, M, k, value in [
         ('real', rs, 2, (n-1)/(n*(n+1)*(n+2))),
         ('complex', cs, 3, (n-1)*(n-2)/(n*(n+1)*(n+2)*(n**2-2))),
         ('hyper', chn, 4, (n-1)**3*(n**2-n-1)/(n**2*(n+1)*(n**2-2)*(n**2-3)*(n**2+n-1)))]:
        for i in range(1, k):
            agree(M[i], fs[i])
        agree(M[k]-fs[k], value)
        print(' ', name, 'order', k, ':', sp.factor(value))
    assert all(fs[k].subs(n, 2) == sp.Rational(1, k+1) == cs[k].subs(n, 2) for k in K)
    print('n = 2: real', [rs[k].subs(n, 2) for k in K], 'hyper', [chn[k].subs(n, 2) for k in K],
          'free = complex', [fs[k].subs(n, 2) for k in K])
    limits = [sp.limit(central(M)[2], n, sp.oo) for M in (rs, cs, chn, fs)]
    assert limits == [15, 9, 4, 3]
    print('kurtosis limits (real, complex, hyper, free):', limits)
