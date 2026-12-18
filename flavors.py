"""Angle coefficients, reduced denominators, absolute moments and signed sums."""
from fractions import Fraction
from math import comb, factorial
import mpmath as mp
import sympy as sp
from partitions import P, NC, NC2
from moments import wsum, wsum_num, hyper, agree, n, N, m, p


def coefficients(nn, J):
    # The dimensions of the irreducible corepresentations of O_n^+.
    d = {-2: -1, -1: 0, 0: 1}
    for k in range(1, J//2+2):
        d[k] = nn*d[k-1]-d[k-2]
    P = lambda i: d[i]-d[i-2]
    S = lambda i: d[i]+d[i-1]
    c = {}
    for j in range(1, J+1):
        i = j//2
        c[j] = (nn-2)/(P(i)*P(i+1)) if j % 2 else 1/(S(i-1)*S(i))
    return c


def even_moment(nn, l):
    # Moment of order 2l of sqrt(n+2) v_11.
    c = coefficients(nn, l)
    return comb(2*l, l) - 2*sum(c[j]*comb(2*l, l+j) for j in range(1, l+1))


def bcz_moment(q, l):
    # Original sum with the contributions of r and -r grouped together.
    return (q+1)/(q-1)/(l+1)*sum((-1)**r * comb(2*l+2, l+r+1) * r
                                 * (1-q**r)/(1+q**r) for r in range(1, l+2))


def primitive_factor(d):
    # Convert q^(-h) Phi_{2d}(q) to a monic polynomial in n = -q - q^(-1).
    # In fact q^j + q^(-j) satisfies S_j = -n S_{j-1} - S_{j-2}.
    q = sp.Symbol('q')
    phi = sp.Poly(sp.cyclotomic_poly(2*d, q), q)
    h = phi.degree()//2
    S = [2, -n]
    for j in range(2, h+1):
        S.append(sp.expand(-n*S[-1] - S[-2]))
    poly = sp.Poly(phi.nth(h) + sum(phi.nth(h+j)*S[j] for j in range(1, h+1)), n)
    poly = poly.monic()
    assert sp.expand((-q)**h*poly.as_expr().subs(n, -q-1/q) - phi.as_expr()) == 0
    return poly


def check_denominators(max_l):
    x = sp.QQ.frac_field(n).gens[0]
    q = sp.QQ.frac_field(sp.Symbol('q')).gens[0]
    reduced = sp.Poly(1, n, domain=sp.QQ)
    degrees = []
    for l in range(1, max_l+1):
        assert bcz_moment(q, l) == even_moment(-q-1/q, l)
        moment = even_moment(x, l)/(x+2)**l
        den = sp.Poly(moment.denom.as_expr(), n).monic()
        reduced *= primitive_factor(l+1)
        assert reduced.is_sqf and den == reduced, (l, den, reduced)
        assert even_moment(Fraction(2), l)/4**l == Fraction(1, l+1)
        degrees.append(den.degree())
    print('rational formula = original q-formula, checked up to order', 2*max_l)
    print('monic reduced denominators match primitive factors, degrees:', degrees)


def odd_binomial(l, j):
    # pi times binomial(2l+1, l+1/2+j) in exact rational arithmetic.
    den = 1
    for i in range(l+1):
        den *= (2*i+1)**2 - 4*j**2
    return Fraction((-1)**j*factorial(2*l+1)*4**(l+1), den)


def odd_moment(nn, l, J=400):
    c = coefficients(mp.mpf(nn), J)

    def f(j):
        a = odd_binomial(l, j)
        return mp.mpf(a.numerator)/a.denominator

    return (f(0)-2*mp.fsum(c[j]*f(j) for j in range(1, J+1)))/mp.pi


def check_odd():
    mp.mp.dps = 30
    for nn in (3, 4, 7):
        c = coefficients(mp.mpf(nn), 200)

        def g(th):
            return (1-2*mp.fsum(c[j]*mp.cos(2*j*th) for j in range(1, 201)))/mp.pi

        for l in range(3):
            a = odd_moment(nn, l)
            b = 2*mp.quad(lambda th: (2*mp.cos(th))**(2*l+1)*g(th), [0, mp.pi/2])
            assert abs(a-b) < mp.mpf('1e-15'), (nn, l, a, b)
    for l in range(3):
        a = odd_moment(2, l, 20000)/2**(2*l+1)
        assert abs(a-mp.mpf(2)/(2*l+3)) < mp.mpf('1e-6')
    print('odd moments: numerical agreement with the angle integral, and n = 2 case checked')
    for nn in [2, 3, 4, 5, 10, 100]:
        J = 20000 if nn == 2 else 400
        v = odd_moment(nn, 0, J)/mp.sqrt(nn+2)
        print('  n =', nn, ': E|v_11| =', mp.nstr(v, 12),
              ', sqrt(n) E|v_11| =', mp.nstr(mp.sqrt(nn)*v, 12))
    print('  limit 8/(3 pi) =', mp.nstr(8/(3*mp.pi), 12),
          ', classical limit sqrt(2/pi) =', mp.nstr(mp.sqrt(2/mp.pi), 12))


def check_signed():
    even = lambda parts: [x for x in parts if all(len(b)%2 == 0 for b in x)]
    sub = {N: n**2, m: n, p: n}
    h4 = hyper(even(NC(4)), 4)
    f2 = sp.factor(hyper(even(NC(2)), 2).subs(sub)/n)
    f4 = sp.factor(h4.subs(sub)/n**2)
    c4 = sp.factor(hyper(even(P(4)), 4).subs(sub)/n**2)
    agree(h4, m*p*(N+2*m*p-2*m-2*p+1)/(N*(N-1)))
    agree(h4.subs({m: 1, p: N}), 1)
    agree(f2, 1/n)
    agree(f4, (3*n-1)/(n**2*(n+1)))
    agree(c4, 2*(2*n-1)/(n**2*(n+1)))
    print('signed hypergeometric (n^2,n,n), rescaled: second moment', f2)
    print('  fourth moment over H^+:', f4, ', over H:', c4,
          ', free hyperspherical:', sp.factor(even_moment(n, 2)/(n+2)**2))
    print('  general free fourth moment:', h4)


if __name__ == '__main__':
    for l in range(1, 5):
        agree(even_moment(n, l)/(n+2)**l, wsum(NC2(2*l), 2*l, n))
    for nn in [2, 3, 5]:
        for l in [5, 6]:
            trial = wsum_num(NC2(2*l), 2*l, nn, lambda x: 1, lambda x: 1)
            assert trial == even_moment(Fraction(nn), l)/(nn+2)**l
    print('rational formula = Weingarten formula, checked up to the moment of order 12')
    check_denominators(12)
    print('first coefficients c_j:', [sp.factor(x) for x in coefficients(n, 6).values()])
    print('even moments of sqrt(n+2) v_11:', [sp.factor(even_moment(n, l)) for l in range(1, 6)])
    check_odd()
    check_signed()
