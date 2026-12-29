"""Exact finite checks for line_entropy, plane_entropy, and triangle_jump."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm


def algebra():
    counts = Counter()
    for p0, q0 in product(range(1, 17), repeat=2):
        if gcd(p0, q0) != 1:
            continue
        for g, h, scale in product((1, 2, 5, 8), (1, 2, 3, 6), (1, 2, 3)):
            m = g * scale // gcd(g, h)
            ell = m * h // g
            for N in range(-3 * q0, 0):
                M, rem = divmod(ell - N * p0, q0)
                if rem or gcd(gcd(-N, M), m) != 1:
                    continue
                for sign in (-1, 1):
                    p, q = sign * g * p0, sign * g * q0
                    B, C = F(sign * N, m), F(sign * M, m)
                    assert lcm(B.denominator, C.denominator) == m
                    assert p * B + q * C == h
                    # k_j=1, alpha=-1. Determine the other three curvatures
                    # by setting the mixed, first and last coefficients to 0.
                    ki = -B*C/(p*q)
                    ku, kv = ki*q*q-B*B, C*C-ki*p*p
                    X, Y = -B*h/p, C*h/q
                    assert (ku, kv) == (X, Y) and min(ki, ku, kv) > 0
                    assert kv*q*q-ku*p*p == h*h
                    for x, y in ((1, 3), (-3, 4), (p, q)):
                        assert ki*(q*x-p*y)**2+kv*y*y == (B*x+C*y)**2+ku*x*x
                    # Both signs of the chain yield the strict deviation.
                    assert F(q, p)**2-X/Y == F(h*h, p*p)/kv > 0
                    e1, e2 = gcd(N, p0), gcd(M, q0)
                    cancel = gcd(N*q0, M*p0)
                    assert cancel <= ell*e1*e2
                    Z = X/Y
                    assert Z == F(-N*q0, M*p0)
                    assert X.denominator*Y.denominator <= m*m*g*g*p0*q0//(e1*e2)
                    # Cross-cancellation when factoring X/Y into reduced labels.
                    k, rem = divmod(X.numerator * Y.denominator, Z.numerator)
                    assert not rem and k*Z.denominator == Y.numerator*X.denominator
                    counts['positive' if sign == 1 else 'negative'] += 1
                    counts['g>1'] += g > 1
                    counts['cancel>1'] += cancel > 1
    assert counts['positive'] == counts['negative'] > 0
    print('quadratic and rational identities', dict(counts))


def directions():
    # On an irregular strictly convex prefix, the chain identity is valid
    # with the difference of residuals added back, even without collisions.
    a = [0] + [50+7*x+(x*x+1) % 5 for x in range(1, 250)]
    s = [0]
    for value in a[1:]:
        s.append(s[-1]+value)
    def f(x, t):
        return s[x+t]-s[x]-t*a[x]
    n = 0
    for u, v, j, p, q, h, k in product((55, 68), (140, 170), (130, 161),
                                     range(1, 12), range(1, 10), (1, 3), range(1, 5)):
        for sign in (-1, 1):
            pp, qq, kk = sign*p, sign*q, sign*k
            t = pp*kk
            change = (s[v+qq*kk]-s[v])-(s[u+t]-s[u])-(s[j+h*kk]-s[j])
            assert f(v, qq*kk)-f(u, t) == (change+f(j, h*kk)
                    +(h*a[j]+pp*a[u]-qq*a[v])*kk)
            assert f(j,h*kk) >= h*kk*(h*kk+1)//2
            n += 1
    print('signed chain identities', n)


if __name__ == '__main__':
    algebra()
    directions()
    print('JUMP_IDENTITIES_OK')
