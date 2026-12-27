"""Exact finite checks; no floating-point tests of rounding boundaries."""
from fractions import Fraction as F
from math import gcd, isqrt, lcm


def nodes():
    count = 0
    for t in range(2, 50):
        for r in range(1, t):
            for s in range(t+1, 2*t+2):
                a, b = F(s-t, r*(s-r)), F(t-r, s*(s-r))
                H = lcm(a.denominator, b.denominator)
                assert H*(abs(a)+abs(b)) >= 1
                assert a*r+b*s == 1 and a*r*r+b*s*s == t
                if s >= 2*t:
                    assert a >= F(1, 2*r)
                if r == 1 and s == t+1:
                    assert H % t == 0 and t*a == 1
                count += 1
    print('node triples:', count)


def legal(m, a):
    M = 4*m*m+4
    S = [M*i+a*i*i+isqrt(2*i*i)-i for i in range(m+1)]
    steps = [v-u for u,v in zip(S,S[1:])]
    assert steps == sorted(set(steps)) and 0 < steps[0] <= steps[-1] <= M+4*m
    seen = set()
    checks = 0
    for t in range(1,m+1):
        for x in range(m+1-t):
            w = S[x+t]-S[x]
            assert w not in seen
            seen.add(w)
            for H in range(1,isqrt(t//8)+1):
                dist = min(H*w % t, -H*w % t)
                assert 4*H*(dist+H) >= t and 8*H*dist >= t
                checks += 1
    print('curvature, windows, residue checks:',2*a,len(seen),checks)


def rounded(t,p,q):
    # nearest integer to p*t^2/(2q)+(sqrt(2)-1)*t; never a tie
    return (p*t*t + isqrt(2*(2*q*t)**2) + q)//(2*q)-t


def curvature():
    first = []
    for q in range(1,25):
        for p in range(q,2*q):
            if gcd(p,q) != 1:
                continue
            t = next(t for t in range(1,1000001) if
                     rounded(t-1,p,q)+rounded(t+1,p,q)==2*rounded(t,p,q))
            if t > 5000:
                print('beyond initial horizon:', t,p,q)
            first.append((t,p,q))
    print('rational curvatures tested, latest first equality (t,p,q):',len(first),max(first))
    # irrational curvature sqrt(2), zero slope
    z = [(isqrt(2*t**4)+1)//2 for t in range(100)]
    print('sqrt(2) first equality:',next(t for t in range(1,99) if z[t-1]+z[t+1]==2*z[t]))
    for N in (10,100,1000,10000):
        assert all(8*t*t < 16*N*N for t in range(N+1))
    print('triangular perturbation horizons: 10 100 1000 10000')


if __name__ == '__main__':
    nodes()
    legal(512, 1)
    legal(512, 2)
    curvature()
