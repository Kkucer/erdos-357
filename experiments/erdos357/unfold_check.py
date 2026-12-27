"""Exact small checks for unfolded circles and reduced integer lifts."""
from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, combinations, product
from math import gcd, lcm
from random import Random


def windows(g, u):
    p, m = len(g), sum(g)
    b = list(accumulate(g[:-1], initial=1))
    return [sum(b[j % p] + m*(j//p) for j in range(i, i+u)) for i in range(p)]


def audit(g, tally):
    p, m = len(g), sum(g)
    b = windows(g, 1)
    S = sum(b)
    U = (1, 2, 4)
    C = {u: windows(g, u) for u in U}
    # Independent prefix calculation of the window sum at row zero.
    def pre(t):
        q, r = divmod(t, p)
        return q*S + m*p*q*(q-1)//2 + m*q*r + sum(b[:r])

    def check(i, j, s, t, d, e, divisor):
        I, J = i+max(0, -s), j+max(0, -t)
        if max(I, J) >= p:
            return
        r, w = d*p+s, e*p+t
        assert gcd(r, w) == divisor
        diff = pre(J+w)-pre(J)-pre(I+r)+pre(I)
        assert diff % (m*divisor) == 0
        R, Q = r//divisor, w//divisor
        q = diff//(m*divisor)
        y = (-q*pow(Q, -1, R)) % R
        y += R*(100+abs(q))
        x = (q+Q*y)//R
        assert pre(I+x*p+r)-pre(I+x*p) == pre(J+y*p+w)-pre(J+y*p)
        tally['reduced lifts' if divisor > 1 else 'ordinary lifts'] += 1

    M, layers = 2, 4
    A, B = 9, 5
    K = lcm(10*4*M*M, *(2*v*(B-1)*abs(A*(u//v)-B*sign)
              for v,u in combinations(U, 2) for sign in (-1,1)))
    sets = {}
    for u in U:
        assert len(set(x % (u*m) for x in C[u])) == p
        assert len(set(x % m for x in C[u]))*u >= p
        pos = [{(x+l*K*S) % (u*m): i for i,x in enumerate(C[u])} for l in range(layers)]
        neg = [{(-x+(l+layers)*K*S) % (u*m): i for i,x in enumerate(C[u])} for l in range(layers)]
        union = set().union(*pos, *neg)
        sets[u] = {x+k*u*m for x in union for k in range(4//u)}
        assert len(sets[u])*u == 4*len(union)
        N = X = P = 0
        for l,r in combinations(range(layers), 2):
            h = (r-l)*K
            d, e = h//M*(M+1), h//M*(2*M+1)
            images = set()
            for key in pos[l].keys() & pos[r].keys():
                i, j = pos[l][key], pos[r][key]
                carry = C[u][i]-C[u][j]
                images.update([(carry, 1, e*j-d*i), (carry, -1, e*i-d*j)])
                check(i,j,u,u,d,e,u)
                check(j,i,-u,-u,d,e,u)
                N += 1
            P += len(images)
        for l,r in product(range(layers), repeat=2):
            h = (layers+r-l)*K
            for key in pos[l].keys() & neg[r].keys():
                check(pos[l][key],neg[r][key],u,-u,2*h,3*h,u)
                X += 1
        assert (2*N+X+layers*p)*len(union) >= 2*(layers*p)**2
        assert 18*M*(N-P) <= (2*M+3)*layers**2*p
        tally['circles'] += 1
    for v,u in combinations(U, 2):
        for s,t in product((-1,1), repeat=2):
            H = K//(B-1)
            for i,j in product(range(p), repeat=2):
                if (s*C[u][i]-t*C[v][j]-K*S) % (v*m) == 0:
                    check(i,j,s*u,t*v,B*H,A*H,v)
                    if s<0 and i+u<p and v>1 and (t>0 or j+v<p):
                        tally['negative mixed reduced'] += 1
                    tally['mixed matches'] += 1


if __name__ == '__main__':
    tally = Counter()
    for g in product(range(6,25), repeat=4):
        if sum(g)==48:
            audit(g,tally)
            tally['words'] += 1
    print(dict(tally))
    long = Counter()
    rng = Random(357)
    for a in (6,7,8,9):
        for _ in range(20):
            word = [x for _ in range(8) for x in (a,a+1,2*a-1,4*a)]
            rng.shuffle(word)
            audit(word,long)
    assert long['negative mixed reduced']>0
    print('long:',dict(long))
    g = [6,7,11,24]*120
    for u in (1,2,3,4,5,6,8,10,12,15,20,24):
        size = lambda word: len({x % sum(word) for x in windows(word,u)})
        assert size(g)==len(g)//u
        assert size([7,6]+g[2:]) <= len(g)//u+u
    print('simultaneous minimal images: 12, p =',len(g))
    assert F(100,449)-F(1,10000)-F(20001,89991)>F(1,10000)
    assert F(898,100)*sum(F(1,u) for u in (1,3,7,17,37))-F(1,1000)>F(1402,100)
    assert 15*F(898,100)-F(6,1000)>8*F(168,10)
    # Repeated 2:1 projection: two length-2 windows vs singletons.
    B, a, L = 5000, 8, 2
    A = 2*B-1
    g = [a]*(A+1)+[4*a]*B+[a]
    g[10] += a
    c, b = windows(g,2), windows(g,1)
    assert c[A]-c[0] == b[A+1+B]-b[A+1]
    centers = sum(all(t==a for t in g[r-L:r+L]) for r in range(L,A-L+1))
    assert 2*centers >= A
    print('critical repeated projection: span, pure centers =',A,centers)
