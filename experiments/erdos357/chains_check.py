"""Enumerate actual rotated templates and all equal-remainder matches."""
from itertools import accumulate, product
from fractions import Fraction
from math import gcd, lcm, prod


def build(H, A, U, bases, mixed):
    L = lcm(*range(1, U+1))
    C = H*L+1
    K = 16*U*U*C if mixed else 2*C-1
    directions = sorted(set(A) | {1}, reverse=True)
    F = [Fraction(1)] + [Fraction(a, a+1) for a in directions]
    assert len(bases) == len(directions)
    caps = [b*f/g for b,f,g in zip(bases,F[1:],F)]
    assert all(x.denominator == 1 for x in caps)
    W = prod(bases)**C
    m = K*W+1
    B = []
    for c in range(C):
        limits = list(bases)*C
        k = len(bases)
        limits[(C-c-1)*k:(C-c)*k] = map(int,caps)
        for digits in product(*(range(n) for n in limits)):
            x = 0
            for d,b in zip(digits, bases*C):
                x = x*b+d
            B.append(1+c*W+x)
    if mixed:
        z = m//(2*U)
        if (sum(B)+len(B)*z-L*W)%m == 0:
            z += 1
        B = {x+z for x in B}
        delta = (L*W-sum(B))%m
        x = next(x for x in sorted(B) if 1+(x+delta-1)%m not in B)
        B.remove(x)
        B.add(1+(x+delta-1)%m)
        assert sum(B)%m == L*W
        return m,W,sorted(B)
    B.pop()
    p = len(B)
    assert 2*(p+1) == C*W and gcd(p,m) == gcd(L*W,m) == 1
    z = (L*W-sum(B))*pow(p,-1,m) % m
    B = sorted(1+(x+z-1)%m for x in B)
    assert sum(B)%m == L*W
    return m, W, B


def audit(H,A,U,bases,mixed=False):
    m,W,B = build(H,A,U,bases,mixed)
    p,S = len(B),sum(B)
    support = set(B)
    chains = sum(all(1+(x+h*S-1)%m in support for h in range(1,H+1)) for x in B)
    assert chains >= W//2**(H+1)-1
    print('m,p,Q,chains:',m,p,m//gcd(m,S),chains)
    prefix = list(accumulate(B + [m+x for x in B[:U]],initial=0))
    for u in range(1,U+1):
        vals = [prefix[i+u]-prefix[i] for i in range(p)]
        lookup = {}
        for i,x in enumerate(vals,1):
            lookup.setdefault(x%m,[]).append(i)
        assert max(map(len, lookup.values())) <= u
        for v in (range(1,U+1) if mixed else [u]):
            for h in range(1,H+1):
                src = [prefix[j+v]-prefix[j] for j in range(p)]
                pairs = [(i,j) for j,x in enumerate(src,1) for i in lookup.get((x+h*S)%m,())]
                print('u,v,h,pairs,images:',u,v,h,len(pairs),
                      [len({(a+1)*j-a*i for i,j in pairs}) for a in A])


if __name__ == '__main__':
    count = 0
    for u,v in product((3,5,7,11,13),repeat=2):
        if u == v:
            continue
        b = abs(v-u)
        for h in (b*b, 3*b*b, 6*b*b):
            t = b
            while h*u//(v-u)+t < 4*h:
                t *= b
            for power in (t,t*b):
                d = h*u//(v-u)+power
                for p in range(1,1001):
                    assert gcd(d*p+u,(d+h)*p+v) == 1
                    count += 1
    print('mixed coprimality checks:', count)
    # Mixed radices reduce memory. The required gcd conditions are checked directly.
    for b in (6,12,18,24):
        if gcd(3*b**3//2-1,5*b**3+1)==1:
            audit(2,[1],1,[b])
    audit(2,[2,1],1,[3,4])
    audit(2,[1],2,[6])
    audit(2,[1],2,[6],mixed=True)
