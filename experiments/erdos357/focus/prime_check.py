"""Finite identities in prime_centres.md. Python 3.9+, no floating point."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from collections import Counter


def mean(values):
    total = size = 0
    for v in values:
        size += 1
        total += v
    return F(total, size)


def rotation():
    # Model R with arbitrary labels changing on intervals. Work within one
    # period with the common requirements assigned directly at R.
    V = (3,5,7,11,13)
    P = prod(V)
    tests = 0
    for d in (1,2,4):
        for k in (2,3,4):
            count = Counter()
            for R in range(-P, P):
                req = {v:(R//(123*v)+d*v+1) % v for v in V}
                ok = [v for v in V if R%v==req[v]]
                active = {v for v in ok if ((R-req[v])//v-d*v)%5<3}
                for v in active:
                    for partners in permutations(set(ok)-{v}, k-1):
                        count['ordered'] += 1
                for group in combinations(ok,k):
                    count['rotated'] += len(set(group)&active)*len(list(permutations(range(k-1))))
                tests += 1
            assert count['ordered']==count['rotated']>0
    print('rotation tests', tests)


def sign():
    tests = 0
    for u,v,d,sgn in product((5,7,11,13,17), (5,7,11,13,17), (1,2,5), (-1,1)):
        if u==v:
            continue
        for y in (F(3,11),F(-7,23),F(11,97)):
            def theta(t):
                return (t*t+3*t+F(1,13))%1
            f = (u*theta(v*y))//1
            g = (v*theta(u*y))//1
            c = (pow(v,-1,u)*(f-g)+sgn*d*v)%u
            err = (theta(v*y)-v*(c+theta(u*y))/u+F(sgn*d*v*v,u))%1
            assert min(err,1-err)<=F(1,u)
            for z in range(u):
                R = v*z+d*v*v+g
                assert ((R-f)%u==0) == ((z+(sgn+1)*d*v-c)%u==0)
                tests += 1
    print('residue signs',tests)


def moments():
    V = (5,7,11,13)
    P = prod(V)
    tests = 0
    for d,h in product((1,3),(2,4,6)):
        # Group by the right endpoint, compare both expansions, including
        # v=w' and partners equal to the other leading prime.
        f = {(u,v):(u*v+v*v+d+1)%u for u,v in product(V,repeat=2)}
        def residue(u,v,e):
            return (pow(v,-1,u)*(f[u,v]-f[v,v])+d*v-2*d*e)%u
        terms = []
        for v in V:
            if v+h not in V:
                continue
            for u,z in permutations(V,2):
                if u!=v and z!=v+h:
                    terms.append(((u,residue(u,v,0)),(z,residue(z,v+h,h))))
        def direct(y):
            return sum((u*int(y%u==a)-1)*(z*int(y%z==b)-1)*(P//(u*z))
                       for (u,a),(z,b) in terms)
        def expand(A,B):
            slots = A+B
            total = 0
            for flags in product((0,1),repeat=4):
                required = {(u,a) for (u,a),t in zip(slots,flags) if t}
                if len(required)!=len({u for u,a in required}):
                    continue
                den = prod(u for u,a in required)*prod(u for (u,a),t in zip(slots,flags) if not t)
                assert den>=prod({u for u,a in slots})
                total += F((-1)**sum(flags),den)
            if not {u for u,a in A}&{u for u,a in B}:
                assert total==0
            return total
        exact = sum(expand(A,B) for A,B in product(terms,repeat=2))
        assert mean(direct(y)**2 for y in range(P))==P*P*exact
        tests += len(terms)**2
    print('four-group expansions',tests)


if __name__=='__main__':
    rotation()
    sign()
    moments()
    print('PRIME_CENTRES_OK')
