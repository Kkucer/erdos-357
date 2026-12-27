"""Exact finite checks for shift_review.md. Run with Python 3.10+."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, gcd, isqrt, lcm, prod


def phase(u):
    return isqrt(2*u*u)-u


def groups(V, k):
    return [A for A in combinations(V, k)
            if all(gcd(a,b)==1 for a,b in combinations(A,2))]


def projection():
    good = bad = 0
    for p,q,M in product(range(1,21),repeat=3):
        a,b = p//gcd(M,p),q//gcd(M,q)
        assert (gcd(a,b)==1) == (M%gcd(p,q)==0)
        # Both indicators select zero; on y=Mt count their intersections.
        T = lcm(a,b)
        actual = sum((M*t)%p==(M*t)%q==0 for t in range(T))
        if M%gcd(p,q)==0:
            assert actual*a*b==T
            good += 1
        else:
            assert actual*a*b>T
            bad += 1
    print('projection factorizes / fails:',good,bad)


def matrices():
    V = (2,3,4,5,6,7,8,9,10)
    checked = shared = 0
    for v,w in combinations(V,2):
        for A,B in product(groups(V,2),repeat=2):
            p,q = prod(A),prod(B)
            if gcd(v,p)>1 or gcd(w,q)>1:
                continue
            edges = [(u,z,gcd(u,z)) for u,z in product(A,B)]
            assert prod(g for _,_,g in edges)==gcd(p,q)
            ok = all((w*(phase(u)-phase(v))-v*(phase(z)-phase(w))+
                      (w-v)*v*w)%g==0 for u,z,g in edges)
            def hit(x,t,C):
                R = t*(x+t)+phase(t)
                return all((R-phase(u))%u==0 for u in C)
            count = sum(hit(x,v,A) and hit(x,w,B) for x in range(lcm(p,q)))
            assert count==int(ok)
            checked += 1
            shared += bool(set(A)&set(B))
    print('two-by-two matrices / shared:',checked,shared)


def rotation():
    V = range(2,10)
    # Synthetic indices: reset z in two segments to force multiplicity.
    c = Counter()
    for start in (0,80):
        for v in V:
            for x in range(start,start+80-2*v):
                c[v*(x-start+v)+phase(v),v] += 1
    for k in (2,3,4):
        lhs = sum(t for (R,v),t in c.items() for U in permutations(V,k-1)
                  if all(gcd(a,b)==1 for a,b in combinations((v,)+U,2))
                  and all((R-phase(u))%u==0 for u in U))
        counts = [sum(c[R,v] for v in A) for R in {R for R,_ in c}
                  for A in groups(V,k) if all((R-phase(u))%u==0 for u in A)]
        assert lhs==factorial(k-1)*sum(counts)>0
        print('k, ordered, incorrectly deduplicated:',k,lhs,lhs//2)


def interpolation():
    tests = 0
    D = 10
    H = factorial(D)**2
    for (r,s),(a,b,t) in product(combinations(range(1,D+1),2),
                                product(range(-2,3),range(-3,4),range(1,32))):
        def P(x):
            return a*x*x+b*x
        N = t*(s*(s-t)*P(r)+r*(t-r)*P(s))
        den = r*s*(s-r)
        assert N==den*P(t)
        assert H%(r*(s-r))==H%(s*(s-r))==0
        tests += 1
    print('interpolation identities:',tests)


def mixed():
    # One independent phase bin for each partner, unequal moduli allowed.
    V = (3,4,5,7)
    period = lcm(*V)
    labels = Counter(tuple(R%u for u in V) for R in range(period))
    assert all(labels[t]==1 for t in product(*(range(u) for u in V)))
    print('phase labels, compatible labels per R:',len(labels),1)


if __name__=='__main__':
    projection()
    matrices()
    rotation()
    mixed()
    interpolation()
