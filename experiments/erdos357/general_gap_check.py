"""Integer checks of the circular edge argument; no floating point quadrature."""
from itertools import product,accumulate,combinations
from math import lcm
from collections import defaultdict,Counter

L = lcm(*range(2,9))


def groups(proj):
    last = {v:i for i,v in enumerate(proj)}
    out = set()
    i = 0
    while i<len(proj):
        end = last[proj[i]]
        out.update(range(i,end))
        i = end+1
    return out,len(last)


def audit(g,M,J=6):
    p,m = len(g),sum(g)
    b = list(accumulate(g[:-1],initial=0))
    S = sum(b)+p
    f = [8*L//gap for gap in g for _ in range(gap)]
    shift = [l*M*M*S%m for l in range(J)]
    layers = [{(v+s)%m:i for i,v in enumerate(b)} for s in shift]
    den = [f[-s:]+f[:-s] for s in shift]
    N=P=cost=wrap=0
    c,d = 2*M+1,M+1
    for l,r in combinations(range(J),2):
        pairs = defaultdict(list)
        for v in layers[l].keys() & layers[r].keys():
            i,j = layers[l][v],layers[r][v]
            pairs[b[i]-b[j]].append((i,j,v))
        assert len(pairs)<=2
        wrap += len(pairs)==2
        covered = set()
        n=images=0
        for part in pairs.values():
            part.sort()
            n += len(part)
            A,F = groups([c*j-d*i for i,j,_ in part])
            B,G = groups([c*i-d*j for i,j,_ in part])
            images += F+G
            assert len(A&B)>=len(part)-F-G
            for (i,j,v),(ii,jj,w) in zip(part,part[1:]):
                cells = {(v+t)%m for t in range((w-v)%m)}
                assert covered.isdisjoint(cells)
                covered.update(cells)
                assert sum(den[l][t] for t in cells)==8*L*(ii-i)
                assert sum(den[r][t] for t in cells)==8*L*(jj-j)
        D = sum(max(0,d*x-c*y,d*y-c*x) for x,y in zip(den[l],den[r]))
        assert 16*L*(c-d)*(n-images)<=D
        cost += D
        N += n
        P += images
    assert 2*m*N >= J*p*(J*p-m)
    assert 9*m*cost <= (4*d-c)*J**2*(8*p-m)*(4*m-8*p)*L
    return wrap


if __name__=='__main__':
    counts=Counter()
    for p in range(2,6):
        for g in product(range(2,9),repeat=p):
            if sum(g)==4*p and any(x%2 for x in g):
                for M in (1,99):
                    counts[M]+=audit(g,M)
                counts['words']+=1
    print('mixed parity critical words, two-carry cases by M:',dict(counts))
    for M in (1,99):
        print('long repeated pattern, M, two-carry cases:',M,audit((2,3,3,8)*120,M))
