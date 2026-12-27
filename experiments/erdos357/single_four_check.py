"""Exact cyclic counts; choose representatives 0,...,R-1."""
from itertools import combinations
from math import gcd


def check(y):
    r=len(y)
    R=2*r
    Y=set(y)
    z=list(y)+[x+R for x in y]+[x+2*R for x in y]
    F=[sum(z[i:i+4]) for i in range(r+1)]
    steps=[b-a for a,b in zip(F,F[1:])]
    assert F[-1]-F[0]==4*R
    hits=[sum((-sum(z[i:i+v]))%R in Y for i in range(r)) for v in (4,5,6)]
    for K in range(2,r+1):
        P=sum(z[i+K]-z[i]==K for i in range(r))
        E=sum(max(0,d-K) for d in steps)
        assert 4*P<=E+K*hits[0]
        if r<=6:
            covered={(f+t)%(4*R) for f in F[:-1] for t in range(K)}
            assert 4*R-len(covered)==E
    for c in range(6):
        pairs=[(y.index(c*R-F[j]),j) for j in range(r-3) if c*R-F[j] in Y]
        assert len({66*(j+4)-44*i for i,j in pairs})==len(pairs)
    return hits


def avoids_three(y):
    R=2*len(y)
    z=y+y[:5]
    S=set(y)
    f=sum(y[:4])
    for i,a in enumerate(y):
        if (-f)%R in S or (-f-z[i+4])%R in S or (-f-z[i+4]-z[i+5])%R in S:
            return False
        f+=z[i+4]-a
    return True


if __name__=='__main__':
    import sys
    words=bounds=0
    for r in range(4,10):
        low=[r]*3
        for y in combinations(range(2*r),r):
            hits=check(y)
            low=[min(v,sum(hits[:i+1])) for i,v in enumerate(low)]
            words+=1
            bounds+=r-1
        print('r, minima for {4}, {4,5}, {4,5,6}:',r,low)
    print('words, tail bounds:',words,bounds)
    for q in range(1,21):
        assert check(tuple(8*i+j for i in range(q) for j in (0,1,3,5)))==[0,0,q]
    for p in range(1,10001):
        assert gcd(44*p+1,66*p-4)==1
    print('periodic obstructions, coprimality:',20,10000)
    if '--extended' in sys.argv:
        for r in range(10,14):
            witness=next((y for y in combinations(range(2*r),r) if avoids_three(y)),None)
            print('r, simultaneous obstruction:',r,witness)
            assert witness is None
