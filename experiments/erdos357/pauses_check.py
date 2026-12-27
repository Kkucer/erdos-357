"""Exact finite checks for delay.md and pauses.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd


def joint(x, y, scale, phase, slope=11):
    # Physical periods 2*x and 2*y/slope. Use units 1/slope and
    # take child rank length 1. The split can be oriented either way.
    a, b = 2*x*slope, 2*y
    length = scale*a + phase
    out = Counter()
    period = a*b//gcd(a,b)
    cycles, tail = divmod(length,period)
    left = 0
    while left < period:
        i, j = (left+phase) % a, (left+3*phase) % b
        c, d = (x+1)*slope, y+1
        right = min(period, left + (c if i<c else a)-i,
                    left + (d if j<d else b)-j)
        out[i<c, j<d] += cycles*(right-left)+max(0,min(right,tail)-left)
        left = right
    return [F(out[p], length) for p in product((False, True), repeat=2)]


def check_laws():
    n, k = 1000000, 20000
    q = 1+F(k,n)
    count, smallest = 0, F(1)
    for x,y in product((n, 2*n, 3*n, 4*n),repeat=2):
        for phase in (0, 1, 371901, 2*n, 7*n):
            law = joint(x,y,n//4,phase)
            smallest = min(smallest, *law)
            assert min(law) >= F(1,20) and sum(law)==1
            for i in range(4):
                # Reverse either child's sign: ++ and -- are opposite.
                a, b = i, 3-i
                new = law.copy()
                new[a] -= F(k,n)
                new[b] += F(k,n)
                m2 = sum(z*z/p for z,p in zip(new,law))
                assert m2 == 1+F(k,n)**2*(1/law[a]+1/law[b])
                assert m2 <= 1+40*F(k,n)**2
                for bit in (1,2):
                    p = new[i] + new[i^bit]
                    assert abs(p+F(k,n)-F(1,2)) <= F(10,n)
                    assert p*q+(1-p)/q <= 1
                count += 1
    # Slope one permits perfect correlation; opposite labelling kills --.
    same = joint(n,n,25,0,1)
    assert same[1]==same[2]==0
    print('joint laws/orientations, minimum, unit-slope law:',count,smallest,same)


def tree(n, depth, copies, mask):
    # Small actual words, with history-dependent pauses and child order.
    def build(d,x,lo,hi,path):
        if d==depth:
            return ([1]*(n-1)+[x-n+1])*copies if x-n<=3 else (
                [1+(i+1)*(x-n)//n-i*(x-n)//n for i in range(n)]*copies)
        active = hi<2*lo and not (d==1+(mask^path)%3)
        step = (1 if (path+mask)%2 else -1) if active else 0
        block=[]
        for i,y in enumerate((x+step,x-step)):
            block.extend(build(d+1,y,min(lo,y),max(hi,y),2*path+i))
        return block*copies
    return build(0,2*n,2*n,2*n,1)


def real_matches():
    sizes=[]
    for mask in range(8):
        gaps=tree(2,5,3,mask)
        R=2*len(gaps)
        assert sum(gaps)==R and 1<=min(gaps)<=max(gaps)<=4
        ranks={}
        x=1
        for i,g in enumerate(gaps):
            ranks[x]=i
            x+=g
        last=None
        for x,i in ranks.items():
            t=11*x+55
            if t not in ranks or ranks.get(x+10)!=i+10:
                continue
            assert sum(range(x,x+11))==t
            proj=3*ranks[t]-2*i
            assert last is None or last<proj
            last=proj
        sizes.append(sum(11*x+55 in ranks and ranks.get(x+10)==i+10
                         for x,i in ranks.items()))
    assert min(sizes)==0 and max(sizes)>0
    print('finite words r, matches:',len(gaps),sizes)
    # Check the proposed lengths and the exact nonzero wrap in the grid.
    for p in range(1,10001):
        assert gcd(124*p+11,186*p+1)==1
    N,S=110000,7
    lines=0
    for x in range(N):
        y=11*x-6*N-62*S
        if 0<=y<N:
            assert 11*(N+x)-(N+y)==62*S+16*N
            lines+=1
    print('coprimality, grid points:',10000,lines)


if __name__=='__main__':
    check_laws()
    real_matches()
