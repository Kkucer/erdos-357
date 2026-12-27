"""Integer checks for cluster.md, including two arrangements of the same gaps."""
from collections import Counter, defaultdict
from itertools import accumulate, product


def windows(x,L):
    s=list(accumulate(x*2,initial=0))
    q,b=divmod(L,len(x))
    whole=q*s[len(x)]
    return [whole+s[i+b]-s[i] for i in range(len(x))]


def test_deficit():
    cases=passes=0
    # t=1/2, d=1/5, b=3/8, threshold 9/110.
    for r in range(2,9):
        for x in product(range(4),repeat=r):
            if sum(x)!=r:
                continue
            for L in range(1,r+1):
                F=sum(max(0,L-2*s) for s in windows(x,L))
                for w in (1,2,7,13,19):
                    W=windows(x,w)
                    G=sum(max(0,w-2*s) for s in W)
                    assert L*G<=w*F+r*L*L
                    cases+=1
                    if 110*G>=18*w*r:
                        continue
                    passes+=1
                    good=set(range(r))
                    for l in range(1,r+1):
                        for i,s in enumerate(windows(W,l)):
                            if 5*s<w*l or 8*s>11*w*l:
                                good.discard(i)
                    assert 33*w*len(good)>=9*w*r-55*G
    return cases,passes


def make(n,scale):
    # Round the length shares down; the remainder consists of singletons.
    blocks=[]
    for j in range(8,n+1):
        blocks.extend([j]*(4*scale//(j*j*(j+1))))
    singles=scale-sum(blocks)
    A=[]
    B=[]
    for j in blocks:
        A.extend([0]*(j-1)+[j])
        B.extend([0]*(j-1)+[1])
    A.extend([1]*singles)
    B.extend(blocks+[1]*(singles-len(blocks)))
    assert Counter(A)==Counter(B) and sum(A)==scale
    assert all(bool(x)==bool(y) for x,y in zip(A,B))
    return A,B


def pairs(x,L):
    R=2*len(x)
    y=list(accumulate((1+t for t in x),initial=1))
    s=list(accumulate(y,initial=0))
    index=defaultdict(list)
    for j in range(L-17+1):
        v=s[j+17]-s[j]
        index[v%R].append((v,j))
    records=set()
    hits=0
    for i in range(L-23+1):
        u=s[i+23]-s[i]
        for v,j in index.get(u%R,()):
            key=(u-v,5*j-3*i)
            assert key not in records
            records.add(key)
            hits+=1
    q=0
    while 8*(9+23*q)+17<=L:
        i,j=8*(6+17*q),8*(9+23*q)
        assert s[i+23]-s[i]==s[j+17]-s[j]
        assert (0,216+512*q) in records
        q+=1
    return hits,q


def packing():
    checked=0
    for lengths in product(range(1,5),repeat=6):
        ends=list(accumulate(lengths))
        for B in (1,2,5):
            # Use varying matching densities and the actual global c.
            weights=[(i+1)%(l+1) for i,l in enumerate(lengths)]
            a,d=sum(weights),sum(lengths)
            todo=[(e-l,e,l,w) for e,l,w in zip(ends,lengths,weights) if 2*w*d>=a*l]
            kept=0
            while todo:
                x,y,L,w=max(todo,key=lambda q:q[2])
                kept+=w
                todo=[q for q in todo if q[0]>=y+B*L or q[1]<=x-B*L]
            assert 4*d*(2*B+3)*kept>=a*a
            checked+=1
    return checked


if __name__=='__main__':
    print('deficit tests, passing:',test_deficit())
    print('packing:',packing())
    n,r=64,180000
    A,B=make(n,r)
    for L in (8,32,128,1024):
        F,G=[sum(max(0,L-2*s) for s in windows(x,L)) for x in (A,B)]
        print('L, 2rL*F_A, 2rL*F_B, 2rL:',L,F,G,2*r*L)
    assert 110*F<18*r*L and 110*G>18*r*L
    h=pairs(B,8*(4*r//(8*8*9)))
    assert h[0]>=h[1]>0
    print('local 23:17 matches:',h)
