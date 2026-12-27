"""Exact arithmetic checks for arc_positive.md; no random real arithmetic."""
from itertools import combinations
from collections import Counter
from math import gcd
from random import Random


def bottom(Y, R, w, K, stats):
    r = len(Y)
    def y(i):
        return Y[i%r]+R*(i//r)
    pure = [int(y(i+K)==y(i)+K) for i in range(r)]
    A = [sum(y(i+j) for j in range(w)) for i in range(2*r+1)]
    f = [sum(pure[(i+j)%r] for j in range(w)) for i in range(r)]
    keep = []
    for i in range(r):
        assert A[i+1]-A[i]==y(i+w)-y(i)
        assert 2*(K*(A[i+1]-A[i]-w)+f[i])>=w
        if any(4*sum(f[(i+j)%r] for j in range(t))>w*t for t in range(1,r+1)):
            continue
        assert all(4*K*(A[i+t]-A[i])>=(4*K+1)*w*t for t in range(1,r+1))
        if all(4*K*(A[i+t]-A[i])<=(8*K+1)*w*t for t in range(1,r+1)):
            keep.append(i)
    if 100*K*sum(pure)<=r:
        assert 8*K*len(keep)>=r
        stats['screened']+=1
    stats['words']+=1
    return A[:r],keep


def exhaustive():
    stats = Counter()
    for R in range(2,15,2):
        for Y in combinations(range(1,R+1),R//2):
            A,I = bottom(Y,R,23,3,stats)
            B,J = bottom(Y,R,17,3,stats)
            hits = [(i,j) for i in I for j in J if (A[i]-B[j])%R==0]
            seen=set()
            for i,j in hits:
                key = (A[i]-B[j],5*j-3*i)
                assert key not in seen
                seen.add(key)
            stats['filtered pairs']+=len(hits)
            stats['empty unfiltered']+=not ({x%R for x in A}&{x%R for x in B})
            if R==10 and Y==(1,2,3,7,9):
                assert {x%R for x in A}=={0,4,5,7}
                assert {x%R for x in B}=={1,2,6,9}
            stats['templates']+=1
    print('bottom:',dict(stats))


def obstruction():
    count=0
    for r in (2,4,8,16,32,64):
        for v in range(17,50,2):
            for q in (1,3,5):
                def image(w):
                    return {sum(1+(i+j)%r for j in range(w))%(2*r) for i in range(r)}
                assert image(v).isdisjoint(image(v+2*r*q))
                count+=1
    print('odd obstructions:',count)


def ranks():
    # Actual two-round grid with one digit per block. S = W R mod m.
    P,C = 128,16
    W=P**(2*C)
    N=C*W
    u,v,a,b=23,17,5,3
    H=2*(a*u-b*v)
    h=(a-b)*H
    assert h*W==2*8*N
    # R=1, A_w=w(w+1)/2. Choose the constant carry z=-2.
    k=(v*(v+1)-u*(u+1))//2
    start=(k*pow(u,-1,v))%v
    origin=(u*start-k)//v
    lo=(N-start+v-1)//v
    hi=(2*N-1-origin)//u
    def rank(n, target):
        col,x=divmod(n,W)
        if not 1<=col<C-1 or min(x,W-x)*10<W:
            return None
        first=P**(C+col)
        second=P**(C-1-col)
        limit=8 if target else 63
        if x//first%P>=limit or x//second%P>=limit:
            return None
        # Compress the higher digit first, then the lower one.
        for unit in (first,second):
            x-=x//(unit*P)*(unit*P//2)
        return col*W//4+x
    rng=Random(357)
    pts=[]
    for _ in range(250000):
        t=rng.randrange(lo,hi+1)
        n=start+v*t-N
        j=origin+u*t-N
        i1=rank(n,False)
        j1=rank(j,True)
        if i1 is None or j1 is None or n//W==j//W:
            continue
        for dt in (0,100,P**(C-3),P**(C+1),P**(C+4)):
            x=n+v*dt
            y=j+u*dt
            i2,j2=rank(x,False),rank(y,True)
            if i2 is None or j2 is None or x//W==y//W:
                continue
            assert u*(N+x)-v*(N+y)==h*W+k-2*8*N
            pts.append((x,y,i2,j2))
    cases=Counter()
    for left,right in zip(sorted(pts),sorted(pts)[1:]):
        x,y,i,j=left
        X,Y,I,J=right
        assert a*(J-j)-b*(I-i)>a+b
        cases['across' if x//W!=X//W or y//W!=Y//W else
              'short' if Y-y<=P**C else 'long']+=1
    assert len(cases)==3
    p=N//4+2
    assert gcd(b*H*p+u,a*H*p+v)==1
    print('grid:',len(pts),dict(cases))


if __name__=='__main__':
    exhaustive()
    obstruction()
    ranks()
