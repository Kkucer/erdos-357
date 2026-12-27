"""Integer and rational checks for the simultaneous chain bounds."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random


def states(m, rng):
    P=16*2**m
    groups=[[0]*(l+1)+[8*2**l] for l in range(m+1) for _ in range(2**(m-l))]
    groups += [[3]]*(7*P//16)+[[2]]*(3*P//16)
    groups += [[0]]*(P-sum(map(len,groups)))
    rng.shuffle(groups)
    word=[a for g in groups for a in g]
    assert len(word)==P
    assert sum(a in (2,3) and b==3 for a,b in zip(word,word[1:]+word[:1]))>=P//16
    for i,j in enumerate(word):
        if j>=8:
            l=j.bit_length()-4
            assert all(word[i-k]==0 for k in range(1,l+2))
            assert j<=3*4**(l+1)
    return P


def local(m):
    good=0
    for bits in product((0,1),repeat=m):
        y=[12*i+x for i,b in enumerate(bits+(0,)) for x in (1,2,4,5,7,8+3*b)]
        for i in range(m-1):
            s=sum(y[6*i:6*i+16])
            assert (s%6==0)==(bits[i]==bits[i+1])
            if s%6==0:
                k=-s//6-2
                assert sum(3*(j//2)+1+j%2 for j in range(k,k+4))==-s
                good+=1
    assert good==(m-1)*2**(m-1)
    return good


def chain(y,R,n,K,origin):
    # origin is the left endpoint in units 1/(2*4^n), with odd numerator.
    r=len(y)
    den=2*4**n
    z=[y[i%r]+R*(i//r) for i in range(3*r)]
    S=[0]
    for x in z:S.append(S[-1]+x)
    def point(i):return y[i%r]+R*(i//r)
    sets=[]
    for a in range(n+1):
        w=4**a
        lo,hi=sorted((origin*(-4)**(n-a),(origin+den*K)*(-4)**(n-a)))
        if a==0:targets=range(lo//den+1,hi//den+1)
        if a+2<=n:
            # The adjusted sum drops by w*(23*r-R) every period.
            adj=[S[j+w]-S[j]-23*w*j for j in range(2*r)]
            top=adj.copy()
            for j in range(2*r-2,-1,-1):top[j]=max(top[j],top[j+1])
        base=(lo//(R*den))*r
        ids=[i for i in range(base,base+2*r) if lo<point(i)*den<hi]
        assert len(ids)==len(set(i%r for i in ids))
        A={}
        for i in ids[:max(0,len(ids)-w+1)]:
            j=i%r
            f=S[j+w]-S[j]
            if a+2<=n and top[j]>adj[j]:
                continue
            target=(-1)**a*sum(point(i+k) for k in range(w))
            assert target not in A
            A[target]=f
        sets.append(A)
    hits=0
    for a,A in enumerate(sets):
        for b,B in enumerate(sets[:a]):
            for x in A.keys()&B.keys():
                assert (A[x]-(-1)**(a-b)*B[x])%(4**b*R)==0
                hits+=1
    assert all(x in targets for A in sets for x in A)
    loads=[sum(x%6==i for A in sets for x in A)-sum(x%6==i for x in targets)
           for i in range(6)]
    assert sum(map(len,sets))-len(targets)<=sum(max(0,t) for t in loads)<=hits
    return hits


if __name__=='__main__':
    rng=Random(357)
    print('phase positions:',sum(states(m,rng) for m in range(1,13)))
    print('equal-bit matches:',sum(local(m) for m in range(2,13)))
    for K in range(2,10001):
        j=8
        while j<K+1:j*=2
        p=F(2,j)*(1-F(2*(K+1),3*j))
        assert 0<p<1 and (K+1-p)**2<K*K+2*K
    for t in range(1,11):
        s=(-1)**t
        u=4**t
        h=3*u-2*s
        for p in range(1,1001):assert gcd(4*h*p+u,6*h*p+s)==1
    print('pure thresholds, coprimality:',9999,10000)
    for t in (F(1,3),F(1,2),F(1),F(3,2)):
        bound=(11*t-1)/48+7*max(F(0),t-F(1,2))/12+3*max(F(0),t-1)/16
        assert 0<1+t-bound and (1+t-bound)**2<1+2*t
        print('deficit endpoint:',t,bound)
    for n in (2,3,4):
        K=3*4**n
        R=2*4**n*K
        tests=[chain(sorted(rng.sample(range(R),R//2)),R,n,K,2*rng.randrange(R*4**n)+1)
               for _ in range(4 if n==4 else 20)]
        print('depth, tests, overlaps:',n,len(tests),sum(tests))
