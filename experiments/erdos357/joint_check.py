from math import isqrt
from itertools import combinations,accumulate
from collections import Counter
from fractions import Fraction

def floor_theta(i):return isqrt(2*i*i)-i

def check(S,B,primes):
    modal={}
    for p in primes:
        for r in range(p):
            C=Counter(S[y]%p for y in B if y%p==r)
            modal[p,r]=max(C,key=C.get,default=-1)
    for x in range(len(S)):
        P=[p for p in primes if modal[p,x%p]!=S[x]%p]
        D=sum((Fraction(1,p) for p in P),Fraction())
        N=[sum((y-x)%p==0 for p in P) for y in B]
        G=[any((y-x)%p==0 and (S[y]-S[x])%p for p in P) for y in B]
        assert 2*sum(a*b for a,b in zip(N,G))>=sum(N)
        assert 2*D*sum(G)+3*sum(abs(a-D) for a in N)>=len(B)*D

if __name__=='__main__':
    count=0
    for m in range(1,11):
        for a in combinations(range(1,11),m):
            S=list(accumulate(a,initial=0))
            if len({y-x for x,y in combinations(S,2)})!=m*(m+1)//2:continue
            for mask in range(1,1<<(m+1)):
                check(S,[i for i in range(m+1) if mask>>i&1],[2,3,5,7]);count+=m+1
    print('source/target-set tests',count)
    for L in range(1,33):
        for x in range(4*L):
            for y in range(x,x+L+1):
                assert any((x//L+i)//2==(y//L+i)//2 for i in (0,1))
    print('block cover OK')
    S=[i*(i+1)+floor_theta(i) for i in range(5001)]
    assert S[3]-S[1]==S[5]-S[4]==11
    P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47]
    hist=Counter()
    for t in range(1,4097):
        r=floor_theta(t);ps=[p for p in P if t%p==0 and r%p not in (0,p-1)]
        hist[len(ps)]+=1
        for x in range(100):
            w=S[x+t]-S[x]
            assert w-t*(2*x+t+1)-r in (0,1) and all(w%p for p in ps)
    print('rotation',sorted(hist.items()))
