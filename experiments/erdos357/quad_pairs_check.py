from itertools import combinations,accumulate
from random import Random
from collections import Counter

def check(p,a,b,c):
    z=[(a*k*k+b*k+c)%p for k in range(p)]
    seen={};actual=set();pred=set()
    for h in range(1,p):
        for k in range(p-h):
            X=p*h+z[k+h]-z[k]
            if X in seen:
                t,i=seen[X];assert t+1==h
                actual.add((t,i,k))
            seen[X]=(h,k)
            if h+1<p:
                l=((h*(k-1)-(a+b)*pow(2*a,-1,p))*pow(h+1,-1,p))%p
                if l+h+1<p and z[k+h]>z[k] and z[l+h+1]<z[l]:pred.add((h,k,l))
    assert actual==pred
    # Keep a parity class: different row lengths differ by at least two.
    for r in range(2):
        X=[p*k+z[k] for k in range(r,p,2)]
        assert len({y-x for x,y in combinations(X,2)})==len(X)*(len(X)-1)//2
    return len(pred)

if __name__=='__main__':
    totals=Counter()
    for p in (3,5,7,11,13,17,19):
        for a in range(1,p):
            for b in range(p):
                for c in range(p):
                    hits=check(p,a,b,c);totals['graphs']+=1;totals['carries']+=hits
    print(totals)
    rng=Random(357);counts=Counter()
    for _ in range(10000):
        d=rng.randint(10,300);gaps=sorted(rng.sample(range(d+1,2*d+2),10))
        S=[0]+list(accumulate(gaps));k=[s//d for s in S];a,b,c=[rng.randrange(d) for _ in range(3)]
        e=[(s-a*x*x-b*x-c+d//2)%d-d//2 for s,x in zip(S,k)]
        i,j,l=sorted(rng.sample(range(11),3));t,v=j-i,l-i;h,u=k[j]-k[i],k[l]-k[i]
        g=gaps[i];D=u*t-h*v;Et=S[j]-S[i]-t*g;Ev=S[l]-S[i]-v*g
        err=u*(e[j]-e[i]-Et)-h*(e[l]-e[i]-Ev)
        assert (D*g-a*h*u*(h-u)-err)%d==0
        assert abs(err)<=6*t*v*(gaps[l-1]-g)+12*v*max(map(abs,e))
        counts['nonzero' if D else 'collinear']+=1
    print(counts)
