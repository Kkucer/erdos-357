from itertools import accumulate,combinations
from collections import Counter
from math import gcd
from random import Random

def switches(d,gaps):
    m=len(gaps);z=[s%d for s in [0]+list(accumulate(gaps))]
    b=[(a+x-y)//d for a,x,y in zip(gaps,z,z[1:])]
    P=[i for i in range(m-1) if b[i:i+2]==[1,2]];p=len(P)
    assert m*m<=32*d*(p+1)
    if not p:return 0
    c=Counter(gaps[i+1]-gaps[i] for i in P)
    s=max((x for x in c if x*p<=2*d),key=c.get)
    R=[i for i in P if gaps[i+1]-gaps[i]==s]
    assert 4*d*len(R)>=p*p
    assert len({(3*(z[i+1]-z[i])-(z[i+2]-z[i]))%d for i in R})==len(R)
    assert len({j for i in R[::2] for j in range(i,i+3)})==3*len(R[::2])
    return p

def test(d,gaps,I,count):
    S=[0]+list(accumulate(gaps));k=[s//d for s in S];z=[s%d for s in S]
    last_h={};last_slope={}
    for a,i in enumerate(I[:-1]):
        t=I[a+1]-i;h=k[i+t]-k[i];g=gaps[i];q=t//gcd(t,h)
        slope=(h//gcd(t,h),q)
        if h in last_h:
            assert 3*(g-last_h[h])>=h;count['row']+=1
        if slope in last_slope:
            assert g-last_slope[slope]>=q;count['slope']+=1
        last_h[h]=last_slope[slope]=g
        parallel=0
        for j in I[a+1:]:
            u=k[j]-k[i];v=j-i;D=u*t-h*v;A=gaps[j-1]-g
            c=u*(z[i+t]-z[i])-h*(z[j]-z[i])
            assert abs(D*g-c)<=6*t*v*A
            if v*A<=d:assert abs(D)<=4*v
            if D:
                count['nonzero']+=1
            else:
                parallel+=1;assert v>=q*parallel
                assert abs(g*t-d*h)*q*parallel<=t*(d+A*q*parallel)
                count['parallel']+=1

if __name__=='__main__':
    count=Counter()
    for d in range(2,9):
        for m in range(1,d+2):
            for gaps in combinations(range(d+1,2*d+2),m):
                for mask in range(1<<(m+1)):
                    test(d,gaps,[i for i in range(m+1) if mask>>i&1],count)
                    count['cases']+=1
    print('exhaustive',count)
    rng=Random(357);count.clear()
    for _ in range(500):
        d=10000;gaps=sorted(rng.sample(range(d+1,2*d+2),150))
        test(d,gaps,sorted(rng.sample(range(151),50)),count)
    print('random',count)
    print('switches',sum(switches(d,sorted(rng.sample(range(d+1,2*d+1),rng.randint(16,d))))
                         for d in range(16,1016)))
