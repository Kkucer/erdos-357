from math import gcd,lcm,isqrt
from itertools import combinations
from random import Random
from free_seam import reduce_common,build,sidon

def stable(Y,O):
    trace=[]
    while True:
        assert sidon(Y)
        O=[[r for r in rows if sidon(Y+list(r))] for rows in O]
        trace.append((len(Y),list(map(len,O))))
        if not all(O):break
        z,O=reduce_common(Y,O)
        if len(z)==len(Y):break
        Y=z
    return trace

def check():
    Y,O=build(116,[175,187,199,210,220],2,[(7,1277),(7,1361),(6,1236),(5,1080)])
    print('stable',stable(*reduce_common(Y,O)))
    N=100000
    bits=[]
    for j in range(N//4):
        e=isqrt(8*j*j)%2==0
        bits.extend((e,e,not e,e))
    H=[x and y for x,y in zip(bits,bits[2:])]
    print('single/pair mod 4',[(sum(bits[r::4]),sum(H[r::4])) for r in range(4)])
    assert not any(H[::4]) and sum(H[1::4])>12000
    # Solve the simultaneous congruences and sample actual windows, using
    # S(x)=x^2+2Jx+floor(2 sqrt(2) x); only even ranks are declared hits.
    M=4;m=10**50;J=m;tests=0;rng=Random(357)
    bins={}
    for t in range(20002,24000,4):
        z=isqrt(2*t*t)//M
        bins.setdefault(isqrt(128*t*t)-8*M*z,[]).append((t,z))
    def S(x):return x*x+2*J*x+isqrt(8*x*x)
    for group in bins.values():
        for _ in range(2000):
            rows=rng.sample(group,8)
            if any(M%gcd(t,u) for (t,_),(u,_) in combinations(rows,2)):continue
            P=lcm(*(t for t,_ in rows));R=0;p=1
            D={t:t*t//2+J*t+M*z for t,z in rows}
            for t,d in D.items():
                g=gcd(t,p);assert (d-R)%g==0
                R+=p*((d-R)//g*pow(p//g,-1,t//g)%(t//g));p=lcm(t,p)
            T=min(D);R+=((D[T]+T*m//3-R)//P+1)*P
            assert P==p and all(P//t%2 for t in D)
            for j in range(2):
                W=[]
                for t,d in D.items():
                    x,r=divmod(R+j*P-d,t);assert not r and 0<=x<x+t<=m
                    if x%2==0:W.append(S(x+t)-S(x))
                if len(W)>=4:assert len(set(W))<len(W)
                if not j:first=len(W)
                else:assert first+len(W)==8
            tests+=1
    print('CRT groups',tests);assert tests

if __name__=='__main__':check()
