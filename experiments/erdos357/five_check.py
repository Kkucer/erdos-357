"""Exact transfer and window checks; numpy is used for the large samples."""
from itertools import product
from math import gcd
import numpy as np

V=(4,5,6,8,9)


def neg(mask,v):
    a=[i for i in range(4) if mask>>i&1]
    b=a*v
    return sum(1<<x for x in {(-sum(b[i:i+v]))%4 for i in range(len(a))})


def transfers():
    flip=[15-neg(a,5) for a in range(16)]
    for a in range(16):
        assert bin(a).count('1')==bin(neg(a,5)).count('1')
    def step(a,v):
        return {b for b in range(16) if not (neg(a,v)&b or neg(flip[a],v)&flip[b])}
    for a in range(1,15):
        ab={d for b in step(a,4) for d in step(b,8)}
        ba={d for b in step(a,8) for d in step(b,4)}
        assert ab.isdisjoint(ba)
    cases=0
    for q in (2,3,4):
        for masks in product(range(16),repeat=q):
            if sum(bin(a).count('1') for a in masks)!=2*q:
                continue
            bad={}
            for v in (4,5,8):
                # Open intervals of width 1/(vq) have constant source/target masks.
                bad[v]=sum(bool(neg(masks[i//v],v)&masks[(-i-1)%q]) for i in range(q*v))
            mixed=sum(0<a<15 for a in masks)
            assert 40*mixed<=40*bad[4]+20*bad[8]+512*bad[5]
            cases+=1
    print('balanced mask words, square constraints:',cases,14)


def evaluate(Y):
    R=len(Y)
    y=np.flatnonzero(Y)
    r=len(y)
    assert 2*r==R and r>=16
    gaps=np.diff(np.r_[y,y[0]+R])
    b=int(np.count_nonzero(gaps>1))
    # A bad forward prefix must already occur within one period.
    p=np.r_[0,np.cumsum(np.tile(gaps-23,2))]
    good=np.maximum.accumulate(p[::-1])[::-1][:r]<=p[:r]
    assert 22*int((~good).sum())<=r
    targets=np.zeros_like(Y)
    targets[y[good]]=True
    z=np.r_[y,y[:16]+R]
    S=np.r_[0,np.cumsum(z)]
    hits=[int(Y[(S[:r]-S[v:v+r])%R].sum()) for v in V]
    ell=1
    while 4**ell<16*b:
        ell+=2
    assert 3*r<=8*ell*(hits[0]+7*b)
    M=int(targets[(S[16:16+r]-S[:r])%R].sum())
    assert 22*(2*hits[0]+M+49*b)>=21*r
    pure=int(np.count_nonzero(z[16:16+r]-y==16))
    assert pure>=r-16*b
    return b,hits,M,pure


def sample(R,L):
    # Integer triangle waves substitute for sines. These examples are not
    # the Gaussian realizations in the asymptotic existence proof.
    x=np.arange(R,dtype=np.int64)
    s=np.zeros_like(x)
    for a,b,c in product(range(L),repeat=3):
        h=2**a*3**b*5**c
        w=(a+1)*(L-a)*(b+1)*(L-b)*(c+1)*(L-c)
        s+=w*(R-np.abs((4*h*x+R)%(4*R)-2*R))
    assert np.all(s[1:]==-s[:0:-1])
    return (s>0)|((s==0)&(x<R//2))


if __name__=='__main__':
    transfers()
    rng=np.random.default_rng(357)
    for b in (1,2,5,10,25):
        for _ in range(100):
            lengths=np.stack([np.diff(np.r_[0,np.sort(rng.choice(np.arange(1,1999),b-1,replace=False)),1999]) for _ in range(2)])
            Y=np.repeat(np.arange(2*b)%2==0,lengths.T.ravel())
            assert evaluate(np.roll(Y,rng.integers(len(Y))))[0]==b
    for p in range(1,10001):
        assert gcd(184*p+16,276*p+1)==1
    print('few-run words, coprimality:',500,10000)
    for L in (2,3,4):
        print('L, runs, H, M, P16:',L,*evaluate(sample(1200028,L)))
