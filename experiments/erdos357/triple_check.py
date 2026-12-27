"""Local rules and finite integer counts. The coloring is only a test instance."""
from itertools import combinations, product
from math import isqrt
import numpy as np


def outputs(a, m, v):
    z=a*(v+1)
    return {-sum(z[i:i+v])%m for i in range(len(a))}


def local():
    for a,b in [((0,1),(0,3)),((0,3),(0,1))]:
        for v in range(1,65):
            if v%8 in (4,5,6):
                assert outputs(a,4,v).isdisjoint(b)
            if v%8==0:
                assert outputs(a,4,v)=={0}
    # Search all half-density periodic pairs of a common small modulus.
    for m in range(2,23,2):
        candidates=[]
        for a in combinations(range(m),m//2):
            d=set().union(*(outputs(a,m,v) for v in (4,5,6,8,9)))
            if len(d)<=m//2:
                candidates.append((set(a),d))
        assert not any(not (a&e or b&d) for a,d in candidates for b,e in candidates)
    print('no cross-avoiding pair for 4,5,6,8,9 through modulus 22')


def counts(Y):
    R=len(Y)
    y=np.flatnonzero(Y)
    assert 2*len(y)==R
    z=np.r_[y,y[:8]+R]
    pref=np.r_[0,np.cumsum(z)]
    hits=[]
    for v in (4,5,6,8):
        F=pref[v:v+len(y)]-pref[:len(y)]
        hits.append(int(Y[(-F)%R].sum()))
    return hits, int(np.diff(z).max())


def lower_check():
    cases=0
    for q in range(4,13):
        ell=1
        while 6**ell<8*q:
            ell+=2
        x=np.arange(6*q)
        for bits in product((False,True),repeat=q):
            color=np.array(bits)
            cuts=int(np.count_nonzero(color!=np.roll(color,1)))
            Y=np.zeros(4*q,dtype=bool)
            Y[::4]=True
            Y[1::4]=color
            Y[3::4]=~color
            (h4,_,h6,_),_=counts(Y)
            # On each open cell of width 1/(6q), the target block is -x-1.
            same=int(np.count_nonzero(color[x//6]==color[(-x-1)%q]))
            assert cuts<=h4 and same<=6*(h6+20*cuts)
            assert 8*ell*same>=18*q and 160*ell*(h4+h6)>=3*q
            cases+=1
    print('block colorings, lower bound:',cases)


def sample(L,q):
    # Shorter deterministic series than in the existence proof. Integer
    # triangle waves in place of sine make all color decisions exact.
    x=np.arange(q,dtype=np.int64)
    score=np.zeros(q,dtype=np.int64)
    for a,b,c in product(range(L),repeat=3):
        h=2**a*3**b*5**c
        w=(a+1)*(L-a)*(b+1)*(L-b)*(c+1)*(L-c)
        score+=w*(q-np.abs((4*h*x+q)%(4*q)-2*q))
    color=score>=0
    Y=np.zeros(4*q,dtype=bool)
    Y[::4]=True
    Y[1::4]=color
    Y[3::4]=~color
    hits,gap=counts(Y)
    cuts=int(np.count_nonzero(color!=np.roll(color,1)))
    assert gap==3 and hits[-1]>=2*q-7*cuts
    k=isqrt(4*q)
    Y[:4*k]=False
    Y[4*k:8*k]=True
    changed,large=counts(Y)
    assert large>=4*k
    assert all(abs(h-t)<=4*k*3*v for h,t,v in zip(hits,changed,(4,5,6,8)))
    print('L, r, cuts, hits, modified hits, max gap:',L,2*q,cuts,hits,changed,large)


if __name__=='__main__':
    local()
    lower_check()
    for L in (2,3,4,5):
        sample(L,300007)
