from itertools import accumulate,product
from random import Random

U=[8*k+i for k,x in enumerate(bytes.fromhex('b96db6ad799ece73')) for i in range(8) if x>>i&1]

def check_u():
    P=list(accumulate((200*x-320*i-65 for i,x in enumerate(U)),initial=0))
    assert (min(P),max(P),P[-1])==(-65,345,0)
    s=list(accumulate((U[i%40]+64*(i//40) for i in range(40+4096)),initial=0))
    for b in range(6):
        v=4**b
        for i,j in product(range(40),repeat=2):
            e=P[(i+4*v)%40]-P[i]+P[(j+v)%40]-P[j]
            value=s[i+4*v]-s[i]+s[j+v]-s[j]
            assert 200*value==v*(1280*i+320*j+2720*v-475)+e
            assert value%(64*v)
    print('U: prefix min,max,end; adjacent pairs checked:',min(P),max(P),P[-1],6*1600)
    for sign in (1,-1):
        neg=[sum(-(s[i+4]-s[i])%64 in {(sign*x+k)%64 for x in U} for i in range(40))
             for k in range(64)]
        assert [k for k,x in enumerate(neg) if x==0]==([0] if sign==1 else [])
        assert min(x for x in neg if x)==(7 if sign==1 else 3)
        counts=[sum((s[i+16]-s[i])%64 in {(sign*x+k)%64 for x in U} for i in range(40))
                for k in range(64)]
        assert min(counts)==(15 if sign==1 else 13)
        print('sign, min, first offset, zero offset:',sign,min(counts),counts.index(min(counts)),counts[0])

def half(n):
    R=320*n*n
    y=[320*n*k+64*j+x for k in range(n) for j in range(4*n) for x in U]
    r=len(y)
    assert 2*r==R
    s=list(accumulate(y+[x+R for x in y],initial=0))
    ans=[]
    for v in (1,4,16,64):
        neg={-(s[i+v]-s[i])%(v*R) for i in range(r)}
        c=sum((s[i+4*v]-s[i])%(v*R) in neg for i in range(r))
        assert c<=(8*v-5)*n
        if n%v==0:assert c==0
        ans.append(c)
    good=set()
    best=None
    for i in reversed(range(2*r)):
        t=y[i%r]+(i//r)*R-23*i
        if best is None or t>=best:
            best=t
            if i<r:good.add(y[i])
    filtered=sum((s[i+16]-s[i])%R in good for i in range(r))
    print('half R, adjacent, filtered +16:',R,ans,filtered)

def mixed(q,n,m,rng):
    d=8*q;L=4*m*d;R=n*L
    A=[sorted(8*j+x for j in range(q) for x in rng.sample(range(8),5)) for _ in range(n)]
    y=[i*L+d*k+x for i,a in enumerate(A) for k in range(4*m) for x in a]
    r=len(y);Y=set(y)
    s=list(accumulate(y+[x+R for x in y],initial=0))
    neg={-(s[i+4]-s[i])%(4*R) for i in range(r)}
    h=sum(-(s[i+4]-s[i])%R in Y for i in range(r))
    c=sum((s[i+16]-s[i])%(4*R) in neg for i in range(r))
    assert h*{2:4,3:10,4:8}[q]>=4*n*(m-1)
    assert (h+c)*{2:3,3:5,4:5}[q]>=4*n*(m-5)
    return h,c

if __name__=='__main__':
    check_u()
    for n in (4,8,16,64):half(n)
    rng=Random(357)
    tests=[mixed(q,n,m,rng) for q,n,m in product((2,3,4),(1,2,3,4,7,16,17),(6,11))]
    print('mixed circles, total H4, total C21:',len(tests),*map(sum,zip(*tests)))
