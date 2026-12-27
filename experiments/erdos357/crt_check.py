from fractions import Fraction as F
from math import gcd,ceil,floor,isqrt
from random import Random

def align(a,b,m,k):
    for q in range(1,ceil(8*k*(a+1))+1):
        h=2*q;K=round(b*q/a)
        if abs(b*h-2*a*K)<=F(1,4*k):break
    assert abs(b*h-2*a*K)<=F(1,4*k)
    T=1+h*ceil((16*k*(h+F(abs(K),m)+1)-1)/h)
    U=T+(k-1)*h
    assert m>=16*U**(k-1)
    r,P=0,1;shared=False
    for i in range(k):
        t=T+i*h;D=(t*t-T*T)//2+i*K
        g=gcd(P,t);shared|=g>1
        assert (D-r)%g==0
        r+=P*((D-r)//g*pow(P//g,-1,t//g)%(t//g));P*=t//g
    R=r+P*ceil(F(T*m-3*r,3*P))
    assert T*m<=3*R and 2*R<=T*m
    windows=[]
    for i in range(k):
        t=T+i*h;D=(t*t-T*T)//2+i*K;x=(R-D)//t
        assert x*t+D==R and 0<=x<x+t<=m
        assert a*((x+t)**2-x*x)+b*t==2*a*R+a*T*T+b*T+i*(b*h-2*a*K)
        windows.append((x,x+t))
    return windows,shared

def check():
    rng=Random(357);shared=cases=0
    for k in (2,4,6,8):
        m=10**(10*k)
        for _ in range(200):
            a=F(rng.randint(4,60),rng.randint(2,9));b=rng.randrange(-m,m)+F(rng.randint(0,36),37)
            if k==2:a=F(ceil(a));b=F(floor(b))
            W,s=align(a,b,m,k);shared+=s;cases+=1
            B=F(k-2,4)
            def step(i):
                v=a*i*i+b*i
                if not B:return v
                return rng.randint(ceil(v-B),floor(v+B))
            sums=[step(y)-step(x) for x,y in W]
            assert len(set(sums))<k
            assert max(sums)-min(sums)<=4*B+F(1,4)
    print('exact rational tests',cases,'noncoprime',shared)
    # An irrational linear slope, integer evaluation at all accessed ranks.
    m=10**32;d=8*m;den=10**90
    b=d+1+F(isqrt(2*den**2),den)-1
    W,_=align(F(1),b,m,4)
    def S(i):return i*i+d*i+isqrt(2*i*i)
    sums=[S(y)-S(x) for x,y in W]
    assert len(set(sums))<4
    print('irrational',[(y-x,v-min(sums)) for (x,y),v in zip(W,sums)])

if __name__=='__main__':check()
