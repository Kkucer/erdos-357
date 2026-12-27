"""Exact local checks; the large phase partition is not expanded."""
from fractions import Fraction as F
from itertools import accumulate, product
from math import gcd

A,B=(1,2,4,6,7),(1,3,4,5,7)

def tm(i):
    return bin(i).count('1')%2

def blocks(bits):
    return [8*k+x for k,b in enumerate(bits) for x in (A,B)[b]]

def local():
    for bits in product(range(2),repeat=12):
        y=blocks(bits)
        for i in range(8):
            assert sum(y[5*i:5*i+4])==32*i+13
            assert sum(y[5*i:5*i+16])==128*i+205
            assert sum(y[5*i+4:5*i+20])==128*i+307
    for d in range(1,4097):
        p=1<<d.bit_length()
        assert any(tm(x)!=tm(x-d) for x in (p,2*p))
    for a in range(1,21):
        u=4**a
        assert (4*u*u+1)//5%8==5
        for b in range(a):
            v=4**b
            s=(-1)**(a-b)
            h=3*(u//v)-2*s
            for p in range(1,101):assert gcd(4*h*p+u//v,6*h*p+s)==1
            if b:
                def val(w,i):return (4*w*w+(32*w-1 if s<0 and i%2==0 else 1))//5
                assert (val(u,a)-s*val(v,b))%(8*v)==0
    print('words, shifts, lift parameters:',4096,4096,21000)

def deficit():
    assert F(7,60)<F(8,5) and (F(8,5)-F(7,60))**2>F(11,5)
    assert F(11,96)+F(1,1152)+F(83,144)*F(5,8)+F(7,288)==F(1,2)
    for t in (F(1,3),F(3,5),F(1),F(3,2)):
        b=(11*t-1)/48+(1+t)/576+F(415,576)*max(0,t-F(3,5))+F(7,144)*max(0,t-1)
        assert (1+t-b)**2<1+2*t
        print('deficit:',t,b)

def residue():
    # All endpoint cells for K=64 across a complete M period, including wraps.
    R=8*64
    y=blocks(tm(i) for i in range(64))
    line=[x+k*R for k in range(-5,3) for x in y]
    from bisect import bisect_right
    def targets(l,h,w,s):
        pts=line[bisect_right(line,l):bisect_right(line,h)]
        return {s*sum(pts[i:i+w]) for i in range(len(pts)-w+1)
                if s*sum(pts[i:i+w])%32==19}
    low=R
    for i in range(16*R):
        a=targets(i//16,i//16+64,16,1)
        b=targets(-1-i//4-256,-1-i//4,4,-1)
        cap=set(range(i+1,i+1025))
        cap={x for x in cap if x%32==19}
        assert (a|b)<=cap and len(cap-b)<=2
        loss=len(a)+len(b)-len(cap)
        assert 1<=loss<=len(a&b)
        low=min(low,loss)
    print('mod 32 cells, minimum excess:',16*R,low)

def actual(n):
    # One M interval, then a filled interval and a long gap to stress the filter.
    R=144*8*n
    y=blocks(tm(i) for i in range(83*n))
    y.extend(range(8*83*n,8*83*n+R//2-len(y)))
    r=len(y)
    assert 2*r==R
    S=list(accumulate(y+[x+R for x in y]+[x+2*R for x in y],initial=0))
    def sums(w):return [S[i+w]-S[i] for i in range(r)]
    for b in range(5):
        v=4**b
        f=sums(v)
        best=None
        bad=set()
        for j in reversed(range(2*r)):
            t=f[j%r]+(j//r)*v*R-23*v*j
            if best is None or t>=best:best=t
            elif j<r:bad.add(j)
        assert 0<len(bad)<=r//22
        for a in range(b+1,6):
            s=(-1)**(a-b)
            target={s*x%(v*R) for i,x in enumerate(f) if s<0 or i not in bad}
            count=sum(x%(v*R) in target for x in sums(4**a))
            assert count>0
            print('a,b,bad,filtered:',a,b,len(bad),count)

if __name__=='__main__':
    local()
    deficit()
    residue()
    actual(128)
