from itertools import product
from fractions import Fraction as F
from collections import defaultdict


def marker():
    # First 0001 after each of five origins. A hit before time 4 is unique.
    # State = trailing zeros capped at 3 and five first-hit flags.
    p=F(1,256)
    mass=[]
    while sum(mass[3::3])<F(1,10):
        mass.append(p*(1-sum(mass[:max(0,len(mass)-3)])))
    end=len(mass)-1
    states={(0,(-1,)*5):1}
    for i in range(end+8):
        nxt=defaultdict(int)
        for (z,flags),count in states.items():
            for c,m in [(0,1),(1,1),(2,2)]:
                ff=flags
                if z==3 and c==1:
                    ff=tuple(int(3<=i-3-j<=end and (i-3-j)%3==0)
                             if f<0 and i-3>=j else f for j,f in enumerate(flags))
                nxt[min(3,z+1) if c==0 else 0,ff]+=count*m
        states=nxt
    full=empty=0
    for (_,f),count in states.items():
        assert not (f[2]==1 and f.count(1)>1)
        full+=count*(f[2]==1)
        empty+=count*(1 in f[:2]+f[3:])
    den=4**(end+8)
    a,e=F(full,den),F(empty,den)
    assert a==sum(mass[3::3]) and 2*a<=e<=2*a+8*p
    rho=(F(1,2)-a)/(1-a-e)
    assert F(1,2)<rho<F(2,3)
    print('marker l, full, empty, remaining density:',end//3,float(a),float(e),float(rho))


def multiscale(n):
    q=n*2**n
    y=[]
    for word in product((8,11),repeat=n):
        for bit in word:
            k=len(y)*2
            y.extend(k+t for t in (1,2,4,5,7,bit))
    for i in range(1,n+1):
        for _ in range(2**(n-i)):
            k=len(y)*2
            y.extend(k+t for t in range(9*2**i) if t%3)
    R=24*q
    Y=set(y)
    assert len(Y)==R//2 and all(t%3==1+i%2 for i,t in enumerate(y))
    for j in (4,16):
        z=y+y[:j]
        assert all(sum(z[i:i+j])%R not in Y and -sum(z[i:i+j])%R not in Y for i in range(len(y)))
    print('n, R, min J for 1..48:',n,R,min(len(Y^{(x+d)%R for x in Y}) for d in range(1,49)))


def arcs(y,R,K):
    Y=set(y)
    r=len(y)
    g=[y[(i+1)%r]-x+R*(i==r-1) for i,x in enumerate(y)]
    good={x for i,x in enumerate(y) if all(sum((g+g)[i:i+k])<=23*k for k in range(1,r+1))}
    def hits(j,s,Z):
        return {x for i,x in enumerate(y) if s*sum((y*17)[i:i+j])%R in Z}
    h,m=hits(4,-1,Y),hits(16,1,good)
    z=y+[i+R for i in y]
    neg={-sum(z[i:i+4])%(4*R) for i in range(r)}
    assert len(neg)==r
    both={x for i,x in enumerate(y) if sum(z[i:i+16])%(4*R) in neg}
    excess=0
    def arc(t,k):return {(t+i)%R for i in range(k)}
    # x lies in (u/16,(u+1)/16); arcs start at x, -4(x+K), 16x.
    for u in range(16*R):
        a=arc(u//16+1,K)
        b=arc(-(u//4)-4*K,4*K)
        c=arc(u+1,16*K)
        assert len(a&Y)<=3+len(b-Y)+len(a&h)
        assert len(b&Y)<=3+len(c-Y)+len(b&h)
        assert len(a&Y)<=15+len(c-good)+len(a&m)
        Z=max(0,len(a&Y)+len(b&Y)+len(c&good)-16*K-18)
        assert Z<=len(b&h)+len(a&m)+len(a&both)
        excess+=Z
    assert excess<=16*K*(4*len(h)+len(m)+len(both))
    if R==1536:
        assert excess>0 and both
        print('dense total Z, upper bound, C:',excess,16*K*(4*len(h)+len(m)+len(both)),len(both))
    for t in (1,2,4,8):  # t/(4K)
        lhs=sum(max(0,t+3-len(arc(i,K)&Y)) for i in range(R))
        rhs=sum(max(0,t+4*K-sum((g+g)[i:i+4*K])) for i in range(r))
        assert lhs+K*len(h)>=rhs
    return 16*R


if __name__=='__main__':
    marker()
    for n in (5,8,10):multiscale(n)
    import random
    rng=random.Random(357)
    print('arc cells:',sum(arcs(sorted(rng.sample(range(R),R//2)),R,K)
          for K in (1,5,17,32) for R in (16*K+2,18*K+4) for _ in range(3)))
    # All three arcs around zero lie in the filled half for a range of starts.
    R=1536
    dense=set(range(R//4))|set(range(3*R//4,R))
    # Force the sums 0+...+15=120 and -32-31-29-28=-120.
    dense.remove(R-30)
    dense.add(R//2)
    print('dense arc cells:',arcs(sorted(dense),R,20))
