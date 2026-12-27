from itertools import combinations,product
from math import gcd,lcm,isqrt
from fractions import Fraction as F

def f(v):return isqrt(2*v*v)-v

def classes():
    total=empty=0
    for v in range(2,10):
        U=[u for u in range(2,13) if u!=v]
        D=lambda u:u*u+17*u+f(u)
        groups=[]
        for u,z in combinations(U,2):
            A=(v,u,z);q=lcm(*A)//v
            rs=[x for x in range(q) if all((v*x+D(v)-D(t))%t==0 for t in A)]
            assert len(rs)==int(all((f(i)-f(j))%gcd(i,j)==0 for i,j in combinations(A,2)))
            if rs:groups.append((A,q,rs[0]))
        moment=F();period=lcm(*U);counts=[0]*period
        for A,q,r in groups:
            for x in range(r,period,q):counts[x]+=1
            for B,p,s in groups:
                good=all((f(i)-f(j))%gcd(i,j)==0 for i in A for j in B)
                assert good==((r-s)%gcd(q,p)==0)
                if good:moment+=F(v,lcm(*A,*B))
                total+=1;empty+=not good
        assert moment==F(sum(c*c for c in counts),period)
    print('class pairs, incompatible, moments',total,empty,8)

def shifted():
    tests=equal=blocked=wrong=0
    for d,h in product((1,2,6),(1,2,5)):
        for v in range(2,32):
            w=v+h
            for u,z in product(range(2,30),repeat=2):
                if gcd(v,u)>1 or gcd(w,z)>1:continue
                g=gcd(u,z)
                if g==1:continue
                a=(f(u)-f(v))*pow(v,-1,u)-d*v-17
                b=(f(z)-f(w))*pow(w,-1,z)-d*w-17
                e=w*(f(u)-f(v))-v*(f(z)-f(w))+d*h*v*w
                assert ((a-b)%g==0)==(e%g==0)
                wrong+=((e-2*d*h*v*w)%g==0)!=(e%g==0)
                direct=sum((v*x+d*v*v+17*v+f(v)-f(u))%u==0 and
                           (w*x+d*w*w+17*w+f(w)-f(z))%z==0 for x in range(lcm(u,z)))
                assert direct==int(e%g==0)
                tests+=1;equal+=u==z;blocked+=bool(e%g)
    print('shifted pairs, repeated partner, incompatible, old sign errors',tests,equal,blocked,wrong)

def pair_scale():
    for Q in (5,12,29,70):
        L=Q*Q;largest=0;peak=F()
        for d in range(2,L+1):
            counts={}
            for u in range(((L+d-1)//d)*d,2*L+1,d):
                a=f(u)%d;counts[a]=counts.get(a,0)+1
            pairs=sum(c*(c-1) for c in counts.values())
            if pairs:largest=d
            peak=max(peak,F(pairs*d**3,L**2))
        assert largest<=2*Q
        print('Q, largest compatible divisor, peak ratio',Q,largest,round(float(peak),3))
    # Rational phase zero: cross pairs add the entire gcd, including large d.
    for L in (32,128,512):
        U=range(L,2*L+1)
        moment=sum(gcd(u,w)/(u*w) for u in U for w in U)
        print('zero phase second moment',L,round(moment,4))

if __name__=='__main__':classes();shifted();pair_scale()
