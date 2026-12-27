from itertools import combinations,product,accumulate
from math import prod
from random import Random
from collections import Counter

def check(d,gaps,indices,poly,r):
    marks=[0]+list(accumulate(gaps)); k=[x//d for x in marks];z=[x%d for x in marks]
    assert all(x<y for x,y in zip(gaps,gaps[1:])) and min(gaps)>d and max(gaps)<=3*d
    assert all(1<=y-x<=3 for x,y in zip(k,k[1:]))
    assert all((poly(k[i])-z[i])%d==0 for i in indices)
    a=indices[0]; t=[i-a for i in indices[1:]];h=[k[i]-k[a] for i in indices[1:]]
    dz=[z[i]-z[a] for i in indices[1:]];g=gaps[a]
    err=[v*g-d*w-u for v,w,u in zip(t,h,dz)]
    assert all(0<=-e<=v*(gaps[a+v-1]-g) for e,v in zip(err,t))
    def det(xs):return prod(xs)*prod(y-x for x,y in combinations(xs,2))
    D=det(h[:r]);c=[det(h[:i]+[h[-1]]+h[i+1:r]) for i in range(r)]
    def elim(xs):return D*xs[-1]-sum(u*v for u,v in zip(c,xs))
    assert elim(h)==0 and elim(dz)%d==0 and elim(t)*g==elim(dz)+elim(err)
    return 'linear' if all(v*h[0]==w*t[0] for v,w in zip(t,h)) else 'nonlinear' if not elim(t) else 'separated'

if __name__=='__main__':
    totals=Counter()
    for d in range(3,9):
        for a,b,c in product(range(d),repeat=3):
            def P(x):return a*x*x+b*x+c
            for gaps in combinations(range(d+1,2*d+1),4):
                marks=[0]+list(accumulate(gaps))
                hits=[i for i,v in enumerate(marks) if (P(v//d)-v)%d==0]
                for idx in combinations(hits,4):totals[check(d,gaps,idx,P,2)]+=1
    print('exhaustive degree two:',totals)
    gaps=[840//m+2*i-(m-1) for m in (6,5,4) for i in range(m)]
    assert check(120,gaps,[0,6,11,15],lambda x:0,2)=='nonlinear'
    print('nonlinear rank interpolation:',[0,6,11,15], [sum(gaps[:i])//120 for i in (0,6,11,15)])
    rng=Random(357);counts=Counter()
    for r in range(1,9):
        for _ in range(500):
            d=1009;gaps=sorted(rng.sample(range(d+1,2*d+1),40))
            marks=[0]+list(accumulate(gaps));idx=sorted(rng.sample(range(41),r+1))
            xs=[marks[i]//d for i in idx];ys=[marks[i]%d for i in idx]
            def P(t):return sum(y*prod((t-u)*pow(x-u,-1,d) for u in xs if u!=x) for x,y in zip(xs,ys))%d
            hits=[i for i,v in enumerate(marks) if P(v//d)==v%d]
            if len(hits)>r+1:counts[check(d,gaps,hits[:r+2],P,r)]+=1
    print('extra interpolation hits:',counts)
    tested=0
    for d in range(2,11):
        for size in range(1,d+1):
            for gaps in combinations(range(d+1,2*d+1),size):
                marks=[0]+list(accumulate(gaps))
                if len({y-x for x,y in combinations(marks,2)})!=size*(size+1)//2:continue
                for a in range(d):
                    for c in range(d):
                        errors=[(x-a*(x//d)-c)%d for x in marks]
                        for B in range(3):
                            M=sum(min(e,d-e)<=B for e in errors)
                            assert M*(M-1)<=4*(marks[-1]//d)*min(d,4*B+1)
                            tested+=1
    print('legal affine cases:',tested)
