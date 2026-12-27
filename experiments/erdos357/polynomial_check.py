from itertools import product
from math import comb,prod
from random import Random
from embed_check import point

def check(r,d,a,k,h,offsets):
    def P(x):return sum(v*x**i for i,v in enumerate(a))
    def G(x):return P(x+h)%d-P(x)%d
    # Lagrange basis at the chosen offsets, using a common signed denominator.
    D=prod(y-x for j,y in enumerate(offsets) for x in offsets[:j])
    high=low=0
    for s in offsets:
        den=prod(s-t for t in offsets if s!=t)
        assert D%den==0
        v=(G(k+s)-G(k))*(D//den)
        high+=v;low-=v*(sum(offsets)-s)
    assert (high-D*r*a[r]*h)%d==0
    assert (low-(r-1)*high*k-D*(comb(r,2)*a[r]*h*h+(r-1)*a[r-1]*h))%d==0

def longest(p,d,a):
    marks=sorted(point(p,d,k,j,sum(c*k**i for i,c in enumerate(a))%d)
                 for k in range(d) for j in range(p))
    dp=[];best=1
    for i,x in enumerate(marks):
        row=[]
        for j in range(i-1,-1,-1):
            gap=x-marks[j]
            if gap>12*d*32*p**3:break
            size=1+max([1]+[s for g,s in dp[j] if g<gap]);row.append((gap,size))
            best=max(best,size)
        dp.append(row)
    return best

if __name__=='__main__':
    rng=Random(357)
    for r in range(3,9):
        for _ in range(1000):
            d=rng.randrange(2,500);a=[rng.randrange(-d,d+1) for _ in range(r+1)]
            check(r,d,a,rng.randrange(d),rng.choice([-3,-1,1,2]),
                  [0]+rng.sample([s for s in range(-8,9) if s],r-1))
    print('interpolation: 6000 passed')
    for d in range(2,13):
        print('d, p=2, max convex marks (degree <=2, <=3):',d,
              *(max(longest(2,d,a) for a in product(range(d),repeat=r+1)) for r in (2,3)))
