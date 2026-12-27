"""Direct window counts on one period, using no mask graph."""
from itertools import accumulate
from random import Random
from flow_check import U

def check(mode):
    n=1024
    period=320*n
    rng=Random(357)
    holes=sorted(set(range(64))-set(U))
    y=[]
    for k in range(4*n):
        count=rng.randrange(3) if mode=='mixed' else mode
        w=set(U)-set(rng.sample(U,count))|set(rng.sample(holes,count))
        y.extend(64*k+x for x in sorted(w))
    r=len(y)
    z=y+[x+period for x in y]
    p=list(accumulate(z,initial=0))
    good=set(); best=-10**9
    for i in reversed(range(2*r)):
        best=max(best,z[i]-23*i)
        if i<r and best==z[i]-23*i:good.add(z[i])
    assert all(x in good for x in y if x<240*n)
    Y=set(y);marked=set();h=c=0
    for i,x in enumerate(y):
        a=(p[i]-p[i+4])%period in Y
        b=(p[i+16]-p[i])%period in good
        h+=a;c+=b
        if (a and x//64==z[i+3]//64) or (b and x//64==z[i+15]//64):
            marked.add(x//64)
    def children(k):return [(-4*k-1-j)%(5*n) for j in range(4)]
    def safe(k,d):return k<240*n//64 and (d==0 or all(safe(j,d-1) for j in children(k)))
    roots=[k for k in range(5*n) if safe(k,4)]
    for k in set(roots)-marked:
        assert sum(b in marked or any(j in marked for j in children(b)) for b in children(k))>=2
    assert len(roots)==1215 and len(roots)<=11*len(marked)<=11*(h+c)
    print(mode,'roots, marked, H4, C20 per period:',len(roots),len(marked),h,c)

if __name__=='__main__':
    for mode in (0,2,'mixed'):check(mode)
