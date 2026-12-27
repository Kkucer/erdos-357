from itertools import accumulate
from math import isqrt
from bisect import bisect_left

def point(p,d,k,j,z):
    return 32*p*p*(p*(6*d*k+z)+(16*d+k)*j)+2*p*j*j+j

def valid(x):
    gaps=[b-a for a,b in zip(x,x[1:])]
    return (all(a<b for a,b in zip(gaps,gaps[1:])) and
            len({b-a for b in x for a in x if a<b})==len(x)*(len(x)-1)//2)

def embed(n,a):
    p=32;d=8*n;scale=32*p**3
    last=-1;marks=[]
    for s in [0]+list(accumulate(a)):
        t=6*d+128*s;k=t//(6*d)-1;u=t-6*d*k
        j=p*u//(16*d+k);z=(p*u-(16*d+k)*j)//p
        assert last<k<d and 0<=j<24 and 0<=z<d
        last=k;marks.append(point(p,d,k,j,z))
        assert abs(marks[-1]-scale*t)<scale
    assert valid(marks) and all(0<b-a<=130*n*scale for a,b in zip(marks,marks[1:]))

def convex(p,d):
    # Each list stores increasingly large final gaps and prefix maxima.
    points=sorted(point(p,d,k,j,k*k%d) for k in range(d) for j in range(p))
    dp=[];best=1
    for i,x in enumerate(points):
        gaps=[];lengths=[1]
        for j in range(i-1,-1,-1):
            g=x-points[j]
            if g>32*p**3*12*d:break
            gs,ls=dp[j];length=1+ls[bisect_left(gs,g)]
            gaps.append(g);lengths.append(max(length,lengths[-1]))
        dp.append((gaps,lengths));best=max(best,lengths[-1])
    return best

if __name__=='__main__':
    count=0
    for n in range(2,26):
        for mask in range(1<<((n+1)//2)):
            a=[k for k in range(n//2+1,n+1) if mask>>(n-k)&1]
            if valid([0]+list(accumulate(a))):embed(n,a);count+=1
    print('embedded tails:',count)
    for d in (64,256,1024,4096):
        x=[point(3,d,k,0,k*k%d) for k in range(isqrt(d-1)+1)]
        assert valid(x)
        print('d, Sidon witness, longest convex:',d,len(x),convex(3,d))
