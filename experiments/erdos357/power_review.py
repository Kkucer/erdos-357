"""Independent integer checks of the joins in external PR 3087, head 96def27."""
from math import isqrt

for d in (3,5,7,11,13,17,19,23):
    p=next(x for x in range(1000*d+1,2000*d) if all(x%i for i in range(2,isqrt(x)+1)))
    M=2*p*p
    def X(k,j):
        return M*(16*p*(6*d*k+k*k%d)+16*(16*d+k)*j)+2*p*j*j+j
    start=0; gaps=[]
    for k in range(d):
        if k==d-1:
            t=p-1
        else:
            B=16*(16*d+k);D=16*p*(6*d+(k+1)**2%d-k*k%d);r=(D-1)//B
            s=next(i for i in range(p-r) if X(k+1,i)-X(k,i+r)>X(k,i+r)-X(k,i+r-1))
            t=s+r
            assert 10*s<p and 4*t>p and 5*t<3*p
        gaps.extend(X(k,j+1)-X(k,j) for j in range(start,t))
        if k<d-1:
            gaps.append(X(k+1,s)-X(k,t));start=s
    assert gaps[0]>0 and all(a<b for a,b in zip(gaps,gaps[1:]))
    assert gaps[-1]<2200000000*d**3 and len(gaps)*10>=d*p
    print(d,p,len(gaps),gaps[-1])
