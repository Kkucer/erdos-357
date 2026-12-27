"""Certified rounded endpoints; rational predictions do not decide finite cases."""
from fractions import Fraction as Q
from cross_bands_check import exp_prefix


def check(D, h, t, j, expected):
    T, J = t-Q(h,2), j-Q(h,2)
    r = T/J
    gap = abs(T*J-h*D-Q(h*h,12)*(r+1/r))
    stop = D//10-j-t+h+1
    assert j >= t > h and stop > 0
    S = [exp_prefix(i,D) for i in range(D//10+1)]
    hits = [x for x in range(stop) if S[x+t]-S[x] == S[x+j+t-h]-S[x+j]]
    print(D,h,t,j,round(float(gap),6),len(hits),stop,hits[:1])
    assert bool(hits) == expected
    return gap


print('D h t j gap hits tested first')
for k in (180, 240, 480):
    check(k*(k-1),1,k,k,True)
    check((k+1)**2//2,2,k+2,k+2,False)
    check(k*(k+1)//3,3,k+2,k+2,False)
    check(k*k//6-1,6,k+3,k+3,True)
    a = k//6
    gap = check(72*a*a+11*a,1,4*a+1,18*a+1,True)
    assert Q(1,10) < gap < Q(1,5)
