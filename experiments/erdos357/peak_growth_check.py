"""Cyclic versions of the growth and multiplier identities; no asymptotic inference."""
from itertools import accumulate, combinations
import numpy as np


def spectrum(S, D, H, N):
    c = np.zeros(N//2+1)
    for h in D:
        if h < H:
            c[h] = (H-h)/H**2
    C = np.fft.irfft(c,n=N)*N
    E = C+len(S)/H
    assert E.min() > -1e-10
    return C,E


def check(S, D, X):
    N = 4*X
    C,E = spectrum(S,D,X,N)
    lower,small = spectrum(S,D,X//2,N)
    assert np.min(small-E)>-1e-10
    t = np.arange(N//2+1)/X
    ratio = np.zeros_like(t)
    i = t<0.5
    ratio[i] = 2*(1-2*t[i])/(1-t[i])
    assert np.max(abs(np.fft.irfft(np.fft.rfft(C)*ratio,n=N)-lower))<1e-10
    trials = 0
    for cut in (0.01,0.05,0.2):
        A = np.flatnonzero(C>cut)
        if not A.size:
            continue
        U = X*E[A].sum()/N
        B = A
        for _ in range(3):
            F = np.unique(np.add.outer(A,B)%N)
            upper = np.sqrt(F.size/B.size*(1-B.size/N)*(1-F.size/N))+len(S)*F.size/N
            assert U <= upper+1e-10
            B = F
            trials += 1
    return trials


cases = tests = 0
for steps in combinations(range(1,13),4):
    S = list(accumulate(steps,initial=0))
    D = {y-x for x,y in combinations(S,2)}
    if len(D)!=10:
        continue
    for X in (8,12,16,24,32):
        tests += check(S,D,X)
        cases += 1
print('legal scale pairs:',cases,'growth checks:',tests)
for h in range(2,102,2):
    C,_ = spectrum([0,h],{h},3*h,12*h)
    Y,_ = spectrum([0,h],{h},3*h//2,12*h)
    assert C.max()>0 and np.max(abs(C-Y))<1e-12
print('single-step resonances:',50)
for J in (1,4,8,12):
    u = np.sinc(2.**(-np.arange(J+1))/2)**2
    drops = np.diff(u)
    assert np.all(drops>0) and drops.sum()<1-u[0]
    print('sinc layers, minimum relative drop, sum:',J,drops.min()/u[0],drops.sum())
