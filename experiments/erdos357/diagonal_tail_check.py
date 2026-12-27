"""Finite Fourier tests; the thresholded integrals below are sampled only."""
from itertools import combinations, accumulate
from fractions import Fraction as F
import numpy as np


def kernel_check():
    count = 0
    sets = 0
    for X in (8, 13, 32, 65):
        # Three configurations: coincidences, near relations and spread peaks.
        h = np.arange(1, X)
        tri = (1-h/X)/X
        for centers in ([0.]*6, [1/3, 2/3, 1/3+1/(2*X), 0.05], [0.02, 0.27, 0.53]):
            J = len(centers)
            phase = np.pi * np.outer(centers,h)
            coeff = tri * np.prod(np.cos(phase)**2, axis=0)
            norm = 1/X + 2*coeff.sum()
            assert norm >= 2**(-J)-1e-12
            assert min((1/X + 2*np.cos(2*phase)@coeff)/norm) >= 0.5-1e-12
            for steps in combinations(range(1,13),4):
                S = list(accumulate(steps,initial=0))
                D = {v-u for u,v in combinations(S,2)}
                if len(D) != 10:
                    continue
                I = np.isin(h,list(D))
                test = (len(S)/X + 2*X*np.dot(coeff,tri*I))/norm
                assert test <= 1+2**J*len(S)/X+1e-12
                if J == 3:
                    # Discrete variant on a 2X grid (no Fourier aliasing).
                    E = np.fft.irfft(np.r_[len(S)/X,tri*I,0],n=2*X)*(2*X)
                    for cut in (0,0.05,0.2):
                        A = np.flatnonzero(E>len(S)/X+cut)
                        if not A.size:
                            continue
                        B = np.unique(np.add.outer(A,A)%(2*X))
                        U = E[A].sum()/2
                        K = B.size/A.size
                        dw = len(S)*A.size/(2*X)
                        assert U**2 <= K*(1+dw)*(1+dw*K)+1e-9
                        sets += 1
                count += 1
    print('kernel / legal sequence checks:',count,'doubling checks:',sets)


def examples():
    # p=1/2 gives rational a. Verify exact Fourier moments and signs.
    for s in (2,4,8,16,64,256,1024):
        X,M,R,N = s**8,s**6,s**2,s**6
        p,a,d = F(1,2),F(1,2*s),F(M,X)
        b = p/X+a/N
        assert d>b and p*(1-F(R,X)) < a*R*(1-F(1,N))
        neg = F(1,X*a)
        assert neg < d and (neg*a*a+a*neg*neg)/(a+neg) == F(1,X)
        moment = p*p*F(2*X*X+1,3*X*X)+a*a*R*F(2*N*N+1,3*N*N)
        # Unshifted cross integral: P sampled at multiples of R.
        moment += 2*p*a*F(2*N*N+1,3*N*N)-X*b*b
        assert abs(moment-F(1,3)) < F(1,s)
        print('s, total, upper bound below d:',s,round(float(moment),7),float(2*d*X*b))
    for s in (3,4,5,6):
        X,N,R = s**8,s**6,s**2
        # 8X uniform samples integrate C² exactly in exact arithmetic.
        def B(h,t):
            t = np.remainder(t+0.5,1)-0.5
            return (np.sinc(h*t)/np.sinc(t))**2
        total = small = 0.
        for i in range(0,8*X,65536):
            t = np.arange(i,min(i+65536,8*X))/(8*X)
            C = 0.5*(B(X,t)-1/X)+(B(N,R*t)-1/N)/(2*s)
            total += (C*C).sum()/8
            small += (C[abs(C)<1/s**2]**2).sum()/8
        exact = (2+X**-2)/12+(2+N**-2)*(1/4+1/(2*s))/3-(1+s)**2/(4*X)
        assert abs(total-exact)<1e-8 and small<=(1+s)/s**2
        print('sample s, total, below d:',s,round(total,7),round(small,7))


kernel_check()
examples()
