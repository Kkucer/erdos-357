"""Finite checks only: phase sign, lag, circle multiplication and exponents."""
from cmath import exp, pi
from fractions import Fraction as F
from math import floor


def e(x):
    return exp(2j * pi * float(x % 1))


def poly(data, theta):
    return sum(z * e(l * theta) for l, z in data.items())


def check():
    peaks = lags = branches = 0
    for Q in (9, 16, 31):
        for a in (F(1, 2), F(19, 23), F(1)):
            for T in (F(-113, 7), F(0), F(Q**2 + 1, 3)):
                data = {l: (1 + e(l**2 * a / 7)) / 2 for l in range(-Q, 2 * Q)}
                g = {l: z * e(-l * a * T) for l, z in data.items()}
                size = 8 * Q + 1
                mu = [abs(poly(g, F(k, size)))**2 / (size * Q) for k in range(size)]
                for r in (1, 2, 3):
                    for j in (-2, -1, 1, 2):
                        h = j * r
                        fourier = sum(w * e(F(k*h, size)) for k, w in enumerate(mu))
                        lag = sum(z * g.get(l+h, 0j).conjugate() for l, z in g.items()) / Q
                        assert abs(fourier - lag) < 1e-10
                        lags += 1
                    t = F(11, 19)
                    for b in range(r):
                        beta = T*a + (t+b)/r
                        theta = T*a - beta
                        assert abs(poly(g, theta) - poly(data, -beta)) < 1e-10
                        assert (theta*r+t) % 1 == 0
                        peaks += 1
                        for p in (3, 5, 7):
                            assert (p*r*beta - p*r*T*a - p*t) % 1 == 0
                            branches += 1
    # R' <= Q^(7/3+.03) up to a fixed factor. Differences of order d < Q^.25.
    hi, lo, D = F('2.4'), F('.94'), F('.25')
    assert F(7, 3) + F('.03') < hi
    loss = max(-D, (D+hi-3)/2, (1-D-lo)/2)
    assert loss/2 == F('-.0475') and loss/2+F('.02') < 0
    # Exact measure of a linear phase on an interval via a primitive.
    def primitive(x, w):
        return floor(x)*w + min(x % 1, w)
    caps = 0
    for i in range(-30, 31):
        for v in (F(1, 11), F(1, 31)):
            for length in (F(1, 3), F(7, 5), F(1021, 2)):
                x = F(i, 7)
                assert primitive(x+length, v)-primitive(x, v) <= (length+2)*v
                caps += 1
    print('peak signs', peaks, 'lags', lags, 'branches', branches,
          'period bounds', caps, 'multiplier exponent', loss/2)


def fejer_and_weights():
    # Directly integrate the trigonometric polynomial by non-aliasing DFT.
    from itertools import combinations, accumulate
    cases = shifts = 0
    for seq in combinations(range(8, 17), 4):
        S = [0, *accumulate(seq)]
        diff = {S[j]-S[i] for i, j in combinations(range(len(S)), 2)}
        if len(diff) != 10:
            continue
        X = 64
        d = len(S) / X
        grid = 2*X+1
        def weight(h, k):
            return max(0, 1-abs(h)/k)
        values = [d+2*sum(weight(h,X)*e(F(t*h,grid)).real for h in diff)/X for t in range(grid)]
        assert min(values) >= -1e-10
        for L in (2, 4, 8):
            Y = X//L
            center = F(3, 17)
            kernel = [abs(sum(e(j*(center-F(t,grid))) for j in range(Y)))**2/Y for t in range(grid)]
            lhs = L*sum(x*y for x,y in zip(values,kernel))/grid
            rhs = L*d + 2*sum(weight(h,X)*weight(h,Y)*e(h*center).real for h in diff)/Y
            cy = 2*sum(weight(h,Y)*e(h*center).real for h in diff)/Y
            assert abs(lhs-rhs) < 1e-10 and abs(rhs-L*d-cy) <= 1/L+1e-10
            cases += 1
        def W(i,j):
            if not 0 <= i < j < len(S) or S[j]-S[i] > X:
                return 0
            return e(F(2*i+3*j, 7))
        var = sum(abs(W(i+1,j)-W(i,j)) for i in range(-1,len(S)) for j in range(len(S)))
        for t in (1, 2, 3):
            err = sum(abs(W(i+t,j)-W(i,j)) for i in range(-t,len(S)) for j in range(len(S)))
            assert err <= t*var+1e-10
            shifts += 1
    print('Fejer identities', cases, 'weighted rank shifts', shifts)


if __name__ == '__main__':
    check()
    fejer_and_weights()
