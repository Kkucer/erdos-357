"""Numerical phase search, then integer certificates for every rounded endpoint."""
from decimal import Decimal as R, getcontext
from cross_bands_check import exp_prefix

getcontext().prec = 75
p, q = 103, 101
B = R(p*p-q*q)/24


def test(D, sign):
    ell = (D-1)*R(2).ln()
    assert abs(ell-round(ell)) < R('.005')  # L=2 only
    phase = D*(R(p)/q).ln()
    m = round(phase)
    delta = sign*(phase-m)
    assert R('.000025') < delta < R('.00005')
    root = (D*delta/B).sqrt()
    k = round(root)
    t, u = k*p, k*q
    j = m+k*(p-q)//2
    assert 0 < t < j and j+u+255 <= D//10
    exact_phase = D*(((R(t)/D).exp()-1)/((R(u)/D).exp()-1)).ln()
    scaled = t*(exact_phase-j)
    assert abs(scaled-t*(sign*delta+B*k*k/D)) < R('1e-10')
    assert (abs(scaled) < R('.04')) == (sign < 0)
    hits = []
    for x in range(256):
        w = exp_prefix(x+t,D)-exp_prefix(x,D)
        if w == exp_prefix(x+j+u,D)-exp_prefix(x+j,D):
            hits.append((x,w))
    print('D sign k t u j scaled hits first:',D,sign,k,t,u,j,format(scaled,'.9g'),len(hits),hits[:1])
    assert bool(hits) == (sign < 0)


test(1000000000002618313,-1)
test(1000000000001775769,1)
