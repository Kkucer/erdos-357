"""Finite exact checks for (A3), (N2), triangular jumps and (F2)–(F4)."""
from fractions import Fraction as Q
from math import gcd, lcm
from random import Random


def sums(xs):
    out = [0]
    for x in xs:
        out.append(out[-1] + x)
    return out


def test_orbit(rng, den):
    # Rational rotations only test identities, not irrational orbit density.
    p = rng.randrange(1, den)
    assert gcd(p, den) == 1
    a = Q(rng.randrange(-4, 5), rng.randrange(1, 7))
    r = a.denominator * rng.choice([-2, -1, 1, 2])
    m0 = lcm(abs(r), a.denominator)
    alpha = a + Q(p, den*r)
    rho = Q(p, den)
    v = rng.choice([7, 11, 13, 17, 19])
    N = int(v / rho)
    z = Q(rng.randrange(den), den)
    start = rng.randrange(den)
    # Use a positive periodic coding of density rho for the positional tests.
    bits = [1]*p + [0]*(den-p)
    rng.shuffle(bits)
    X = [bits[(i+start) % den] for i in range((v+5)*den)]
    S = sums(X)
    L = [i for i, bit in enumerate(X) if bit]
    D = [s*den-i*p for i, s in enumerate(S)]
    B = sums(D)
    R = []
    for x in range(v+2):
        BN = B[x+N+1]-B[x+1]-N*D[x]
        R.append(BN+N*D[x])
        W = sum(L[S[x]:S[x]+v])
        q, j = divmod(W, v)
        rr = a.denominator * (j*pow(a.denominator, -1, v) % v)
        projected = z+q*alpha+(alpha-a)*j/v-a*((rr-j)//v)
        F = W-v*S[x]/rho
        assert (m0*(projected-z-(alpha-a)*F/v)) % 1 == 0
        err = W-(v*(x+N)-Q(p*N*(N+1), 2*den)-Q(BN, den))
        assert F == v*N-Q(p*N*(N+1), 2*den)-Q(R[x], den)+(N-v/rho)*Q(D[x], den)+err
        assert err == sum(abs(l-x-N) for l in L[min(S[x]+v,S[x+N]):max(S[x]+v,S[x+N])])
    for x in range(v):
        assert R[x+1]-R[x] == D[x+N+1]-D[x+1]
        assert R[x+2]-2*R[x+1]+R[x] == den*(X[x+N+1]-X[x+1])
    # Polynomial form of the finite Fourier summation with its boundary terms.
    u = Q(rng.randrange(1, 8), 9)
    lhs = sum((R[x+2]-2*R[x+1]+R[x])*u**(x+2) for x in range(v))
    edge = (2*u-1)*R[0]-u*R[1]+(1-2*u)*u**v*R[v]+u**(v+1)*R[v+1]
    assert lhs == (1-u)**2*sum(R[x]*u**x for x in range(v))+edge
    return v


def test_jumps(rng, den):
    # Record every discontinuity on a cyclic grid, including coincident ones.
    X = [rng.randrange(2) for _ in range(den)]
    step = rng.randrange(1, den)
    h = rng.randrange(1, 3*den)
    jumps = [X[i]-X[i-1] for i in range(den)]
    weights = [min(d, 2*h-d) for d in range(2*h)]
    assert sum(weights) == h*h
    values = []
    for x in range(den):
        seq = [X[(x+d*step) % den] for d in range(2*h)]
        tri = sums(sums(seq)[1:])
        values.append(tri[2*h]-2*tri[h])
    for x in range(den):
        assert values[x]-values[x-1] == sum(w*jumps[(x+d*step) % den] for d,w in enumerate(weights))
    return den


if __name__ == '__main__':
    rng = Random(357)
    cases = [rng.choice([11, 17, 29, 41, 53]) for _ in range(512)]
    print('ROTATION_IDENTITIES_OK', 'orbit_steps', sum(test_orbit(rng, d) for d in cases),
          'jump_sites', sum(test_jumps(rng, d) for d in cases))
