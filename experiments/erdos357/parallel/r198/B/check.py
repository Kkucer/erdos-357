"""Small finite checks only; the asymptotic thresholds are not tested."""
from collections import Counter
from itertools import accumulate, combinations, product
from random import Random


def test(a, b):
    n = a[-1]
    p = list(accumulate(a, initial=0))
    I, J = range(b, 2*b), range(5*b, 6*b)
    pairs = []
    for (i, ii), (j, jj) in product(combinations(I, 2), combinations(J, 2)):
        r, s = ii-i, jj-j
        k = (p[jj]-p[j]) - (p[ii]-p[i])
        assert k == (p[jj]-p[ii]) - (p[j]-p[i])
        if abs(k) < b:
            assert r > s and s*n >= b*r-abs(k) and n*(r-s) >= 3*b*s-abs(k)
            pairs.append((r, k))
    counts = 0
    for t in range(1, b):
        f, g = [Counter(p[v]-p[u] for u, v in combinations(P, 2) if v-u <= t)
                for P in (I, J)]
        F, G = sum(z*z for z in f.values()), sum(z*z for z in g.values())
        ks = Counter(k for r, k in pairs if r <= t)
        for k in range(1-b, b):
            assert ks[k] == sum(z*g[v+k] for v, z in f.items())
            assert ks[k]**2 <= F*G
            counts += 1
        for V in range(1, b//2+1):
            N = sum(z for k, z in ks.items() if abs(k) <= V)
            assert N <= b*t*t + 4*n*t*V
            if F+G <= sum(f.values())+sum(g.values())+n*t:
                assert N <= 6*n*t*V
    return len(pairs), counts


def cuts(b, L, K):
    # a_i=i. Require both signs and separation in each rank coordinate.
    p = [i*(i+1)//2 for i in range(8*b+1)]
    bins = {}
    for i, j in product(range(b, 2*b), range(5*b, 6*b)):
        X = p[j]-p[i]
        for B in (L, K):
            bins.setdefault((B, X//B), []).append((i, j, X))
    triples = both = 0
    example = None
    for (B, _), chain in bins.items():
        assert all(i < u and j < v for (i, j, _), (u, v, _) in zip(chain, chain[1:]))
        if B != L:
            continue
        for (i, j, X), (ii, jj, Z) in zip(chain, chain[1:]):
            if Z == X:
                continue
            opts = {1: [], -1: []}
            for u, v, Y in bins[K, X//K]:
                if i < u < ii and abs(Y-X) >= 2*L:
                    assert j < v < jj
                    k1, k2 = p[v]-p[j]-p[u]+p[i], p[jj]-p[v]-p[ii]+p[u]
                    assert (k1, k2) == (Y-X, Z-Y) and k1*k2 < 0 and k1+k2 == Z-X
                    assert u-i > v-j and ii-u > jj-v
                    opts[1 if k1 > 0 else -1].append((u, v, k1, k2))
                    triples += 1
            for y, w in product(opts[1], opts[-1]):
                if abs(y[1]-w[1]) >= 2:
                    both += 1
                    if example is None:
                        example = (i, j, ii, jj, Z-X, y, w)
                    break
    return triples, both, example


if __name__ == '__main__':
    rng = Random(357198)
    results = []
    for b in (4, 7, 12):
        m = 8*b
        for c in (0, m*m):
            results.append(test(list(range(c+1, c+m+1)), b))
        for _ in range(8):
            results.append(test(sorted(rng.sample(range(1, 2*m+1), m)), b))
    print('sequences, near pairs, shift checks:', len(results), *map(sum, zip(*results)))
    print('cuts, both signs, example:', cuts(64, 3, 32))
