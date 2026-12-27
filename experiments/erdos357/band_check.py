"""Exact path counts; no expansion of the repeated words."""
from collections import Counter
from itertools import product


def band(n):
    # Within this strip max/min < 2, so the original walk never freezes.
    counts = Counter({2*n: 1})
    depth = n*n//10
    for _ in range(depth):
        new = Counter()
        for x, mass in counts.items():
            for y in (x-1, x+1):
                if 77*n <= 50*y <= 120*n:
                    new[y] += mass
        counts = new
    good = sum(m for x, m in counts.items() if 50*x <= 83*n)
    assert 100000*good >= 1 << depth
    return depth, (1000000*good) >> depth


def delayed(n):
    # Count only paths which still satisfy the strict ratio condition.
    counts = Counter({(2*n,)*3: 1})
    best = 0
    for t in range(1, n**4+1):
        new = Counter()
        for (x, lo, hi), mass in counts.items():
            for y in (x-1, x+1):
                a, b = min(lo, y), max(hi, y)
                if b < 2*a:
                    new[y, a, b] += mass
        counts = new
        dense = sum(m for (x, _, _), m in counts.items() if x < 2*n)
        best = max(best, dense << (n**4-t))
    den = 1 << (n**4)
    assert n*n*sum(counts.values()) <= 4*den
    # Last group's peak plus the terminal contributions from earlier groups.
    peak = best + (n-1)*dense
    assert n*peak <= (n+4)*den
    return 1000000*peak//(n*den)


def projections():
    checked = 0
    for u, v in ((19, 17), (23, 17), (43, 19)):
        for x, y in product(range(1, 101), repeat=2):
            # [3/2,3] on both sides, including the critical ratio two.
            if max(3*u*x, 3*v*y) <= min(6*u*x, 6*v*y):
                assert (2*u-1)*y > u*x
                checked += 1
    return checked


if __name__ == '__main__':
    for n in (40, 80, 160, 200):
        print('n, depth, good ppm:', n, *band(n))
    for n in (2, 4, 8):
        print('n, delayed peak ppm:', n, delayed(n))
    print('projection comparisons:', projections())
