"""Finite arithmetic checks for report.md; run with python3 -B."""
from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, combinations, product
from math import gcd, isqrt, prod


def collision_ratio(points, q):
    counts = Counter(x % q for x in points)
    return F(q * sum(c * c for c in counts.values()), len(points) ** 2)


def sieve():
    legal = trials = 0
    for m in range(1, 11):
        for steps in combinations(range(1, 11), m):
            marks = list(accumulate(steps, initial=0))
            if len({y - x for x, y in combinations(marks, 2)}) != m * (m + 1) // 2:
                continue
            legal += 1
            for split, primes, h in product(range(1, m + 2), [(), (2,), (2, 3), (3, 5)], [1, 4, 10]):
                q = prod(primes)
                lhs = F(0)
                for group in [marks[:split], marks[split:]]:
                    if not group:
                        continue
                    c = collision_ratio(group, q)
                    assert c >= 1 + sum(collision_ratio(group, p) - 1 for p in primes)
                    lhs += c * len(group) ** 2 / (group[-1] - group[0] + q * h)
                assert lhs <= 1 + F(m, h)
                trials += 1
    return legal, trials


def quadratic():
    pool = [3, 5, 7, 11, 13]
    trials = 0
    for d, a in product([1, 3, 15, 77], [1, 5, -7, 39]):
        b = sum(d * a % p == 0 for p in pool)
        powers = []
        for primes in combinations(pool, 2):
            q = prod(primes)
            image = {(a * x * x + 17 * x - 5) % q for x in range(q)}
            count = sum(d * s % q in image for s in range(q))
            z = sum(d * a % p == 0 for p in primes)
            assert count <= prod(p if d * a % p == 0 else (p + 1) // 2 for p in primes)
            powers.append(2**z)
            trials += 1
        assert F(sum(powers), len(powers)) <= (1 + F(b, len(pool) - 1)) ** 2
    return trials


def relaxed(m):
    j = m // 2
    floor = lambda i: isqrt(2 * i * i)
    b = 6 * j - 12 + floor(j + 3) - floor(j)
    marks = [b * i + i * i + floor(i) for i in range(m + 1)]
    steps = [y - x for x, y in zip(marks, marks[1:])]
    assert 1 <= steps[0] and steps[-1] <= 5 * m
    assert all(x < y for x, y in zip(steps, steps[1:]))
    assert marks[4] == marks[j + 3] - marks[j]
    return m, b, marks[4]


def composite():
    worst = F(0)
    trials = 0
    for k in [16, 60, 180, 420]:
        marks = [292 * i + i * i + isqrt(2 * i * i) for i in range(7, 7 + k)]
        for q in range(1, k + 1):
            total = 0
            for h in range(1, k + 1):
                d = gcd(h, q)
                u = isqrt(2 * h * h)
                if u % d == 0 or (u + 1) % d == 0:
                    total += d
            c = collision_ratio(marks, q)
            assert c <= F(q + 12 * total, k)
            worst = max(worst, c)
            trials += 1
    return trials, worst


if __name__ == '__main__':
    print('legal, D1/D2 tests:', sieve())
    print('quadratic tests:', quadratic())
    print('m, b, equal sum:', [relaxed(m) for m in [10, 100, 1000, 10000]])
    print('moduli tested, max C:', composite())
