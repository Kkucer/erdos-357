"""Integer checks for the label construction, including collisions of multiples."""
from math import isqrt
from random import Random


def check(L, U, V, seed):
    assert isqrt(L) <= U < V < L
    gen = Random(seed)
    spf = list(range(L + 1))
    for p in range(2, isqrt(L) + 1):
        if spf[p] == p:
            for n in range(p*p, L + 1, p):
                if spf[n] == n:
                    spf[n] = p
    r = list(range(L + 1))
    groups = {}
    products = set()
    moved = rejected = 0
    for p in range(U + 1, L + 1):
        if spf[p] != p:
            continue
        if p <= V:
            # Narrower than tau, using the same permutation rule.
            groups.setdefault(p // max(1, U//210), []).append(p)
            continue
        # Always try p itself last; if previous choices block the whole
        # interval this finite test fails, independently of asymptotics.
        candidates = list(range(p+1, p + p//200 + 1))
        gen.shuffle(candidates)
        for j in candidates + [p]:
            block = {k*j for k in range(1, L//p+1)}
            if block.isdisjoint(products):
                r[p] = j
                products.update(block)
                break
            rejected += 1
        else:
            raise AssertionError((L, p))
    for group in groups.values():
        for p, j in zip(group, reversed(group)):
            r[p] = j
            moved += (p != j)
    e = [0]*(L+1)
    seen = set()
    for n in range(1, L+1):
        p = spf[n]
        if p != n:
            r[n] = r[p]*r[n//p]
        e[n] = int(p > V) if p == n else e[n//p] + e[p]
        assert e[n] <= 1 and (e[n], r[n]) not in seen
        assert 200*r[n] <= 201*n and 200*n <= 201*r[n]
        seen.add((e[n], r[n]))
    assert sum(e) == len(products)
    # Test all admissible pairs at smaller sizes. Within the same class,
    # |log(r(t)/r(u))| >= |r(t)-r(u)|/max(r(t),r(u)).
    pairs = 0
    if L <= 5000:
        for t in range(2, L+1):
            for u in range(25*t//28+1, t):
                pairs += 1
                hi, lo = max(r[t], r[u]), min(r[t], r[u])
                if e[t] == e[u]:
                    assert 10000*t*(hi-lo) > 9004*hi
                else:
                    # |log(hi/lo)| <= (hi-lo)/lo
                    assert t*(2496*lo-10000*(hi-lo)) > 9000*lo
    return moved, len(products), rejected, pairs


if __name__ == '__main__':
    for config in [(4800, 1100, 1850, 357), (60000, 5500, 18000, 95)]:
        print('LABEL_CHECK', config, check(*config))
