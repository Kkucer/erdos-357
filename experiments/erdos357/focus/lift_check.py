"""Finite checks of the prescribed-context splice and residue budget (U12-U13)."""
from itertools import combinations, product
from math import prod
from random import Random


def prefixes(a):
    s = [0]
    for x in a:
        assert x > 0
        s.append(s[-1]+x)
    assert all(x < y for x, y in zip(a, a[1:]))
    assert len({y-x for x, y in combinations(s, 2)}) == len(a)*(len(a)+1)//2
    return s


def residue_test(q, b, c):
    values = range(-b, b+1)
    sets = [s for size in range(1, 2*b+2) for s in combinations(values, size)]
    r = (c+1)//2
    best, safe = 0, 0
    for L in product(sets, repeat=q):
        diffs = {((y-x) % q, v-u) for x, a in enumerate(L) for y, d in enumerate(L)
                 for u in a for v in d}
        if len({(c*s+z) % (c*q) for s, z in diffs}) != len(diffs):
            continue
        safe += 1
        size = prod(map(len, L))
        assert size <= r**q
        if c <= 3:
            assert max(map(len, L)) <= r
        best = max(best, size)
    return safe, best


def splice(rng, q, h, d):
    # All indices in the local patch are prefix ranks; step a_i is stored at i.
    gap = 2*h+4
    i = h+2
    j, k, l = i+gap+1, i+2*gap+1, i+3*gap+1
    centres = [i, j, k, l]
    s = l+h+1
    req = [rng.randrange(q) for _ in range(3)]
    req.append((req[1]-req[0]+req[2]-d) % q)
    slope = [rng.randrange(q) for _ in centres]
    z = [0]*(s+1)
    group = list(range(s+1))
    for p, residue, step in zip(centres, req, slope):
        z[p] = step
        for b in range(1, h+1):
            z[p-b] = z[p-b+1]-rng.randint(1, 10)
            z[p+b] = z[p+b-1]+rng.randint(1, 10)
            group[p-b] = group[p+b] = p
        z[p-h-1] = (residue-sum(z[:p+1])) % q

    def F(a):
        return sum(a[i+1:j+1])-sum(a[k+1:l+1])

    assert (d-F(z)) % q == 0
    z[i+h+1] += d-F(z)
    # Construct a generic strictly increasing vector of group heights with F=0.
    # Start with an increasing vector near zero; F(1)=1 so subtract F everywhere.
    def heights(scale):
        noise = {p: rng.randrange(scale) for p in set(group)}
        a = [2*scale*p+noise[p] for p in group]
        offset = F(a)
        return [0]+[x-offset for x in a[1:]]

    t = heights(10**11)
    c = [q*10000*x+y for x, y in zip(t, z)]
    assert F(c) == d
    prefixes(c[1:])
    L = q*(2*sum(c)+1)
    w = heights(10**9)
    middle = [L*x+y for x, y in zip(w, c)]
    left = [1 << t for t in range(12)]
    right = [1 << t for t in range(60, 74)]
    prefixes(left+right)
    a = [L*x for x in left]+middle[1:]+[L*x for x in right]
    S = prefixes(a)
    assert F(middle) == d
    for p, residue, step in zip(centres, req, slope):
        assert S[len(left)+p] % q == residue
        assert middle[p] % q == step
        for t in range(p-h, p+h):
            assert middle[t+1]-middle[t] == z[t+1]-z[t]
    return len(a)*(len(a)+1)//2


def staircase(k, u, q):
    def endpoints(x):
        t, j = divmod(x, q)
        start = (k+u-1)*x+(k-u)*(t+int(j > 0))
        return start, start+(u if j else k)-1

    period = (k+u-1)*q+k-u
    previous = k-1  # the zero-difference class fills [1-k, k-1]
    for d in range(1, 3*q+1):
        diffs = set()
        for x in range(q):
            a, b = endpoints(x)
            c, e = endpoints(x+d)
            diffs.update(range(c-b, e-a+1))
        assert min(diffs) == previous+1
        assert len(diffs) == (k+u-1 if d % q else 2*k-1)
        previous = max(diffs)
        if d == q:
            assert previous == period+k-1
    return 3*q


if __name__ == '__main__':
    rng = Random(357)
    checks = [splice(rng, q, h, d) for q in range(1, 9) for h in range(1, 5)
              for d in range(-8, 9) if d]
    print('SPLICE_OK', len(checks), sum(checks))
    for q, b in [(4, 1), (3, 2)]:
        print('RESIDUE_OK', q, b, [residue_test(q, b, c) for c in range(1, 6)])
    tests = [staircase(k, u, q) for k in range(1, 16) for u in range(1, k+1)
             for q in range(1, 25)]
    print('STAIRCASE_OK', len(tests), sum(tests))
