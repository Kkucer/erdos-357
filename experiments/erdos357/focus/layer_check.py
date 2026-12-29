"""Exact small tests for W4, including unequal classes and shared endpoints."""
from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, combinations, product
from math import isqrt
from random import Random


def check(n, lookup, shifts, labels, coord, stats):
    size = Counter(labels)
    k, r = len(shifts), len(size)
    records = {d: {p: lookup[x+d] for x, p in lookup.items() if x+d in lookup}
               for d in shifts}
    mass = Counter((p, labels[out[coord]]) for table in records.values()
                   for p, out in table.items())
    numerator = sum(Q(w*w, size[c]) for (_, c), w in mass.items())
    cost = numerator/(n*k*k)
    extra = min(Q(1, min(size.values())), Q(n, k), Q(r, isqrt(k)))
    if max(shifts)-min(shifts) < min(lookup):
        extra = 0
    assert cost <= 1+Q(r, k)+extra
    for d, e in combinations(shifts, 2):
        counts = Counter()
        special = Counter()
        for p in records[d].keys() & records[e].keys():
            a, b = records[d][p], records[e][p]
            c = labels[a[coord]]
            if c != labels[b[coord]]:
                continue
            if a[1-coord] == b[1-coord]:
                special[c] += 1
            else:
                counts[c] += 1
        assert len(special) <= 1 and sum(special.values()) <= n
        assert all(w <= size[c]**2 for c, w in counts.items())
        stats['special'] += sum(special.values())
        stats['pairs'] += 1
    stats['cases'] += 1
    stats['unequal'] += int(max(size.values()) > min(size.values())+1)


if __name__ == '__main__':
    rng = Random(357)
    totals = Counter()
    for a in combinations(range(1, 13), 5):
        s = list(accumulate(a, initial=0))
        n = len(s)
        lookup = {s[j]-s[i]: (i, j) for i, j in combinations(range(n), 2)}
        if len(lookup) != n*(n-1)//2:
            continue
        totals['legal'] += 1
        labels = [tuple(range(n)), (0,)*n, (0, 1, 0, 0, 0, 0),
                  tuple(rng.randrange(3) for _ in s)]
        samples = [range(a[0]), (-a[1], 0, a[0], a[2]), rng.sample(range(-12, 13), 7)]
        for D, cells, endpoint in product(samples, labels, (0, 1)):
            check(n, lookup, D, cells, endpoint, totals)
    print('LAYER_OK', dict(totals))
