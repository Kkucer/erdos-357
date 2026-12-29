"""Exact prefix rounding, then all nonempty consecutive sums, round 198C."""

from collections import Counter
from math import factorial, isqrt
from random import Random


def rounded(d, b, kind):
    # exp(z) through degree 18; next term times 2 bounds the tail on [0,.1].
    den = (2*d)**19 * factorial(19)
    coeff = [den // ((2*d)**l * factorial(l)) for l in range(1, 19)]

    def expm1(j):
        val = 0
        for c in reversed(coeff):
            val = (val + c)*j
        return val, 2*j**19

    out = []
    for i in range(d//10 + 1):
        v, e = expm1(2*i)
        p, err = 10*d*d*v, 10*d*d*e
        if kind == 'linear':
            p += b*i*den
        elif kind == 'two':
            w, f = expm1(i)
            p += 2*d*b*w
            err += 2*d*abs(b)*f
        else:
            raise ValueError(kind)
        lo, hi = ((p + sign*err + den//2)//den for sign in (-1, 1))
        assert lo == hi
        out.append(lo)
    return out


def scan(prefix, d):
    s = [p - prefix[0] for p in prefix]
    a = [y-x for x, y in zip(s, s[1:])]
    m = len(a)
    assert 1 <= a[0] and a[-1] <= 12*d and m*130 >= 12*d
    assert all(x < y for x, y in zip(a, a[1:]))
    first, counts, witness = {}, Counter(), None
    for t in range(1, m+1):
        for x in range(m+1-t):
            v = s[x+t]-s[x]
            if v in first and witness is None:
                i, j = first[v]
                witness = (i, j, x, x+t, v)
                assert sum(a[i:j]) == sum(a[x:x+t]) == v
            first.setdefault(v, (x, x+t))
            counts[v] += 1
    assert sum(counts.values()) == m*(m+1)//2
    w40 = {s[x+40]-s[x] for x in range(m+1-40)}
    fixed = sum(s[x+41]-s[x] in w40 for x in range(m+1-41))
    return m*(m+1)//2, len(counts), sum(c*(c-1)//2 for c in counts.values()), fixed, witness


for d in (640, 1280, 2041, 2560, 5120):
    b = isqrt(d)
    rng = Random(d)
    for name, p in [('plain', rounded(d, 0, 'linear')),
                    ('tilt', rounded(d, b, 'linear')),
                    ('mod3', [v+(i % 3)-1 for i, v in enumerate(rounded(d, -b, 'linear'))]),
                    ('bits', [v+(bin(i).count('1') % 2) for i, v in enumerate(rounded(d, b, 'two'))]),
                    ('iid', [v+rng.randrange(-1, 2) for v in rounded(d, -b, 'two')])]:
        if d == 2041 and name == 'tilt':
            assert p[141]-p[100] == p[191]-p[151] == 889562
        print(d, name, *scan(p, d))
