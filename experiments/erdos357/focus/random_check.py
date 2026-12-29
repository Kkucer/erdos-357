"""Formal-slot templates and exact minors in random_far.md (stdlib only)."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def row(**kw):
    return tuple(kw.get(x, 0) for x in 'iwujkzv')


def combine(*terms):
    return tuple(sum(c * v[i] for c, v in terms) for i in range(7))


def fold(v):
    return v[:3] + (v[3]+v[4], 0) + v[5:]


def templates():
    A, B = row(i=1, v=1, j=-1, u=-1), row(i=1, z=1, k=-1, w=-1)
    E = {s: row(**{s: 1}) for s in 'iwujkzv'}
    counts = Counter()
    for sign in (-1, 1):
        targets = ([t for t in combinations(E, 2) if t != ('j','k')]
                   if sign == -1 else ['iv', 'uj', 'iz', 'wk'])
        pairs = (list(combinations('iwujzv', 2)) if sign == -1 else
                 list(product('iwu', 'jzv')))
        for (x,y), (X,Y) in product(targets, pairs):
            r = combine((1,E[Y]), (sign,E[X]), (-1,E[y]), (-sign,E[x]))
            lam, mu = r[-1], r[-2]
            rem = combine((1,r), (-lam,A), (-mu,B))
            if any(fold(rem)):
                continue
            l = rem[4]
            assert rem == combine((l,E['k']), (-l,E['j']))
            if 'j' not in (X,Y) and l:
                kind = 'first order'
            else:
                t = -l if Y == 'j' else -sign*l
                if t not in (0,1):
                    kind = 'second order'
                elif lam+mu:
                    kind = 'constant'
                else:
                    assert not lam and not mu
                    assert (x,y) == tuple('k' if s == 'j' and t else s for s in (X,Y))
                    kind = 'identical'
            counts[('difference' if sign < 0 else 'sum',kind)] += 1
    print('templates', dict(counts))


def det(mat):
    a = [list(map(F, r)) for r in mat]
    val = F(1)
    for i in range(len(a)):
        j = next(j for j in range(i,len(a)) if a[j][i])
        if j != i:
            val = -val
            a[i], a[j] = a[j], a[i]
        val *= a[i][i]
        for r in a[i+1:]:
            scale = r[i]/a[i][i]
            for k in range(i,len(a)):
                r[k] -= scale*a[i][k]
    return val


def minors():
    count = 0
    for sizes in product((1,2), (1,2), (1,2), (2,3,4), (1,2), (1,2)):
        groups = [[10*(i+1)+t for t in range(d)] for i,d in enumerate(sizes)]
        mat = []
        for group in groups:
            rows = [[F(x**j) for j in range(1,sum(sizes)+1)] for x in group]
            for k in range(len(group)):
                mat.append(rows[0])
                rows = [[(b-a)/(group[t+k+1]-group[t]) for a,b in zip(r,s)]
                        for t,(r,s) in enumerate(zip(rows,rows[1:]))]
        assert det(mat) == (prod(x for g in groups for x in g) *
                            prod(y-x for g,h in combinations(groups,2) for x,y in product(g,h)))
        count += 1
    print('Newton determinants', count)


if __name__ == '__main__':
    templates()
    minors()
    print('RANDOM_FAR_IDENTITIES_OK')
