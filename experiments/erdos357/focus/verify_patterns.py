"""Rational checks for the seven endpoints in obstruction.md. No floats."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import gcd


def add(*vs):
    return tuple(map(sum, zip(*vs)))


def scale(a, v):
    return tuple(a*x for x in v)


def sub(u, v):
    return add(u, scale(-1, v))


def det(u, v):
    return u[0]*v[1] - u[1]*v[0]


def H(m):
    a, t = F(m*m+1, m*m-1), F(2*m, m*m-1)
    assert a*a-t*t == 1 and gcd(t.numerator, t.denominator) == 1
    return (a, t), (t, a)


I, J = (F(1), F(0)), (F(0), F(1))
u, v = H(20)
w, z = H(30)
row = {'i': I, 'j': J, 'u': u, 'v': v, 'w': w, 'z': z}
slots = 'iwujzv'
offset = {'i': (1,0,0,0), 'j': (0,1,0,0), 'u': (1,0,1,0),
          'v': (0,1,1,0), 'w': (1,0,0,1), 'z': (0,1,0,1)}
plateau = {'i': (1150,1160), 'w': (1496,1507), 'u': (1672,1684),
           'j': (5150,5160), 'z': (5238,5249), 'v': (5291,5303)}


def slot(c):
    return 'j' if c == 'k' else c


def rank(c):
    r = row[slot(c)]
    return (*r, r[1] if c in 'kwz' else F(0))


def solve(x, y, s, t):
    # L = row[t] Y - row[s] X = row[y] rank(y) - row[x] rank(x).
    d = det(row[s], row[t])
    assert d
    a, b = row[slot(x)], row[slot(y)]
    m = ((det(a, row[t])/d, -det(b, row[t])/d),
         (-det(row[s], a)/d, det(row[s], b)/d))
    (p, q), (r, l) = m
    assert r*r-p*p == -1 and l*l-q*q == 1 and r*l == p*q
    return tuple(add(scale(g, rank(x)), scale(h, rank(y))) for g, h in m)


def main():
    for c in slots:
        a, t = row[c]
        lo, hi = plateau[c]
        assert lo <= 1150*a+5150*t <= 1160*a+5160*t <= hi
    for x, y in zip(slots, slots[1:]):
        assert plateau[x][1]+16 < plateau[y][0]
    for lo, hi in plateau.values():
        for length in range(2, 7):
            assert (hi+8)*length < 5150 or (lo-8)*length > 5160
    assert gcd(399,899) == 1
    assert pow(40,-1,399) and pow(60,-1,899)
    for m in (20,30):
        c = m*m-1
        for i in range(c):
            j = -(m*m+1)*i*pow(2*m,-1,c) % c
            assert all((a*i+t*j).denominator == 1 for a,t in H(m))
    counts = Counter()
    for x,y in combinations('iwujkzv',2):
        if (x,y)==('j','k'):
            continue
        a,b = slot(x),slot(y)
        assert det(rank(x),rank(y))
        for s,t in combinations(slots,2):
            if sub(offset[t],offset[s]) != sub(offset[b],offset[a]):
                continue
            X,Y = solve(x,y,s,t)
            if (s,t)==(a,b):
                assert (X,Y)==(rank(x),rank(y))
                counts['same'] += 1
                continue
            # Compare to the actual integral points in the selected pair.
            c = s
            assert X[:2] == rank(c)[:2] and Y[:2] == rank(t)[:2]
            dx,dy = X[2]-rank(c)[2],Y[2]-rank(t)[2]
            if dx.denominator != 1 or dy.denominator != 1:
                counts['fractional'] += 1
                print(x+y,'->',s+t,'shifts',str(dx),str(dy))
                continue
            pairs = {('ij','uv'),('iu','jv'),('ik','wz'),('iw','kz')}
            assert any({(rank(x),rank(y)),(X,Y)} ==
                       {(rank(l),rank(r)),(rank(g),rank(h))} for (l,r),(g,h) in pairs)
            counts['shift_d'] += 1
    assert counts == Counter(same=20, shift_d=8, fractional=8)
    print('FOCUS_PATTERNS_OK', counts)


if __name__ == '__main__':
    main()
