"""Exact arithmetic tests of the two orientations and trace expansion in W12."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import accumulate, combinations, product


def mul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def conj(z):
    return z[0], -z[1]


def run(steps, sig, h, stats):
    S = list(accumulate(steps, initial=0))
    n = steps[-1]
    I, J = range(1, 4), range(4, 7)
    L, R = (J, I) if sig == 1 else (I, J)
    e = {l: sig*(S[l+h]-S[l]) for l in L}
    assert len(set(e.values())) == len(L)
    # Build a row kernel from exact quarter-turn phases and nonconstant weights.
    F = {}
    for l, r in product(L, R):
        X = sig*(S[l]-S[r])
        left = r - (sig == 1)
        A = S[left+1]-S[left]
        for d in range(A):
            x = X+d
            s = S[l]-sig*x
            if sig == 1:
                assert S[left] < s <= S[left+1]
            else:
                assert S[left] <= s < S[left+1]
            phase = -sig*(left+Q(s-S[left], A)) % 1
            assert phase == Q(d, A)
            assert (l, x) not in F
            for D in range(steps[0]-1):
                for H in range(1, steps[0]-D):
                    assert (D < d <= D+H) == (Q(D, A) < phase <= Q(D+H, A))
                    stats['arcs'] += 1
            F[l, x] = mul(((r+l) % 3, 1-r), ((1, 0), (0, 1), (-1, 0), (0, -1))[int(4*phase)])
    cols = defaultdict(list)
    for (l, x), z in F.items():
        cols[x+e[l]].append((x, z))
    gram = defaultdict(lambda: [0, 0])
    for col in cols.values():
        for (x, z), (xp, w) in product(col, repeat=2):
            t = mul(z, conj(w))
            for a in (0, 1):
                gram[x, xp][a] += t[a]
    full = sum(a*a+b*b for a, b in gram.values())
    blocks = sum(a*a+b*b for (x, xp), (a, b) in gram.items() if x//n == xp//n)
    stats['strict'] += blocks < full
    assert 0 < blocks <= full
    check = [[0, 0], [0, 0]]
    sums = {x for l, x in F}
    for i, j, k, t in product(L, repeat=4):
        if e[i]-e[j] != e[t]-e[k]:
            continue
        for x in sums:
            xp = x+e[i]-e[j]
            if not all(p in F for p in ((i, x), (j, xp), (k, xp), (t, x))):
                continue
            z = mul(mul(F[i, x], conj(F[j, xp])), mul(F[k, xp], conj(F[t, x])))
            stats['products'] += 1
            stats['mixed'] += len({i, j, k, t}) >= 3
            for a in (0, 1):
                check[0][a] += z[a]
                if x//n == xp//n:
                    check[1][a] += z[a]
    assert check == [[full, 0], [blocks, 0]]
    stats['cases'] += 1


if __name__ == '__main__':
    totals = Counter()
    for a in combinations(range(4, 15), 8):
        for sign, h in product((1, -1), (1, 2)):
            run(a, sign, h, totals)
    assert totals['mixed'] and totals['strict']
    print('POWER_OK', dict(totals))
