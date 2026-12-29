"""Direct double hits vs. relabeling by e_j; exact four-cell bound in W7."""
from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, combinations, product


def test(a, totals):
    S = list(accumulate(a, initial=0))
    N = len(S)
    if len({y-x for x, y in combinations(S, 2)}) != N*(N-1)//2:
        return
    totals['legal'] += 1
    I, J = range(N//2), range(N//2, N)
    X = {(i, j): S[j]-S[i] for i, j in product(I, J)}
    loc = {x: p for p, x in X.items()}
    for D, h in product((range(1, a[0]+1), range(1-a[0], 1), range(0, a[0], 2)), (1, 2)):
        shifts = {S[j+h]-S[j]: j for j in J if j+h in J}
        assert len(shifts) == len(J)-h
        direct = {(i, j, d, *loc[x+d], *loc[X[i, j+h]+d])
                  for (i, j), x in X.items() for d in D if j+h in J
                  and x+d in loc and X[i, j+h]+d in loc}
        origin = {S[i]-d: (i, d) for i, d in product(I, D)}
        assert len(origin) == len(I)*len(D)
        changed = set()
        for e, j in shifts.items():
            for x, (u, v) in loc.items():
                if x+e not in loc or S[j]-x not in origin:
                    continue
                i, d = origin[S[j]-x]
                changed.add((i, j, d, u, v, *loc[x+e]))
        assert direct == changed
        assert len({(j, u, w) for i, j, d, u, v, w, z in direct}) == len(direct)
        totals['records'] += len(direct)
        totals['nonzero'] += sum(d != 0 for i, j, d, u, v, w, z in direct)
        for r in (1, 2, 3):
            sizes = Counter(x % r for x in range(N))
            for A, K in Counter(j % r for j in shifts.values()).items():
                for slot in (5, 6):
                    T = Counter((p[3] % r, p[4] % r, p[slot] % r)
                                for p in direct if p[1] % r == A)
                    value = sum(Q(t*t, N*sizes[B]*sizes[C]*sizes[F])
                                for (B, C, F), t in T.items())
                    assert value <= K*K*(1+Q(1, min(sizes.values()))+Q(r, K))
                    totals['bounds'] += 1


if __name__ == '__main__':
    totals = Counter()
    for steps in combinations(range(3, 19), 7):
        test(steps, totals)
    assert totals['nonzero'] > 0
    print('DOUBLE_LAYER_OK', dict(totals))
