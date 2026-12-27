"""Reproduce the missing-row examples and independently check shifted sums."""
from itertools import combinations, accumulate
from math import gcd


def audit(m, rows, b):
    a = [m*t + x for t in rows for x in b]
    prefix = list(accumulate(a, initial=0))
    sums = [y-x for x, y in combinations(prefix, 2)]
    p, S = len(b), sum(b)
    whole, shifted = {}, {}
    for d in range(1, len(rows)+1):
        for i in range(len(rows)+1-d):
            w = m*p*sum(rows[i:i+d]) + d*S
            assert w == prefix[(i+d)*p] - prefix[i*p]
            whole.setdefault(w, set()).add(d)
            if i+d < len(rows):
                for x in range(p+1):
                    y = w + m*x*(rows[i+d]-rows[i])
                    assert y == prefix[(i+d)*p+x] - prefix[i*p+x]
                    shifted.setdefault(y, set()).add(d)
    full = len(sums) == len(set(sums))
    ok = all(len(ds) == 1 for ds in whole.values())
    if m//gcd(m,S) >= len(rows):
        assert ok
    hits = {s: sorted(ds) for s, ds in shifted.items() if len(ds)>1}
    assert not full or (ok and not hits)
    return full, ok, hits


def examples():
    for alt in (True, False):
        for T in range(6, 10):
            for rows in combinations(range(T, 2*T), 4):
                gaps = [b-a for a, b in zip(rows, rows[1:])]
                if min(gaps)<2 or (max(gaps)!=2 if alt else len(set(gaps))<2):
                    continue
                found = next(((m,b) for m in range(2,11)
                              for b in combinations(range(1,m+1),2)
                              if audit(m, rows, b)[0]), None)
                if found:
                    yield T, rows, found
                    break
            else:
                continue
            break


if __name__ == '__main__':
    print('valid examples:', list(examples()))
    count = missed = 0
    for rows in combinations(range(10,20), 7):
        for m in range(2,7):
            for p in range(2,m+1):
                for b in combinations(range(1,m+1),p):
                    full, ok, hits = audit(m, rows, b)
                    count += 1
                    if ok and hits:
                        if not missed:
                            print('whole-only misses:', rows, m, b, hits)
                        missed += 1
    print('checked:', count, 'whole-only misses detected by shifts:', missed)
