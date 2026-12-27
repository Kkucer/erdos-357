"""Exact increasing-list search. Intervals are zero-based, half-open."""
import csv
import sys


def search(n, bound, target=None):
    best = ()
    seen = {}
    first = None

    def visit(a, last):
        nonlocal best, first
        j = len(a) + 1
        for x in range(last + 1, n + 1):
            if j + n - x < (target or len(best) + 1):
                break
            b = a + (x,)
            fresh = []
            s = 0
            for i in reversed(range(j)):
                s += b[i]
                for l, r in seen.get(s, ()):
                    if abs((j - i) - (r - l)) <= bound:
                        if first is None:
                            first = (b, (l, r), (i, j), s)
                        break
                else:
                    fresh.append((s, i))
                    continue
                break
            else:
                if j > len(best):
                    best = b
                if target and j == target:
                    return True
                for s, i in fresh:
                    seen.setdefault(s, []).append((i, j))
                if visit(b, x):
                    return True
                for s, i in fresh:
                    seen[s].pop()
        return False

    visit((), 0)
    return best if not target or len(best) == target else None, first


def check(a, n, bound):
    assert all(0 < x <= n for x in a) and tuple(sorted(set(a))) == a
    last = {}
    for r in range(1, len(a) + 1):
        for i in range(len(a) - r + 1):
            s = sum(a[i:i+r])
            assert s not in last or r - last[s] > bound
            last[s] = r


if __name__ == '__main__':
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['n', 'f', 'F4', 'F2', 'F1', 'a', 'a4', 'a2', 'a1'])
    for n in range(1, int(sys.argv[1]) + 1):
        answers = []
        for bound in (n, 4, 2, 1):
            a, conflict = search(n, bound)
            check(a, n, bound)
            if conflict:
                b, (l, r), (i, j), s = conflict
                assert sum(b[l:r]) == s == sum(b[i:j]) and r < j
                assert 0 < abs(r-l-j+i) <= bound
            answers.append(a)
        out.writerow([n, *map(len, answers), *(' '.join(map(str, a)) for a in answers)])
