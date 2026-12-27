"""First-row internal singleton/pair congruence; six cyclically shifted rows."""
from itertools import combinations


def valid(a, full):
    sums = {}
    for r in range(1, len(a) + 1):
        for i in range(len(a) + 1 - r):
            s = sum(a[i:i+r])
            if s in sums and (full or r - sums[s] <= 1):
                return False
            sums[s] = r
    return True


def extend(m, b, a, shifts, full):
    if not valid(a, full):
        return None
    if len(shifts) == 6:
        return m, b, shifts, a
    for h in range(m):
        row = sorted((x+h-1) % m + 1 for x in b)
        c = tuple(len(shifts)*m + y for y in row)
        result = extend(m, b, a+c, shifts+(h,), full)
        if result:
            return result


def first(full):
    for m in range(2, 7):
        for p in range(2, m+1):
            for b in combinations(range(1, m+1), p):
                if any((x+y-z) % m == 0 for x, y in zip(b, b[1:]) for z in b):
                    result = extend(m, b, b, (0,), full)
                    if result:
                        return result


if __name__ == '__main__':
    for full in (False, True):
        print('full' if full else 'F1', first(full))
