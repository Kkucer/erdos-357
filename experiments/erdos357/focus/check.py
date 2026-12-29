"""Exact comparison of the two counts in FOCUSED_GOAL.md, including labels."""

from collections import Counter, defaultdict
from itertools import accumulate, combinations, product


def direct(s, I, J, d, h):
    by_value = defaultdict(list)
    for i, j in product(I, J):
        by_value[s[j] - s[i]].append((i, j))
    hits = {(i, j): by_value[s[j] - s[i] + d] for i, j in product(I, J)}
    inputs = {(i, j) for (i, j), out in hits.items() if out and hits.get((i, j + h))}
    labels = Counter((i, j, u, v, w, z) for i, j in inputs
                     for u, v in hits[i, j] for w, z in hits[i, j + h])
    return inputs, labels


def via_b(s, I, J, d, h, stats):
    signed = defaultdict(list)
    for v, z in product(J, repeat=2):
        signed[s[z] - s[v]].append((v, z))
    inv = {s[i]: i for i in I}
    labels = Counter()
    for j in J:
        if j + h not in J:
            continue
        for p in range(1 - len(I), len(I)):
            for u in I:
                w = u + p
                if w not in I:
                    continue
                t = s[j + h] - s[j] + s[w] - s[u]
                choices = signed.get(t, ())
                stats['zero'] += t == 0
                stats['ambiguous_nonzero'] += t != 0 and len(choices) > 1
                for v, z in choices:
                    stats['before'] += 1
                    i = inv.get(d + s[j] - s[v] + s[u])
                    if i is not None:
                        labels[i, j, u, v, w, z] += 1
    return labels


def check(a, I, J, d, h, totals):
    assert all(x < y for x, y in zip((0,) + a, a))
    s = tuple(accumulate(a, initial=0))
    legal = len({y - x for x, y in combinations(s, 2)}) == len(a) * (len(a) + 1) // 2
    stats = Counter(cases=1)
    inputs, labels = direct(s, I, J, d, h)
    other = via_b(s, I, J, d, h, stats)
    assert other == labels and all(m == 1 for m in labels.values())
    assert {(i, j) for i, j, *_ in other} == inputs
    stats.update(inputs=len(inputs), labels=len(labels))
    if legal:
        assert len(inputs) == len(labels) and not stats['zero'] and not stats['ambiguous_nonzero']
        assert all(w != u and z != v for i, j, u, v, w, z in labels)
        for R in (1, 2, 4):
            far = {(i, j) for i, j, u, v, w, z in labels if max(abs(w-u), abs(z-v)) > R}
            assert len(far) == sum(abs(w-u) > R or abs(z-v) > R for i, j, u, v, w, z in other)
            stats[f'far{R}'] += len(far)
    totals[legal].update(stats)
    return legal, labels


def main():
    totals = {True: Counter(), False: Counter()}
    # Artificial disjoint blocks; min step on both blocks exceeds d.
    for a in combinations(range(2, 16), 8):
        for h in (1, 2, 3):
            check(a, range(4), range(5, 9), 1, h, totals)
    print('small exhaustive', totals)
    # Original I,J with b=10, m=80, n=23980, delta=80/23980.
    a = (10182,10225,10455,10553,10669,10725,10756,10918,10979,12298,
         12410,12498,12612,12686,12785,12816,12835,13767,13774,14244,
         14327,14328,14332,14394,14636,14702,14852,15019,15288,15311,
         15446,15752,15761,15888,15956,15958,16010,16106,16194,16432,
         16535,16695,16887,16964,17024,17065,17097,17202,17325,18124,
         18464,18566,18953,19232,20032,20447,20866,20930,21086,21507,
         21572,21768,21869,21928,22072,22126,22295,22550,22583,22761,
         23084,23137,23174,23181,23217,23580,23611,23631,23904,23980)
    for d, h in product(range(1, 10), repeat=2):
        legal, labels = check(a, range(10, 20), range(50, 60), d, h, totals)
        assert legal
        if d == h == 1:
            assert (13, 52, 19, 56, 10, 51) in labels
            print('legal d=h=1', labels)
    for b in (12, 18, 24):
        for d, h in ((8, 3), (1, 1), (2, 2), (3, 4), (1, 11)):
            legal, labels = check(tuple(range(1, 8*b+1)), range(b, 2*b),
                                  range(5*b, 6*b), d, h, totals)
            assert not legal
            if (b, d, h) == (12, 8, 3):
                duplicate = [r for r in labels if r[:2] == (17, 64)]
                assert len(duplicate) == 2
                print('illegal duplicate', duplicate)
    assert totals[True]['far4'] and totals[False]['zero'] and totals[False]['ambiguous_nonzero']
    print('legal', totals[True])
    print('illegal', totals[False])
    print('FOCUS_B_OK')


if __name__ == '__main__':
    main()
