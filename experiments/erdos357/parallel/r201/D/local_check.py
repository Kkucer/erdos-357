"""Small, independent arithmetic check for §202. Does not run the automaton."""
from fractions import Fraction as F

path = ((256, 63, 54), (288, 63, 54), (292, 63, 54),
        (36, 31, 62), (4, 61, 47))
rows = []
for i, (d, w, e) in enumerate(((3, 9, 0), (4, 6, 3), (6, 6, 7))):
    seen = {}
    for t, state in enumerate(path):
        for j in range(w):
            x = d*t + e + j
            bit = (state[i] >> j) & 1
            assert seen.setdefault(x, bit) == bit
    assert len(seen) == w + 4*d
    rows.append([x for x in sorted(seen) if seen[x]])
    print(d, rows[-1])

A, B, C = rows
assert (A, B, C) == ([8, 11, 14], list(range(3, 20)) + list(range(21, 25)),
                     [8, 9, 11, 12, 14, 15, 17, 18, 20, 21, 23, 24,
                      26, 27, 28, 29, 30, 31, 32, 33, 34, 36])


def collision(d, x, e, y, value):
    assert d*len(x) == e*len(y) and d != e
    assert sum(x) == value == sum(y)


collision(3, A+[21], 4, B[14:17], 54)
collision(3, A[-1:]+[22], 6, C[-1:], 36)
collision(3, A[-1:]+[23], 6, [37], 37)
collision(4, B[-11:]+[25], 6, C[11:19], 227)
collision(4, B[-5:]+[26], 6, C[-4:], 135)
collision(4, B[-10:]+[27, 28], 6, C[13:21], 244)
assert 51-4*(6+2)-17 == 2
alpha = (F(2, 4)+F(3, 12)+F(1, 6)+(51-F(1, 12))/96)/3
assert alpha == F(1667, 3456)
assert F(301, 624)-alpha == F(1, 44928)
assert (51*F(11, 4)+18)/4 + 3 - 33 - 11 == -F(23, 16)
assert 70*(1-alpha)**2 <= 19
assert (F(76)+F(71, 2)-F(23, 16))**2 <= 9*19*71
print('six collisions; leading coefficient', alpha)
