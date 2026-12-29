"""W18 and W29 digit recovery, including both ramp directions."""
from itertools import combinations_with_replacement, product
from random import Random


def check(k, H, offsets, signed=False):
    M, A = k+1, 32*H
    B = 20*M*k*k
    C = 800*B*(A+8*H+1)
    I = [M*p for p in range(k)]
    J = [M*(4*k*k+k*q) for q in range(k)]
    labels = set(I+J)
    by_code = {}
    assert len(offsets) == k**3
    for (p, q, t), d in zip(product(range(k), range(k), range(1, k+1)), offsets):
        assert (-H < d < H and d != 0) if signed else 1 <= d <= H
        E = J[q]-I[p]+t
        assert E not in by_code and E % M == t
        by_code[E] = d
        u = C*d+B*(A+8*d)
        v = B*(A+8*d)+E
        assert C*d+v-u-J[q]+I[p] == t
        labels.update((u, v))
    assert min(by_code)*2 > max(by_code)
    assert max(by_code)*2 < B
    for sign in ((1, -1) if signed else (1,)):
        ramp = [0]+[C*s//8+B*(A+s) for s in range(sign, sign*(8*(H-signed)+1), sign)]
        assert all(4*abs(x-y) < C for x, y in zip(ramp, ramp[1:]))
        labels.update(ramp)
    repeated = 0
    seen = set()
    for x, y in combinations_with_replacement(labels, 2):
        residue = (x+y) % C
        repeated += residue in seen
        seen.add(residue)
        high, low = divmod(residue % (C//8), B)
        a = (high+A//2-1)//A
        s = high-A*a
        assert 0 <= a <= 2 and -16*H < s <= 16*H
        if not a:
            r = 0
        elif a == 1:
            r = 0 if low % M else s
        elif low == 0:
            r = s
        elif low in by_code:
            r = s-8*by_code[low]
        else:
            r = 0
        assert C*r//8+B*high+low == x+y
    return len(seen), repeated


if __name__ == '__main__':
    rng = Random(357)
    cases = sums = repeats = 0
    for k in (2, 3, 4, 8, 12):
        H = 2*k+5
        for ds in ([1]*k**3, [H]*k**3, [rng.randint(1, H) for _ in range(k**3)]):
            count, dup = check(k, H, ds)
            cases += 1
            sums += count+dup
            repeats += dup
    for ds in product((1, 2), repeat=8):
        count, dup = check(2, 2, ds)
        cases += 1
        sums += count+dup
        repeats += dup
    assert repeats > 0
    print('CUBE_OK', cases, sums, repeats)
    cases = sums = repeats = 0
    for ds in product((-1, 1), repeat=8):
        count, dup = check(2, 2, ds, signed=True)
        cases += 1
        sums += count+dup
        repeats += dup
    for k in (2, 3, 4, 8, 12):
        H = 2*k+5
        for ds in ([1-H]*k**3, [H-1]*k**3,
                   [rng.choice((-1, 1))*rng.randrange(1, H) for _ in range(k**3)]):
            count, dup = check(k, H, ds, signed=True)
            cases += 1
            sums += count+dup
            repeats += dup
    print('SIGNED_CUBE_OK', cases, sums, repeats)
