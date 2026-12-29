"""W17: an exact sparse 2x2 instance, including all transitions and all windows."""
from itertools import combinations, combinations_with_replacement, product
from random import Random


def legal(S):
    gaps = [y-x for x, y in zip(S, S[1:])]
    assert S[0] == 0 < gaps[0]
    assert all(x < y for x, y in zip(gaps, gaps[1:]))
    # Compare all positive differences as exact integers.
    assert len({y-x for x, y in combinations(S, 2)}) == len(S)*(len(S)-1)//2
    return gaps[-1]


def palette(k):
    pairs = list(product(range(k), repeat=2))
    I = [10**(p+1) for p in range(k)]
    J = [10**(k+q+1) for q in range(k)]
    U = [10**(2*k+t+1) for t in range(k*k)]
    V = [U[t]+J[q]-I[p]+1 for t, (p, q) in enumerate(pairs)]
    return I, J, U, V


def sidon(labels, C):
    sums = [(x+y) % C for x, y in combinations_with_replacement(labels, 2)]
    assert len(sums) == len(set(sums))
    return len(sums)


def main():
    rng = Random(357)
    b, i, j = 200, 206, 1020
    m = 8*b
    cells = list(product(range(2), repeat=2))
    offsets = [1, 2, 3, 4]
    us = [226, 258, 307, 366]
    # Construct a strictly convex integer prefix table with four prescribed gaps.
    scale = 10**18
    S = [scale*x*x+rng.randrange(10**15) for x in range(m+1)]
    S[0] = 0
    vs = []
    last = j+1
    for (p, q), d, u, slope in zip(cells, offsets, us, (2400, 3200, 4200, 5400)):
        value = S[j+q]-S[i+p]+S[u]+d
        width = (value-S[last])//(slope*scale)
        assert width >= 2
        for t in range(1, width):
            S[last+t] = (S[last]*(width-t)+value*t)//width - scale*t*(width-t)+rng.randrange(10**15)
        last += width
        S[last] = value
        vs.append(last)
    assert last < 6*b
    for t in range(1, m-last+1):
        S[last+t] = S[last]+scale*t*(8000+t)+rng.randrange(10**15)
    n = legal(S)
    I, J, U, V = palette(2)
    C = 10**16
    labels = [0]*(m+1)
    labels[i:i+2] = I
    labels[j:j+2] = J
    for t, (u, v, d) in enumerate(zip(us, vs, offsets)):
        labels[u], labels[v] = C*d+U[t], V[t]
    used = set(labels)
    sidon(used, C)
    for u, d in zip(us, offsets):
        for sign in (-1, 1):
            for t in range(1, 8*d):
                r = u+sign*(8*d-t)
                assert b <= r < 2*b and not labels[r]
                labels[r] = C*t//8+rng.randrange(-C//100, C//100+1)
                assert labels[r] not in used
                used.add(labels[r])
    assert all(4*abs(x-y) < C for x, y in zip(labels, labels[1:]))
    count = sidon(used, C)
    T = [C*s+z for s, z in zip(S, labels)]
    assert legal(T) <= 2*C*n
    for (p, q), u, v, d in zip(cells, us, vs, offsets):
        for seq, gap in ((S, d), (T, 1)):
            assert seq[v]-seq[u] == seq[j+q]-seq[i+p]+gap
    print('ALIGN_OK', us, vs, len(used), count, m*(m+1)//2)
    for k in (2, 3, 4, 8, 16):
        values = [0]+sum(palette(k), [])
        print('PALETTE_OK', k, len(values), sidon(values, 1000*max(values)))


if __name__ == '__main__':
    main()
