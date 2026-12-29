"""One finite variant: smaller linear perturbation to fit short transition strips."""

from fractions import Fraction as F
from itertools import combinations

from verify_patterns import offset, plateau, rank, row, slots


b, i, j = 4545, 5272, 23437
K = 10**10
lam = (F(31, 10**5), F(47, 10**5))
Z = tuple(F(t, 10**9) for t in (21, -19, 35, -28))


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*t for a,t in zip(x, y))


def cutoff(t):
    return 1 - 3*t*t + 2*t*t*t if 0 < t < 1 else int(t <= 0)


def make_prefix():
    s = [K*x*x for x in range(8*b+1)]
    for c in slots:
        lo, hi = plateau[c]
        for x in range((lo-8)*b//1000, (hi+8)*b//1000+1):
            t = F(max(lo*b-1000*x, 1000*x-hi*b), 4*b)
            perturb = x*cutoff(t-1)*dot(row[c], lam) + b*b*cutoff(t)*dot(offset[c], Z)
            s[x] += (K*perturb+F(1,2))//1
    return s


def main():
    s = make_prefix()
    ends = [dot(rank(c), (i,j,1)) for c in 'iwujkzv']
    assert all(x.denominator==1 for x in ends)
    ends = list(map(int, ends))
    _, w, u, _, k, z, v = ends
    assert 100*(u-w) > 15*b and 100*(v-z) > 4*b
    for c, x, y, q in [('v',u,v,j), ('z',w,z,k)]:
        shift = 10 + s[q]-s[i] - (s[y]-s[x])
        assert 9 <= shift <= 11
        lo,hi = plateau[c]
        for p in range((lo*b+999)//1000, hi*b//1000+1):
            s[p] += shift
        assert s[y]-s[x] == s[q]-s[i]+10
    a = [y-x for x,y in zip(s,s[1:])]
    assert 0 < a[0] < a[-1] <= 20*K*b and all(x<y for x,y in zip(a,a[1:]))
    assert s[5]-s[4] == s[3]-s[0]
    pos = {v:x for x,v in enumerate(s)}
    for x,y in combinations(ends,2):
        d = s[y]-s[x]
        assert [(r,pos[t+d]) for r,t in enumerate(s) if t+d in pos] == [(x,y)]
    print('FOCUS_EXAMPLE_OK', 'm',len(a),'endpoints',ends,'unique',21,
          'jumps',(w-u,z-v),'collision',s[5]-s[4],s[3]-s[0])


if __name__ == '__main__':
    main()
