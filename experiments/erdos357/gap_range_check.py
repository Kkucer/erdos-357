"""Direct enumeration of periodic prefix averages and equal-carry projections."""
from itertools import accumulate, product
from math import gcd


def audit(g):
    p, m = len(g), sum(g)
    b = list(accumulate(g + g, initial=1))
    low = 4*m <= 7*p
    good = {}
    for i in range(p):
        vals = [8*(b[i+t]-b[i]) for t in range(1,p+1)]
        ok = (all(v <= 15*t for t,v in enumerate(vals,1)) if low else
              all(v >= 13*t for t,v in enumerate(vals,1)))
        if ok:
            good[b[i]] = i
    assert (7 if low else 11)*len(good) >= p
    S = sum(b[:p])
    count = 0
    # One period of 81*S suffices since every shift differs by whole carries.
    for z in range(1,min(66,m//gcd(m,81*S))+1):
        h,d,e = 81*z,90*z,171*z
        assert gcd(d*p+1,e*p+1) == 1
        seen = set()
        for x,j in good.items():
            k,r = divmod(x+h*S-1,m)
            if r+1 in good:
                i = good[r+1]
                key = k,e*j-d*i
                assert key not in seen
                seen.add(key)
        count += len(seen)
    assert count
    return count


def failure(n):
    m = 4*n
    E = {x for x in range(1,m+1) if x%4 in (0,1)}
    for x in (2*n+1,2*n+5):
        E.remove(x)
        E.add(x+2)
    b = sorted(E)
    s = sum(b)%m
    assert s == n+4
    ext = b + [m+x for x in b[:3]]
    g = [ext[i+1]-ext[i] for i in range(len(b))]
    assert set(g)=={1,3} and sum(g[i-1]==g[i]==3 for i in range(len(g)))==1
    hits = sum((4*x-30*s-1)%(m+1)+1 in E for x in b)
    real = sum((sum(ext[i:i+4])-30*s-1)%m+1 in E for i in range(len(b)))
    assert hits >= n//8 and real <= 8
    return hits,real


if __name__ == '__main__':
    for alphabet,limit in [((1,3),13), ((1,2,3),9)]:
        counts = [audit(g) for p in range(1,limit+1) for g in product(alphabet,repeat=p)]
        print(alphabet,'words:',len(counts),'matches:',sum(counts))
    for n in (128,256,512,1024,2048):
        print('n, auxiliary hits, real matches:',n,*failure(n))
