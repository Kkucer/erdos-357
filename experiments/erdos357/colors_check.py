"""Finite checks of the coloring and the auxiliary modulus correction."""
from random import Random
from math import gcd
from itertools import accumulate
from collections import Counter


def color_test(m=100003):
    rng = Random(357)
    priority = list(range(m//2+1))
    rng.shuffle(priority)
    priority[0] = m
    def sign(x):
        return 1 if x <= m//2 else -1
    def color(x):
        vals = {(r*x+t)%m for r in (1,2,4,8,16) for t in range(-25,26)}
        y = min(vals,key=lambda z: priority[min(z,m-z)])
        return sign(x if m-y in vals else y)
    E = set()
    for x in range(1,m//2+1):
        E.add(x if color(x)>0 else m-x)
    assert len(E)==m//2 and not any(m-x in E for x in E)
    delta = (1-sum(E))%m
    if delta:
        x = next(x for x in sorted(E) if (x+delta)%m not in E)
        E.remove(x)
        E.add((x+delta)%m or m)
    B = sorted(E)
    assert sum(B)%m == 1
    prefix = list(accumulate(B+[m+x for x in B[:4]],initial=0))
    for u in (1,2,4):
        counts = Counter((prefix[i+u]-prefix[i])%m for i in range(len(B)))
        assert max(counts.values()) <= u
        print('u, opposite pairs (v=1,h=1), p:',u,sum(counts[(1-x)%m] for x in B),len(B))


def check():
    hits = changed = 0
    for word in ((1,), (2,), (1,2), (2,1,1)):
        P,q = len(word),sum(word)
        A = 1+P*q
        H = q*(3*A-2)
        h = H*(A-1)
        for m in range(500,540):
            t = next(t for t in range(A) if (m+q*t)%A==1)
            M = m+q*t
            B = [1]
            while B[-1]+word[(len(B)-1)%P]<=m:
                B.append(B[-1]+word[(len(B)-1)%P])
            p = len(B)
            assert gcd(2*h*p+A,3*h*p+1)==1
            rank = {x:i for i,x in enumerate(B)}
            seen = set()
            for i in range(p-A+1):
                k,y = divmod(A*B[i]-h*(sum(B)%m)-1,M)
                y += 1
                if y not in rank:
                    continue
                n = (A-1)//P
                R = sum(B[i+1:i+P+1])-P*B[i]
                w = n*R//q+P*n*(n-1)//2+k*t
                j = rank[y]+P*w
                if not 0<=j<p:
                    continue
                assert sum(B[i:i+A])==B[j]+h*(sum(B)%m)+k*m
                key = k,R,3*j-2*i
                assert key not in seen
                seen.add(key)
                hits += 1
                changed += int(k*t!=0)
    print('periodic matches, nonzero modulus corrections:',hits,changed)


if __name__ == '__main__':
    check()
    color_test()
