"""Exact overlap integrals and common-grid checks for Erdős 357."""
from fractions import Fraction as F
from itertools import combinations, accumulate
from math import cos, pi


def f(i, x):
    return F(max(i-abs(x), 0), i*i)


def kernel(i, j, l):
    out = F(0)
    for x in range(-i, i):
        a, b = f(i,x), f(i,x+1)
        c, d = f(j,x-l), f(j,x+1-l)
        out += (2*a*c+a*d+b*c+2*b*d)/6
    return out


for i,j in ((1,1),(1,2),(2,2)):
    print(i,j,*[kernel(i,j,l) for l in range(4)])
for q in range(1,17):
    K = [kernel(q,q,l)-2*kernel(q,2*q,l)+kernel(2*q,2*q,l) for l in range(4*q)]
    assert K[0] == F(1,6*q)
    for b in range(1,4*q+1):
        R = K[0]+2*sum(K[b::b])
        assert 0 <= R <= min(F(2,q),F(9*b,q*q))
        if q%b == 0:
            assert R == 0


def check(S,D,H):
    # Fold signed differences into residue classes, scaling C by 4H².
    a,b = [0]*H,[0]*H
    for d in D:
        for r in (d%H, -d%H):
            a[r] += 4*max(0,H-d)
            b[r] += max(0,2*H-d)
    assert a[0]-b[0] == -2*H*(H in D)
    M = [H*sum(x*y for x,y in zip(v,w)) for v,w in ((a,a),(a,b),(b,b))]
    raw = sum(H*(x-y+(2*H*len(S) if k==0 else 0))**2
              for k,(x,y) in enumerate(zip(a,b)))
    assert raw == M[0]-2*M[1]+M[2]+4*H**3*len(S)*(len(S)-2*(H in D))
    # Independent trigonometric sums from the original prefix pairs.
    test = [0.,0.,0.]
    for k in range(H):
        x,y = [sum(2*max(0,t-(v-u))*cos(2*pi*k*(v-u)/H)
                   for u,v in combinations(S,2))*(2*H//t)**2 for t in (H,2*H)]
        for i,z in enumerate((x*x,x*y,y*y)):
            test[i] += z
    assert max(abs(x-y) for x,y in zip(test,M)) < 1e-5
    return M[0]-2*M[1]+M[2]


count = 0
witness = None
for steps in combinations(range(1,13),4):
    S = list(accumulate(steps,initial=0))
    D = {v-u for u,v in combinations(S,2)}
    if len(D) != 10:
        continue
    for H in (2,3,4,5,8,11,16,32):
        check(S,D,H)
        count += 1
        if witness is None and H>steps[-1] and H in D:
            witness = steps,H
print('q checked: 1..16; legal grid checks:',count)
print('negative centered drop sum (-1/2):',witness)
