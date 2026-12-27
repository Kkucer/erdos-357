"""Exact two-colour occupancy counts and independent sliding-window checks."""
from cmath import exp, pi
from itertools import combinations, product
from math import comb


def avoid(m,n):
    counts = [1]+[0]*n
    for _ in range(n):
        counts = [j*counts[j]+((m-j+1)*counts[j-1] if j else 0) for j in range(n+1)]
    assert sum(counts) == m**n
    bad = sum(c*(m-j)**n for j,c in enumerate(counts))
    assert m**n*(m-n)**n <= bad
    h = (n+1)//2
    assert sum(counts[:h]) <= comb(n,h)*n**h*m**(n-h)
    if m**(2*n) <= 200000:
        assert bad == sum(set(x[:n]).isdisjoint(x[n:]) for x in product(range(m),repeat=2*n))
    return bad/m**(2*n)


def check(S,D,H):
    powers = [exp(2j*pi*s/H) for s in S]
    total = 2*sum(H-d for d in D if d<H)
    loss = sum(d*(H-d)*((d in D) != (H-d in D)) for d in range(1,H))
    b = [(H-d)*(d in D)+d*((H-d) in D) for d in range(1,H)]
    assert H*sum(x*x for x in b) == H*H*total-H*loss
    sq = 0
    for k in range(H):
        v = [0j]*(S[-1]+3*H+1)
        for s,p in zip(S,powers):
            w = p**k
            for z in range(s+H+1,s+2*H+1):
                v[z] += w
        E = sum(abs(a)**2 for a in v)/H**2
        C = E-len(S)/H
        if k:
            sq += C*C
        else:
            assert abs(C-total/H**2)<1e-9
        twice = sum(abs(x+y)**2 for x,y in zip(v,v[H:]))/(4*H**2)
        drop = sum(abs(x-y)**2 for x,y in zip(v,v[H:]))/(4*H**2)
        assert abs(E-twice-drop)<1e-9
    assert abs(sq*H**4-(total*(H**2-total)-H*loss))<1e-6


for m,n in [(4,2),(5,3),(8,2),(64,10),(512,60),(4096,300)]:
    print('bins, draws per colour, avoid probability:',m,n,avoid(m,n))
count = 0
for a in combinations(range(1,13),4):
    S = [sum(a[:j]) for j in range(5)]
    D = {y-x for x,y in combinations(S,2)}
    if len(D) != 10:
        continue
    for H in (2,3,4,5,8,11,16,32):
        check(S,D,H)
        count += 1
print('legal sequence/scale checks:',count)


def fft(v):
    if len(v) == 1:
        return v
    n = len(v)
    a,b = fft(v[::2]),fft(v[1::2])
    c = [x*exp(2j*pi*k/n) for k,x in enumerate(b)]
    return [x+y for x,y in zip(a,c)]+[x-y for x,y in zip(a,c)]


for N in (64,256,1024):
    H = N*int(N**0.5)
    S = [N*i+2*i*i+i**3//N for i in range(N+1)]
    assert all(c-2*b+a>0 for a,b,c in zip(S,S[1:],S[2:]))
    v = [0]*H
    v[0] = H*len(S)
    for i,a in enumerate(S):
        for j in range(i+1,len(S)):
            d = S[j]-a
            if d >= H:
                break
            v[d] += H-d
            v[-d] += H-d
    E = [a.real/H**2 for a in fft(v)]
    assert min(E)>-1e-9
    print('cubic N,H,E(0),max nonzero:',N,H,round(E[0],6),round(max(E[1:]),6))
