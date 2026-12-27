"""Exact path counts without expanding the repeated words; small direct checks."""
from collections import Counter
from itertools import product, accumulate
from math import gcd


def walk(n):
    active = Counter({(2*n,2*n,2*n):1})
    stopped = Counter()
    N = n**4
    for step in range(1,N+1):
        new = Counter()
        for (x,lo,hi),count in active.items():
            for y in (x-1,x+1):
                a,b = min(lo,y),max(hi,y)
                if b >= 2*a:
                    stopped[y] += count << (N-step)
                else:
                    new[y,a,b] += count
        active = new
    total = 1 << N
    remaining = sum(active.values())
    assert remaining*n*n <= 4*total
    for (x,_,_),count in active.items():
        stopped[x] += count
    assert sum(stopped.values()) == total
    assert sum(x*c for x,c in stopped.items()) == 2*n*total
    for k in range(n+1):
        tail = sum(c for x,c in stopped.items() if min(x-n,4*n-x)<=k)
        assert n*tail <= (4*k+4)*total
    print('mesh, steps, survival, endpoint mass:',n,N,
          f'{remaining/total:.6g}',f'{(stopped[n]+stopped[4*n])/total:.6g}')


def direct():
    # Same construction, reduced depth and repetition for explicit expansion.
    n,depth,R = 2,3,3
    def build(x,lo,hi,t):
        if not t:
            base = [4 if j<=x-n else 1 for v in product(range(1,3*n+1),repeat=n) for j in v]
        else:
            base = []
            for y in ((x,x) if hi>=2*lo else (x-1,x+1)):
                base.extend(build(y,min(lo,y),max(hi,y),t-1))
        word = base*R
        assert n*sum(word)==x*len(word)
        prefix = list(accumulate(word,initial=0))
        assert all(prefix[i+len(base)]-prefix[i]==sum_base for sum_base in [sum(base)]
                   for i in range(len(word)-len(base)+1))
        return word
    word = build(2*n,2*n,2*n,depth)
    g = word+word[::-1]
    p,m = len(g),2*len(g)
    assert sum(accumulate(g[:-1],initial=1))%m==0
    i = next(i for i in range(p-1) if g[i]!=g[i+1])
    g[i],g[i+1] = g[i+1],g[i]
    B = list(accumulate(g[:-1],initial=1))
    w = sum(B)%m
    if w>m//2:
        w -= m
    assert abs(w)==3 and m//gcd(w,m)==2*p//3
    rank = {x:j for j,x in enumerate(B)}
    pairs = [(rank[y+w],j) for j,y in enumerate(B) if y+w in rank]
    diff = Counter(i-j for i,j in pairs).most_common(1)[0][0]
    chosen = [(i,j) for i,j in pairs if i-j==diff]
    assert len({3*j-2*i for i,j in chosen})==len(chosen)
    print('p, w, Q, distinct projections:',p,w,m//gcd(w,m),len(chosen))


def paired():
    def group(values):
        last = {v:i for i,v in enumerate(values)}
        edges = set()
        i = 0
        while i < len(values):
            end = last[values[i]]
            edges.update(range(i,end))
            i = end+1
        return edges

    cases = 0
    for p in range(2,9):
        for gaps in product((1,2,3,4),repeat=p):
            m = sum(gaps)
            B = list(accumulate(gaps[:-1],initial=1))
            rank = {x:i for i,x in enumerate(B)}
            for shift in range(1,m):
                pairs = [(rank[x+shift],j) for j,x in enumerate(B) if x+shift in rank]
                if not pairs:
                    continue
                # Ratio 3/2 gives more repeated values at small p than 19/10.
                F = [3*j-2*i for i,j in pairs]
                G = [3*i-2*j for i,j in pairs]
                A,C = group(F),group(G)
                x = [v[0]-u[0] for u,v in zip(pairs,pairs[1:])]
                y = [v[1]-u[1] for u,v in zip(pairs,pairs[1:])]
                W = sum(y[t] for t in A)+sum(x[t] for t in C)
                common = sum(x[t]+y[t] for t in A&C)
                assert W <= 6*(W-common)
                assert 9*(len(pairs)-len(set(F))-len(set(G))) <= 5*p
                cases += 1
    print('paired edge checks:',cases)


if __name__ == '__main__':
    for n in (2,4,6,8):
        walk(n)
    direct()
    paired()
