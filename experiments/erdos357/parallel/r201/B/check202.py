"""Finite checks for B1/B2 and the relaxed construction in proof.md."""
from collections import defaultdict
from itertools import accumulate, permutations


def greedy(m, start):
    s = [0]
    differences = set()
    step = start
    for _ in range(m):
        while any(s[-1]+step-x in differences for x in s):
            step += 1
        differences.update(s[-1]+step-x for x in s)
        s.append(s[-1]+step)
        step += 1
    assert len(differences) == m*(m+1)//2
    return s


def recover(s, b, left, right):
    # Only disjoint rank blocks and minimum gap b are needed for recovery.
    I, J = range(left, left+b), range(right, right+b)
    assert min(s[i+1]-s[i] for i in range(len(s)-1)) >= b
    X = {s[j]-s[i]: (i,j) for i in I for j in J}
    assert len(X) == b*b and I[-1] < J[0]
    rows = defaultdict(list)
    for x,(i,j) in X.items():
        for w in range(1-b//2,b//2):
            if w and x+w in X:
                u,v = X[x+w]
                rows[i,w].append((j,u,v))
    seen = [set() for _ in range(3)]
    records = 0
    for (i,w), row in rows.items():
        for (j,u,v),(a,c,d) in permutations(row,2):
            assert j != a and u != c and v != d
            assert s[d]-s[v] == s[a]-s[j]+s[c]-s[u]
            for z,key in enumerate(((j,a,u,c),(j,a,v,d),(u,c,v,d))):
                assert key not in seen[z]
                seen[z].add(key)
            records += 1
    return sum(map(len,rows.values())), records


def relaxed(N):
    assert N % 10 == 0
    m = 192*N
    a = [0]*(m+1)
    U = [x*N for x in (25,33,39,44)]
    V = [x*N for x in (121,123,125,127)]
    e = (0,N,-N,1)
    L = N//10
    for s in range(4):
        for l in range(1,L+1):
            a[U[s]+l] = (300,800,1200,1800)[s]*N+l
            a[V[s]+l] = (2000,2800,3200,3800)[s]*N+(1+(s>0))*l
    def fill(x,y,total):
        z = x+L
        M = y-z
        start,extra = divmod(total-sum(a[x+1:z+1])-M*(M-1)//2,M)
        for l in range(M):
            a[z+l+1] = start+l+(l>=M-extra)
        assert sum(a[x+1:y+1]) == total
    for s,avg in enumerate((550,1000,1400),1):
        total = (U[s]-U[s-1])*avg*N
        fill(U[s-1],U[s],total)
        fill(V[s-1],V[s],total+e[s]-e[s-1])
    for l in range(1,m+1):
        if a[l] == 0:
            a[l] = a[l-1]+1
        assert a[l-1] < a[l] <= 10000*N
    assert a[1]+a[2] == a[3]
    S = list(accumulate(a))
    for l in range(L+1):
        for s in range(1,4):
            assert S[V[s]+l]-S[U[s]+l] == S[V[0]+l]-S[U[0]]+e[s]
    return N, L+1, a[-1]


if __name__ == '__main__':
    for b in (24,48,72):
        S = greedy(3*b, b)
        print('legal b, hits, records', b, *recover(S,b,0,2*b))
    for N in (10,100,1000):
        print('relaxed N, columns, last', *relaxed(N))
