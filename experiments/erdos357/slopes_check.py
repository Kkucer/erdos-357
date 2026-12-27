"""Exhaustive small-template check for signed remainders, including wraparound."""
from itertools import combinations
from math import gcd, prod


def parameters(K):
    u = (2, -3, 1, -1)
    c = (K, K+1, 2*K-2, 2*K-1)
    D = prod(abs(c[i]*u[j]-c[j]*u[i]) for i,j in combinations(range(4),2))
    return list(zip((D*x for x in c),u))


def test(m,b,params):
    p,S = len(b),sum(b)
    def term(i):
        q,r = divmod(i,p)
        return q*m+b[r]
    def value(i,u):
        if u < 0:
            return -sum(term(j) for j in range(i+u,i))
        return sum(term(j) for j in range(i,i+u))
    by_residue = []
    for index,(d,u) in enumerate(params):
        assert gcd(d*p+u,prod(e*p+v for e,v in params if e!=d)) == 1
        data = {}
        for i in range(p):
            z = value(i,u)
            # Check the window identity by direct summation with five full rows.
            assert sum(term(i+t) for t in range(5*p+u)) == 5*S+z+m*(10*p+5*(i+u))
            if index>=2:
                f,v = params[index-2]
                if any(f*abs(value(i+t,u)-z) >= abs(v)*d*t for t in range(1,p+1)):
                    continue
            carry,r = divmod(d*S+z,m)
            data.setdefault(r,[]).append((i,carry))
        by_residue.append(data)
    count = 0
    for a,c in combinations(range(4),2):
        d,u = params[a]
        e,v = params[c]
        seen = set()
        for r in by_residue[a].keys() & by_residue[c].keys():
            for i,x in by_residue[a][r]:
                for j,y in by_residue[c][r]:
                    key = (x-y,e*j-d*i)
                    assert key not in seen
                    seen.add(key)
        count += len(seen)
    return count


if __name__ == '__main__':
    params = parameters(32)
    total = hits = 0
    largest = None
    for m in range(2,13):
        for p in range(1,m+1):
            for b in combinations(range(1,m+1),p):
                n = test(m,b,params)
                total += 1
                hits += n
                if n == 0 and (largest is None or p*largest[0] > m*len(largest[1])):
                    largest = (m,b)
    print('templates:',total,'matched pairs:',hits)
    print('densest with no selected match:',largest)
