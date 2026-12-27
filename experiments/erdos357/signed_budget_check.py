"""Exact checks of signed shifts, rank spans, and circular cell averages."""
from itertools import accumulate,combinations,product
from collections import defaultdict
from math import gcd,lcm,prod
from fractions import Fraction
from general_gap_check import groups


def audit(g,a,M,J=5,L=7):
    m,p = sum(g),len(g)
    b = list(accumulate(g[:-1],initial=1))
    K,S = 5*M*M,sum(b)
    shift = [l*K*S%m for l in range(2*J)]
    layers = [{((1 if l<J else -1)*x+s)%m:i for i,x in enumerate(b)}
              for l,s in enumerate(shift)]
    c,d = 2*M+1,M+1
    scale = lcm(*g)
    f = [4*a*scale//x for x in g for _ in range(x)]
    assert m >= L
    prefix = list(accumulate(f+f[:L],initial=0))
    smooth = [prefix[i+L]-prefix[i] for i in range(m)]
    # Trapezoidal lower bound on 3*L*scale*m*V_L by cellwise concavity.
    V = sum(min(x-L*scale,4*L*scale-x) for x in smooth)
    N=P=X=W=0
    for l,r in combinations(range(J),2):
        part = defaultdict(list)
        keys = layers[l].keys() & layers[r].keys()
        assert len(keys)==len(layers[l+J].keys() & layers[r+J].keys())
        N += len(keys)
        for key in keys:
            i,j = layers[l][key],layers[r][key]
            part[b[i]-b[j]].append((i,j))
        for row in part.values():
            row.sort()
            A,F = groups([c*j-d*i for i,j in row])
            B,G = groups([c*i-d*j for i,j in row])
            P += F+G
            W += sum(sum(row[t+1])-sum(row[t])-2 for t in A&B)
            assert all(row[t+1][1]>row[t][1] for t in A&B)
    for l,r in product(range(J),range(J,2*J)):
        h = (r-l)*K
        assert gcd(2*h*p+1,3*h*p-1)==1
        seen = set()
        for key in layers[l].keys() & layers[r].keys():
            i,j = layers[l][key],layers[r][key]
            k,rem = divmod(h*S-b[i]-b[j],m)
            assert rem==0
            pair = k,3*(j+1)-2*i
            assert pair not in seen
            seen.add(pair)
            X += 1
    assert m*(2*N+X+J*p) >= 2*J*J*p*p
    assert 9*(c-d)*(2*N-2*P) <= (4*d-c)*J*J*p
    # Adjustment for extra common-edge spans and smoothing, unnormalized.
    lhs = (c-d)*(2*N-2*P+W)-2*(c+d)*L*P
    assert 72*a*L*scale*lhs+3*(c-d)*J*(J-1)*V <= 8*a*L*scale*(4*d-c)*J*J*p
    return N,X,W


def extra():
    U = (3,7,17,37,79,163,331,-4,-11,-23,-47,-97,-197,-397)
    mass = sum(Fraction(1,abs(u)) for u in U)
    assert mass > Fraction(1007,1000)
    pairs = [(u,v) for u in U for v in U+(1,-1) if abs(u)>abs(v)]
    assert len(pairs)==119
    M,J = 99999,100000
    K = 5*M*M*99*prod(abs(199*u-100*v) for u,v in pairs)
    for u,v in pairs:
        assert gcd(u,v)==1 and (u*v<0 or 199*abs(u)>400*abs(v))
        assert (K//99)%(199*u-100*v)==0
    margin = 2*Fraction(999986,10**6)**2/Fraction(8995,1000)-Fraction(1,J)-Fraction(200001,899991)
    assert margin > Fraction(1,100000)
    print('pairs, mass, margin:',len(pairs),mass,margin)
    g = ([5,6,9,20]*110)+[7,13]
    p,m = len(g),sum(g)
    b = list(accumulate(g[:-1],initial=1))
    def window(i,u):
        return sum(b[t%p]+m*(t//p) for t in range(i,i+u)) if u>0 else -window(i+u,-u)
    rows = {}
    for u in U+(1,-1):
        row = defaultdict(list)
        for i in range(p):
            q,r = divmod(window(i,u),m)
            row[r].append((q,i))
        assert len(row)*abs(u)>=p
        rows[u]=row
    checked=0
    for u,v in pairs:
        seen=set()
        for r in rows[u].keys() & rows[v].keys():
            for (q,i),(s,j) in product(rows[u][r],rows[v][r]):
                key = q-s,199*j-100*i
                assert key not in seen
                seen.add(key)
                checked+=1
    print('zero-shift window matches:',checked)


if __name__=='__main__':
    extra()
    witness = [3]*8+[3,5]+[6]*4+[3]+[6]*4+[4,4]+[3]*8+[4,10]
    assert audit(witness,3,2)==(71,126,8)
    print('positive excess witness:',audit(witness,3,2))
    for a in (3,4,5):
        count = cross = extra = 0
        for g in product(range(a,4*a+1), repeat=4):
            if sum(g)!=8*a or all(x%a==0 for x in g):
                continue
            for M in (2,99):
                N,X,W = audit(g,a,M)
                count += 1
                cross += X
                extra += W
        print('a, cases, cross, excess:',a,count,cross,extra)
    for a in (3,4,5):
        g = [a,a,2*a,4*a]*90
        g[0]+=1
        g[3]-=1
        print('long word a, (N,X,W):',a,audit(g,a,2))
    for n in (16,32,64):
        g = [5]*(n*n)+[20]*(n*n)+[5]*(n*n)
        g[n*n-1],g[n*n+n-1] = 6,19
        assert (sum(accumulate(g[:-1],initial=1))+4*len(g)-n)%sum(g)==0
        N,X,W = audit(g,5,2)
        assert X==0
        print('perturbation n, N, X, W:',n,N,X,W)
