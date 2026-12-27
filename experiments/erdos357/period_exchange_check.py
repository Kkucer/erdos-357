from math import lcm, gcd
from itertools import combinations


def neg(d,a,j):
    p=[i for i in range(d) if a>>i&1]
    if not p:
        return 0
    t,k=divmod(j,len(p))
    return sum(1<<z for z in {(-t*sum(p)-sum((p+p)[i:i+k]))%d for i in range(len(p))})


def prune(d,w,V):
    u=(1<<d)-1
    A=set(range(u+1))
    f=[u-neg(d,a,w) for a in range(u+1)]
    while A!={f[a] for a in A}:
        A={f[a] for a in A}
    E={}
    for v in V:
        D={a:neg(d,a,v) for a in A}
        edges={(a,b) for a in A for b in A if not D[a]&b}
        while True:
            new={(a,b) for a,b in edges if (f[a],f[b]) in edges}
            if new==edges:break
            edges=new
        E[v]=edges
    trace=[len(A)]
    while True:
        B={f[a] for a in A}
        for edges in E.values():
            B&={a for a,b in edges if b in A}&{b for a,b in edges if a in A}
        if B==A:return trace,A
        A=B
        trace.append(len(A))


def check_lifts(Y,R,d):
    # Exact cells for x and -j*x, with absolute (possibly negative) indices.
    y=sorted(Y)
    r=len(y)
    def mask(t):
        return sum(1<<(i%d) for i in range(t,t+d) if i%R in Y)
    A=[mask(i) for i in range(R)]
    mixed=sum(0<a<(1<<d)-1 for a in A)
    errors=sum((t in Y)!=((t+d)%R in Y) for t in range(R))
    v=d*lcm(*range(1,d+1))
    bad=[]
    for j in (v,v+1):
        F=sum(y[i%r]+R*(i//r) for i in range(j))
        hits=0
        for i in range(r):
            hits+=(-F)%R in Y
            F+=y[(i+j)%r]+R*((i+j)//r)-y[i]
        D=[neg(d,a,j) for a in A]
        B=sum(bool(D[i//j]&mask(-i-1)) for i in range(R*j))
        assert B<=j*(d*hits+2*(2*d*(j+2)**2+1)*errors)
        bad.append(B)
    assert mixed*v*(v+1)<=2*bad[0]*(v+1)+4*d*bad[1]*v
    return int(R%d!=0)


if __name__=='__main__':
    for d in range(2,10):
        u=(1<<d)-1
        v=d*lcm(*range(1,d+1))
        for a in range(u+1):
            assert neg(d,a,v)==int(a!=0)
            assert neg(d,a,v+1)==sum(1<<((-i)%d) for i in range(d) if a>>i&1)
        w=next(j for j in range(4,v+2) if j!=7 and all(bin(neg(d,a,j)).count('1')==bin(a).count('1') for a in range(u+1)))
        V={2:[4],3:[4],4:[4,8],5:[4],6:[8],7:[4,5,6,8,9],8:[8,9],9:[6]}[d]
        trace,A=prune(d,w,V)
        assert A=={0,u}
        print('period, universal v, w, other lengths, survivors:',d,v,w,V,trace)
    for d in (6,8):
        assert neg(d,31,5)==1<<((-10)%d)
    cases=[check_lifts(set(Y),R,d) for R in (4,6,8,10) for Y in combinations(range(R),R//2) for d in (2,3,4)]
    print('exact lift checks, nondividing:',len(cases),sum(cases))
    for j in (4,5,6,8,9,11,29,360,361,6720,6721):
        h=2*j+3
        for p in range(1,1001):
            assert gcd(4*h*p+1,6*h*p-j)==1
    print('coprimality checks:',11000)
    for n in list(range(1,101))+[1680]:
        v=4*n
        A=(set(range(v))-{3*n-1})|{5*n}
        S=sum(A)
        assert len(A)==v and S%(2*v)==1 and (-S)%(2*v) not in A
        assert all((-S-x)%(2*v) not in A for x in A)
    print('zero pairs:',101)
