from itertools import combinations,accumulate
from math import isqrt

def prime(p):return p>1 and all(p%j for j in range(2,isqrt(p)+1))

def verify(X,d,s,r):
    assert X[0]==0
    gaps=[y-x for x,y in zip(X,X[1:])]
    assert all(d<a<=2*d for a in gaps)
    inner=[a for i,a in enumerate(gaps) if i%r!=r-1]
    assert all(a<b for a,b in zip(inner,inner[1:]))
    assert sum(a>b for a,b in zip(gaps,gaps[1:]))==len(X)//r-1
    for i in range(0,len(X),r):
        assert all(gaps[j+1]-gaps[j]==s for j in range(i,i+r-2))
        assert [X[j]//d-X[i]//d for j in range(i,i+r)]==[3*j//2 for j in range(r)]
    D={y-x for x,y in combinations(X,2)}
    assert len(D)==len(X)*(len(X)-1)//2
    return len(D)

def triples(p,s):
    q=16*s;d=100*q*p;X=[]
    for i in range(p//16+1):
        x=5*d*i+q*(5*i*i%p);a=155*q*p+3*q*i+2*s
        if i:assert x-X[-3]-3*(X[-2]-X[-3])>3*d//10
        X.extend([x,x+a,x+2*a+s])
    return verify(X,d,s,3)

def runs(p,s,r):
    T=r*r*s;q=8*r*T;d=102*r*q*p;A=3*d//2+2*q*p
    X=[3*r*d*i//2+q*(r*i*i%p)+j*(A+q*i+T)+s*j*(j-1)//2
       for i in range(p//(4*r)+1) for j in range(r)]
    assert all(5*abs(2*(y-x)-3*d)<d for x,y in zip(X,X[1:]))
    return verify(X,d,s,r)

if __name__=='__main__':
    print('triple differences',sum(triples(p,s) for p in range(32,600) if prime(p) for s in (1,2,7,19)))
    print('long-run differences',sum(runs(p,s,r) for r in (4,6,8,10,12)
          for p in range(16*r*r+1,16*r*r+100) if prime(p) for s in (1,3)))
    tests=0
    for l in range(1,8):
        for u in range(l+1,l+16):
            for t in range(1,u-l+2):
                A=t*l+t*(t+1)//2;B=t*u-t*(t+1)//2
                assert set(map(sum,combinations(range(l+1,u),t)))==set(range(A,B+1))
                for b in range(A,B+1):
                    q,z=divmod(b-A,t);g=[l+j+q+(j>t-z) for j in range(1,t+1)]
                    assert sum(g)==b and g[-1]<u and len(set(g))==t
                    tests+=1
    print('bridge sums',tests)
    tests=0
    for d in range(2,11):
        for m in range(2,d+1):
            for a in combinations(range(d+1,2*d+1),m):
                X=[0]+list(accumulate(a))
                for mask in range(1<<(m+1)):
                    idx=[i for i in range(m+1) if mask>>i&1]
                    if len(idx)<3:continue
                    M=len(idx)-1;span=X[idx[-1]]-X[idx[0]]
                    err=max(abs(M*(X[i]-X[idx[0]])-span*j) for j,i in enumerate(idx))
                    H=(span+2*err+d*M-1)//(d*M)
                    if 4*H*err>=span:continue
                    t=[j-i for i,j in zip(idx,idx[1:])]
                    assert t==sorted(t,reverse=True) and M**3<=H*H*(16*err+M)
                    tests+=1
    print('narrow bands',tests)
    Y=[0,36,75,115,198,244,291,392,444,497]
    assert len({y-x for x,y in combinations(Y,2)})==45
    for i in (1,4,7):
        x,y,z=Y[i:i+3]
        assert y//28-x//28==1 and z//28-y//28==2 and z-2*y+x==1
    for l,u,b,want in [(40,46,83,(41,42)),(47,52,101,(50,51))]:
        assert [v for t in range(1,u-l) for v in combinations(range(l+1,u),t) if sum(v)==b]==[want]
    X=sorted(Y+[156,341]);g=[y-x for x,y in zip(X,X[1:])]
    assert g==sorted(set(g)) and 28<min(g)<=max(g)<=56
    assert X[8]-X[0]==X[-1]-X[4]==341
    print('retained 45; forced collision',X[8]-X[0])
