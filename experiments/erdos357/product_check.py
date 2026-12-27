from itertools import combinations, accumulate
from math import prod

def check(a):
    S=list(accumulate(a,initial=0));m=len(a)
    if len({y-x for x,y in combinations(S,2)})!=m*(m+1)//2:return False
    for r in (1,2,3):
        seen=set()
        for i in range(m-r+1):
            A=S[i+r]-S[i]
            if all(i>=p*r//2-r//2 and i+r*(p+1)//2<=m and
                   S[i+r*(p+1)//2]-S[i-r*(p-1)//2]==p*A for p in (3,5)):
                for p in (3,5):
                    if A%p==0:
                        assert A//p not in seen
                        seen.add(A//p)
    for Q in (1,2):
        for e in (-999,0,3,999):
            hits=[(t,Q*(S[i+t]-S[i])-e) for t in range(1,m+1) for i in range(m+1-t)
                  if (Q*(S[i+t]-S[i])-e)%t==0]
            assert len(set(z for t,z in hits))==len(hits)
            assert all(Q*t-e<=z<=Q*t*a[-1]-e for t,z in hits)
    return True

if __name__=='__main__':
    print('legal',sum(check(a) for m in range(1,16) for a in combinations(range(1,16),m)))
    P=[2,3,5,7,11,13,17,19,23,29,31]
    C=prod(p**4 for p in P[:3]);good=0
    for t in range(1,1025):
        if any(t%p**4==0 for p in P[:3]) or any(t%(p*p)==0 for p in P[3:]):continue
        u=t
        for p in P[:3]:
            while u%p==0:u//=p
        assert C*u%t==0 and all(u%(p*p) for p in P)
        good+=1
    print('good lengths',good)
