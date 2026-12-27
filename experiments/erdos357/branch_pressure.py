from extend_types import D,J,profile,live,combinations,sums
from collections import Counter
from functools import reduce
from operator import and_

def family():
    F=set()
    for i,a in enumerate(D):
        if i in J:continue
        for k in range(8):
            for b in combinations(range(8),5):
                F.add(tuple(a[:5*k]+[8*k+x for x in b]+a[5*k+5:]))
    return [list(a) for a in sorted(F) if a[0]<=1 and a[-1]>=61
            and max(y-x for x,y in zip(a,a[1:]))<=4
            and all(any(s-64*j in a[:21] for s in sums(D[i],16))
                    for i,j in [(4,5),(5,4),(5,6),(5,10)])
            and all(live(profile(D[i]),profile(a))==15 for i in J)]

def size(m):return bin(m).count('1')
if __name__=='__main__':
    F=family();Q=list(map(profile,F+D[4:6]));L=[]
    for p in Q[:-2]:
        T=[(j,b) for j,q in enumerate(Q) for b in [live(p,q)] if b!=15]
        L.append((reduce(and_,(b for j,b in T),15),T))
    bad={i for i,(m,t) in enumerate(L) if size(m)<2}
    print(len(F),len(bad),Counter(m for m,t in L))
    assert (len(F),len(bad))==(2481,376)
    S={i for i in bad if L[i][0]}
    assert len(S)==367
    actual=[i for i in range(len(F)) if L[i][0]]
    print('restricted family, actual single branches:',len(actual),sum(size(reduce(and_,(b for j,b in L[i][1] if j<len(L) and L[j][0]),15))==1 for i in S))
    while S:
        T={i for i in S if size(reduce(and_,(b for j,b in L[i][1] if j in S),15))<2}
        print('peel',len(S),len(T))
        if S==T:break
        S=T
    assert len(S)==30
    print('core',Counter(L[i][0] for i in S))
    def possible(i,h,j):return not (live(Q[i],Q[j])>>h&1)
    def safe(i,h,j):
        for l in range(4):
            if L[j][0]>>l&1:continue
            if not any(possible(j,l,k) and not any(x-64*(4*h+3-l) in F[k][:21] for x in sums(F[i],16)) for k in S):return False
        return True
    survivors=[i for i in S if all(L[i][0]>>h&1 or any(possible(i,h,j) and safe(i,h,j) for j in S) for h in range(4))]
    print('two-step survivors',survivors);assert not survivors
    # Recheck via tagged sets instead of bit shifts, including all absent edges.
    targets=[set(a)|{256+x for x in sums(a,4)} for a in F+D[4:6]]
    for i,a in enumerate(F):
        masks=dict(L[i][1])
        for h in range(4):
            need={64*(1+h)-x for x in sums(a,4) if 0<=64*(1+h)-x<64}
            need.update(256+256*(1+h)-x for x in sums(a,16) if 0<256*(1+h)-x<256)
            assert all(bool(masks.get(j,15)&(1<<h)) != need.isdisjoint(b) for j,b in enumerate(targets))
    print('tagged target check passed')
