from itertools import combinations
from hetero_check import D,J,sums,neg

def profile(a):
    points=sum(1<<i for i in a)
    four=sums(a,4);long=sums(a,16)
    target=sum(1<<i for i in four)
    needs=[]
    for h in range(4):
        q=h+1
        f=sum(1<<(64*q-i) for i in four if 0<=64*q-i<64)
        g=sum(1<<(256*q-i) for i in long if 0<256*q-i<256)
        needs.append((f,g))
    return points,target,needs

def live(src,dst):
    return sum(1<<h for h,(f,g) in enumerate(src[2]) if f&dst[0] or g&dst[1])

def expand():
    family=list(map(profile,D)); allowed=[15]*len(D)
    for i,p in enumerate(family):
        for j,q in enumerate(family):
            if i!=j or i not in J:allowed[i]&=live(p,q)
    assert all(x==15 if i in J else bin(x).count('1')>=2 for i,x in enumerate(allowed))
    candidates=set()
    for i,a in enumerate(D):
        if i in J:continue
        for k in range(8):
            for b in combinations(range(8),5):
                candidates.add(tuple(a[:5*k]+[8*k+x for x in b]+a[5*k+5:]))
    chosen=[]
    for w in sorted(candidates):
        a=list(w)
        if a in D or a[0]>1 or a[-1]<61 or max(y-x for x,y in zip(a,a[1:]))>4:continue
        if not all(any(s-64*j in a[:21] for s in sums(D[i],16)) for i,j in [(4,5),(5,4),(5,6),(5,10)]):continue
        p=profile(a);mask=live(p,p);next_masks=[]
        for i,q in enumerate(family):
            mask&=live(p,q);m=allowed[i]&live(q,p)
            if bin(mask).count('1')<2 or bin(m).count('1')<2 or (i in J and m!=15):break
            next_masks.append(m)
        else:
            family.append(p);allowed=next_masks+[mask];chosen.append(a)
    print('candidates, family, new positive:',len(candidates),len(family),sum(neg(a,a,64)>0 for a in chosen))
    return D+chosen

def verify(family):
    # Rebuild each target as a tagged set and test the sums as integers.
    targets=[set(a)|{256+x for x in sums(a,4)} for a in family]
    assert len(set(map(tuple,family)))==len(family)==2044
    for i,a in enumerate(family):
        assert len(a)==40 and a[0]<=1 and a[-1]>=61 and max(y-x for x,y in zip(a,a[1:]))<=4
        assert all(any(x-64*j in a[:21] for x in sums(D[t],16)) for t,j in [(4,5),(5,4),(5,6),(5,10)])
        count=0
        for q in range(1,5):
            need={64*q-x for x in sums(a,4) if 0<=64*q-x<64}
            need.update(256+256*q-x for x in sums(a,16) if 0<256*q-x<256)
            count+=all((i in J and i==j) or not need.isdisjoint(b) for j,b in enumerate(targets))
        assert count>=(4 if i in J else 2)
    print('independent set check passed')

if __name__=='__main__':verify(expand())
