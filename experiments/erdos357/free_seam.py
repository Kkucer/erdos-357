from itertools import combinations,product
from random import Random
from seam_search import build,sidon

def reduce_common(Y,O):
    Y=Y.copy();R=[]
    for rows in O:
        common=set.intersection(*map(set,rows))
        Y.extend(common);R.append([tuple(sorted(set(row)-common)) for row in rows])
    return sorted(Y),R

def test(Y,O):
    if not sidon(Y):return
    def ok(X):return sidon(Y+[x for row in X for x in row])
    O=[[row for row in rows if ok([row])] for rows in O]
    if not all(O):return
    witness=None
    for X in product(*O):
        if ok(X):return
        if witness is None and all(ok(z) for z in combinations(X,3)):witness=X
    return witness

def search():
    rng=Random(357);seen=0
    for _ in range(1500000):
        d=rng.randrange(85,170);s=rng.randint(1,3);a=[rng.randrange((3*d+1)//2,16*d//10)]
        steps=[];x=0
        for i in range(4):
            g=a[-1];t=rng.randrange(3,7);r=g+s+t+rng.randint(3,6)
            lo=t*(g+s)+t*(t+1)//2;hi=t*r-t*(t+1)//2
            b=rng.choice([lo+2,hi-2,lo+2,hi-2,lo+3,hi-3]);x+=2*g+s+b
            if r+s>2*d or x%d+r>=2*d:break
            steps.append((t,b));a.append(r)
        if len(steps)!=4:continue
        res=build(d,a,s,steps)
        if not res:continue
        Y,O=reduce_common(*res);seen+=1
        W=test(Y,O)
        if W:
            print('found',seen,d,a,s,steps,Y,O,W);return
    print('tested',seen)

def verify():
    a=[175,187,199,210,220];steps=[(7,1277),(7,1361),(6,1236),(5,1080)]
    Y,O=reduce_common(*build(116,a,2,steps))
    for (t,b),l,r in zip(steps,a,a[1:]):
        assert (t-1)*(r-1)<b<(t+1)*(l+3)
    assert sidon(Y) and all(not set.intersection(*map(set,rows)) for rows in O)
    from collections import Counter
    stats=Counter()
    for X in product(*O):
        Z=sorted(Y+[x for row in X for x in row]);g=[y-x for x,y in zip(Z,Z[1:])]
        assert g==sorted(set(g)) and 116<min(g)<=max(g)<=232
        k=next((k for k in range(1,5) if any(not sidon(Y+[x for row in sub for x in row]) for sub in combinations(X,k))),0)
        stats[k]+=1
        if k==4:assert (709,2388,4172,5851) in product(*X)
    assert stats[0]==0 and stats[4]==1
    print('retained',len(Y),'options',list(map(len,O)),'minimal',sorted(stats.items()))

if __name__=='__main__':verify()
