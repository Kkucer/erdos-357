from seam_search import build,sidon
from itertools import combinations,combinations_with_replacement,product
from collections import defaultdict,Counter

def check(d,a,s,steps,witness):
    Y,opts=build(d,a,s,steps)
    assert d<a[0] and a[-1]+s<=2*d
    groups={i:x for i,x in enumerate(opts)}
    points=[(y,None) for y in Y]+[(x,(i,j)) for i,rows in groups.items() for j,row in enumerate(rows) for x in row]
    sums=defaultdict(list);bans={}
    for (x,i),(y,j) in combinations_with_replacement(points,2):
        tags={i,j}-{None}
        for u,v,other in sums[x+y]:
            F=frozenset(tags|other)
            if len(dict(F))!=len(F) or sorted((x,y))==sorted((u,v)):continue
            bans[F]=sorted((x,y,u,v))
        sums[x+y].append((x,y,tags))
    minimal={F for F in bans if not any(G<F for G in bans)}
    W=frozenset(witness);assert W in minimal
    counts=Counter()
    for idx in product(*(range(len(rows)) for rows in opts)):
        tags=set(enumerate(idx));X=sorted(Y+[x for i,j in tags for x in opts[i][j]])
        gaps=[y-x for x,y in zip(X,X[1:])]
        assert gaps==sorted(set(gaps)) and d<min(gaps)<=max(gaps)<=2*d
        arity=min((len(F) for F in minimal if F<=tags),default=0)
        assert (arity==0)==sidon(X)
        counts[arity]+=1
    print(d,list(map(len,opts)),bans[W],sorted(counts.items()))

check(110,[165,172,182,195,205],3,[(2,341),(3,537),(5,951),(4,805)],[(1,2),(2,10),(3,0)])
check(102,[154,162,172,183,194],1,[(4,635),(4,669),(5,896),(5,945)],[(0,0),(1,0),(2,0),(3,4)])
check(112,[171,179,191,203,213],1,[(4,698),(4,730),(5,975),(5,1035)],list(enumerate([0]*4)))
a=[145,153,161,172,182];steps=[(4,596),(4,632),(5,843),(5,893)]
check(96,a,1,steps,list(enumerate([1,0,0,0])))
Y,O=build(96,a,1,steps)
for l,r,(t,b),rows,x in zip(a,a[1:],steps,O,[438,1666,2821,4049]):
    assert (t-1)*(r-1)<b<(t+1)*(l+2)
    assert len(rows)==2 and all(x in row for row in rows)
assert 438+4049==1666+2821
