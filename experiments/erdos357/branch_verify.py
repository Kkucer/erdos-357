"""Verify a supplied potential, without replaying the dynamic program."""
import sys
from branch_pressure import family,D,sums,combinations,J

full=sys.argv[2:]==['full']
if full:
    words=set()
    for i,a in enumerate(D):
        if i in J:continue
        for start in range(0,64,8):
            rest=set(a)-set(range(start,start+8))
            for b in combinations(range(start,start+8),5):
                words.add(tuple(sorted(rest.union(b))))
    F=list(map(list,sorted(words)))+D[4:6]
    assert len(F)==2865
    assert max(64+b[0]-a[-1] for a in F for b in F)<=7
    assert all(len(a)==40 and 0<=a[0]<a[-1]<64 and
               all(1<=y-x<=7 for x,y in zip(a,a[1:])) for a in F)
else:
    F=family()+D[4:6];assert len(F)==2483
    assert all(len(a)==40 and 0<=a[0]<=1 and 61<=a[-1]<64 and
               all(1<=y-x<=4 for x,y in zip(a,a[1:])) for a in F)
N=len(F)
F.append([])
targets=[set(a)|{256+x for x in sums(a,4)} for a in F]
short=[set(a if full else a[:30]) for a in F]
rows=[]
with open(sys.argv[1]) as f:
    for i,a in enumerate(F):
        for h in range(4):
            need={64*(1+h)-x for x in sums(a,4) if 0<=64*(1+h)-x<64}
            need.update(256+256*(1+h)-x for x in sums(a,16) if 0<256*(1+h)-x<256)
            expected={j for j,b in enumerate(targets) if b.isdisjoint(need)}
            data=list(map(int,next(f).split()));row=list(zip(data[::2],data[1::2]))
            assert len(data)==2*len(expected) and {j for j,v in row}==expected
            assert all(v<=w for (_,v),(_,w) in zip(row,row[1:]))
            rows.append(row)
    assert not f.read().strip()
minimum=joint=10**20;crossed=0
incoming=[[10**20]*4 for _ in F]
long=[set(sums(a,16)) for a in F]
def crossing(j,l,left,right):
    if N in (j,left,right):return False
    y=F[left][-3:]+[64+x for x in F[right][:3]]
    return any(256*(1+l)-v in long[j] for v in sums(y,4))
from functools import lru_cache
crossing=lru_cache(maxsize=200000)(crossing)
for idx,row in enumerate(rows):
    i,h=divmod(idx,4)
    avoid=[{x-64*(4*h+3-l) for x in sums(F[i],16)} for l in range(4)]
    for j,v in row:
        val=(j==N)*4**18-4*v
        chosen=[]
        for l,forbidden in enumerate(avoid):
            for pos,(k,w) in enumerate(rows[4*j+l]):
                if short[k].isdisjoint(forbidden):
                    val+=w;chosen.append((k,pos));break
            else:raise AssertionError('no empty target')
        minimum=min(minimum,val)
        if full:
            delta=0
            for l in (1,2,3):
                if crossing(j,l,chosen[l][0],chosen[l-1][0]):
                    # At least one minimizer must change, even before enforcing the other constraints.
                    def extra(a):
                        r=rows[4*j+a];i0=chosen[a][1]
                        return r[i0+1][1]-r[i0][1]
                    delta=max(delta,min(extra(l),extra(l-1)))
            crossed+=delta>0
            joint=min(joint,val+delta)
            incoming[j][h]=min(incoming[j][h],val+delta)
print('states, minimum, scale:',sum(map(len,rows)),minimum,4**18)
if full:
    print('strict crossing improvements, adjusted minimum:',crossed,joint)
    for g in (1,2,4):
        # All incoming edges to the same physical block share its type and successor list.
        print('gcd, minimum sum for four incoming edges:',g,
              min(g*sum(row[a::g]) for row in incoming for a in range(g)))
assert 2000*minimum>=(515 if full else 503)*4**18
