"""Verify a supplied potential, without replaying the dynamic program."""
import sys
from branch_pressure import family,D,sums

F=family()+D[4:6];N=len(F);assert N==2483
assert all(len(a)==40 and 0<=a[0]<=1 and 61<=a[-1]<64 and
           all(1<=y-x<=4 for x,y in zip(a,a[1:])) for a in F)
F.append([])
targets=[set(a)|{256+x for x in sums(a,4)} for a in F]
short=[set(a[:30]) for a in F]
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
minimum=10**20
for idx,row in enumerate(rows):
    i,h=divmod(idx,4)
    avoid=[{x-64*(4*h+3-l) for x in sums(F[i],16)} for l in range(4)]
    for j,v in row:
        val=(j==N)*4**18-4*v
        for l,forbidden in enumerate(avoid):
            for k,w in rows[4*j+l]:
                if short[k].isdisjoint(forbidden):
                    val+=w;break
            else:raise AssertionError('no empty target')
        minimum=min(minimum,val)
print('states, minimum, scale:',sum(map(len,rows)),minimum,4**18)
assert 2000*minimum>=503*4**18
