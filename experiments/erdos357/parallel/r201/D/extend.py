import sys
from collections import defaultdict

edges=defaultdict(list)
rounds=[]
for line in sys.stdin:
    if '->' in line:
        a,b=line.split('->')
        edges[tuple(map(int,a.split()))].append(tuple(map(int,b.split())))
    else:
        rounds.append(line.strip())
        print(line.strip())
assert rounds[-1]=='9 96 174'
assert len(edges)<=96 and sum(map(len,edges.values()))==174

def points(mask,offset):
    return tuple(i+offset for i in range(mask.bit_length()) if (mask>>i)&1)

def ok(path):
    sums=set()
    for j,(off,width,w,stride) in enumerate(((0,9,3,4),(3,6,4,3),(7,6,6,2))):
        p=points(path[0][j],off)
        for i,t in enumerate(path[1:]):
            p+=points(t[j]>>(width-w),off+width+i*w)
        new=set()
        for i in range(len(p)):
            s=0
            for k in range(1,len(p)-i+1):
                s+=p[i+k-1]
                key=(12*k//stride,s)
                if key in sums:return False
                new.add(key)
        sums.update(new)
    return True

paths=[(x,) for x in edges]
for d,expected in enumerate((174,65,16,1,0),1):
    paths=[p+(y,) for p in paths for y in edges[p[-1]] if ok(p+(y,))]
    print(d,len(paths))
    assert len(paths)==expected
    if len(paths)==1: print(paths[0])
