"""Finite checks only; does not verify asymptotic statements or Erdős #357."""
from collections import Counter
from itertools import product, combinations
from math import isqrt
from pathlib import Path
import json

from rectangles import classify, graph, matchings
from search import verify


def graphs():
    counts = Counter()
    for u,v in product(matchings(4),repeat=2):
        if not set(u).isdisjoint(v):
            continue
        edges = graph(4,(u,v))
        succ = {a:b for x,y,r,c in edges for a,b in [(x,y) if r==0 else (y,x)]}
        assert len(succ)==8
        for _ in range(8):
            succ = {a:b for a,b in succ.items() if b in succ}
        result = classify(4,(u,v))[0]
        assert result==('cycle' if succ else 'realizable')
        counts[result]+=1
    assert counts=={'cycle':500,'realizable':6497}
    # Two disjoint paths of lengths six with identical formal differences.
    six = (((1,0),(2,1),(4,3),(5,4)),((0,1),(1,2),(2,0),(3,4),(4,5),(5,3)))
    assert classify(6,six)[0]=='collision'
    print('graphs',counts)


def quadratic():
    cnt = 0
    for N in range(400,100001,17):
        for B in {1,isqrt(N)//19}:
            for C in [1,N//2,N]:
                r=isqrt(N-1)+1
                r+=(1-r)%(2*B)
                s=r+2*B
                z=2*C+B*(2*r+2*B-1)
                y=(-z*pow(s,-1,r))%r
                x=(s*y+z)//r
                def Y(t):
                    return C*t+B*t*(t-1)//2
                assert Y(x+r)-Y(x)==Y(y+s)-Y(y) and max(x+r,y+s)**2<36*N
                cnt+=1
    print('quadratic identities',cnt)


def five():
    def diff(x,r,s):
        row=Counter([x,x+r+s])
        row.subtract([x+r,x+s])
        return row
    for r,s in combinations(range(1,101),2):
        left=diff(0,r,s)
        left.subtract(diff(0,r,r))
        left.subtract(diff(r,r,s-r))
        assert not any(left.values())
    for t in range(2,101):
        left=diff(0,t,t)
        left.subtract(diff(0,t-1,t+1))
        left.subtract(diff(t-1,1,1))
        assert not any(left.values())
    a = (0,2,2,0)
    for r,s in product(range(5),repeat=2):
        vals = {a[x]-a[(x+r)%5]-a[(x+s)%5]+a[(x+r+s)%5]
                for x in range(4) if 4 not in ((x+r)%5,(x+s)%5,(x+r+s)%5)}
        assert len(vals)==1
    rows=[json.loads(line) for line in Path(__file__).with_name('search.jsonl').read_text().splitlines()]
    assert len(rows)==len({r['seed'] for r in rows})==300
    for row in rows:
        assert len(row['G'])==len(row['F']) and 0<=min(row['G'])<=max(row['G'])<row['n']
        verify(tuple(row['G']),row['F'])
    print('five-point identities',4950+99,'residue pairs',25,'search witnesses',len(rows))


if __name__=='__main__':
    graphs()
    quadratic()
    five()
    print('FOCUS_FINITE_CHECKS_OK')
