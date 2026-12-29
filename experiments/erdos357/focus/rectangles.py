"""Exact classification of overlaps in a two-row, four-column rectangle.

Letters U,V name the left and right output endpoints. An arrow a->b
identifies end (0,a) with end (1,b) of the same type. No input rank is
identified with an output rank. Check the paper proof for realizability.
"""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import csv
import sys


def matchings(k):
    for f in product(range(-1, k), repeat=k):
        m = tuple((a, b) for a, b in enumerate(f) if b >= 0)
        if all(a != b for a, b in m) and len({b for a, b in m}) == len(m):
            yield m


def representatives(k):
    ms = list(matchings(k))
    names = list(permutations(range(k)))
    def rename(m, p):
        return tuple(sorted((p[a], p[b]) for a, b in m))
    action = {m: [rename(m, p) for p in names] for m in ms}
    return Counter(min(zip(action[u], action[v])) for u in ms for v in ms
                   if set(u).isdisjoint(v))


def add(x, y, sign=1):
    return tuple(a + sign*b for a, b in zip(x, y))


def graph(k, pair):
    uv = {}
    for name, links in zip('uv', pair):
        for r, c in product(range(2), range(k)):
            uv[name,r,c] = name + str(r*k+c)
        for a, b in links:
            uv[name,1,b] = uv[name,0,a]
    edges = [(uv['u',r,c], uv['v',r,c], r, c)
             for r, c in product(range(2), range(k))]
    return edges


def classify(k, pair):
    edges = graph(k, pair)
    # formal coordinates: i0,i1,j0,...,d, one free origin per component
    size = 3+k+len(edges)
    def unit(idx):
        return tuple(int(t == idx) for t in range(size))
    coeff = {'i0':unit(0), 'i1':unit(1)}
    coeff.update({'j'+str(c):unit(2+c) for c in range(k)})
    adj = {}
    for u,v,r,c in edges:
        label = add(add(unit(c+2),unit(r),-1),unit(k+2))
        adj.setdefault(u,[]).append((v,label,1))
        adj.setdefault(v,[]).append((u,label,-1))
    parts = []
    for start in sorted(adj):
        if start in coeff:
            continue
        coeff[start] = unit(k+3+len(parts))
        queue = [start]
        for t in queue:
            for s, label, sign in adj[t]:
                value = add(coeff[t],label,sign)
                if s in coeff:
                    if value != coeff[s]:
                        error = add(value,coeff[s],-1)
                        assert abs(error[0]) >= 2 and error[0] == -error[1]
                        return 'cycle', str(abs(error[0]))
                else:
                    coeff[s] = value
                    queue.append(s)
        parts.append(len(queue)-1)
    seen = {}
    for a,b in permutations(coeff,2):
        v = add(coeff[a],coeff[b],-1)
        if v in seen:
            return 'collision', '%s-%s=%s-%s' % (*seen[v],a,b)
        seen[v] = (a,b)
    assert sum(parts) == len(edges)
    return 'realizable', '+'.join(map(str,sorted(parts,reverse=True)))


def table(k=4):
    result = []
    for pair,count in sorted(representatives(k).items()):
        u,v = [' '.join(str(a)+str(b) for a,b in m) for m in pair]
        result.append((u,v,count,*classify(k,pair)))
    return result


if __name__ == '__main__':
    rows = table()
    assert len(rows) == 317 and sum(x[2] for x in rows) == 6997
    print('types',Counter(r[3] for r in rows))
    print('labelled', {s:sum(c for _,_,c,t,_ in rows if s==t) for s in sorted({r[3] for r in rows})})
    print('collisions', [r for r in rows if r[3]=='collision'][:5])
    path = Path(__file__).with_name('rectangles.csv')
    full = [('U','V','multiplicity','result','witness')]+rows
    if sys.argv[1:] == ['--write']:
        with path.open('w',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows(full)
    with path.open(newline='') as f:
        assert list(csv.reader(f)) == [list(map(str,r)) for r in full]
    print('RECTANGLES_OK')
