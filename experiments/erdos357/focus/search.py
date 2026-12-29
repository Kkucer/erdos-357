"""Search for partial domains where grids.md (5) permits a nonquadratic.

A search round is a chain of domain edits with an exact integer kernel test.
No modular rank estimates. Fixed PRNG, one certificate per round.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json
import random
import sys


@lru_cache(maxsize=30000)
def witness(g):
    # Kill the three-dimensional polynomial subspace by interpolation.
    if len(g) <= 3:
        return None
    index = {x:i for i,x in enumerate(g)}
    basis = {}
    for r in range(1, (g[-1]-g[0])//2+1):
        pairs = [x for x in g if x+r in index]
        for s in range(r,g[-1]-g[0]-r+1):
            origin = None
            for x in pairs:
                if x+s not in index or x+r+s not in index:
                    continue
                if origin is None:
                    origin = x
                    continue
                row = {}
                for base,sign in ((x,1),(origin,-1)):
                    for a,c in ((base,1),(base+r,-1),(base+s,-1),(base+r+s,1)):
                        j = index[a]
                        if j>=3:
                            row[j] = row.get(j,0)+sign*c
                row = {j:v for j,v in row.items() if v}
                while row:
                    i = max(row)
                    if i not in basis:
                        basis[i] = row
                        if len(basis)==len(g)-3:
                            return None
                        break
                    b = basis[i]
                    u,v = b[i],row[i]
                    common = gcd(u,v)
                    row = {j:(u*row.get(j,0)-v*b.get(j,0))//common for j in row.keys()|b.keys()}
                    row = {j:v for j,v in row.items() if v}
    f = [Fraction(0)]*len(g)
    f[next(i for i in range(3,len(g)) if i not in basis)] = Fraction(1)
    for i,b in sorted(basis.items()):
        f[i] = -sum(f[j]*v for j,v in b.items()) / b[i]
    den = lcm(*(v.denominator for v in f))
    return tuple(int(v*den) for v in f)


def verify(g,f):
    # Independent direct comparison by all quadruples, including r=s.
    assert tuple(sorted(set(g))) == g and not any(f[:3]) and any(f)
    z = dict(zip(g,f))
    d2 = {}
    for x in g:
        for y in g:
            if y<=x:
                continue
            for w in g:
                if w<=x or w+y-x not in z:
                    continue
                v = z[w+y-x]-z[w]-z[y]+z[x]
                assert d2.setdefault((y-x,w-x),v) == v


def optimize(n, seed, previous):
    rng = random.Random(seed)
    domain = set(range(n))
    tested = set()
    def test(s):
        key = tuple(sorted(s))
        tested.add(key)
        return witness(key) is not None
    g = set(previous) if previous else domain.copy()
    if previous:
        g.difference_update(rng.sample(sorted(g),2))
    while len(g)>4 and not test(g):
        g.remove(rng.choice(sorted(g)))
    if not test(g):
        g = {0,1,2,n-1}
    best = g
    for step in range(12):
        for a in rng.sample(sorted(domain-g),len(domain-g)):
            if test(g|{a}):
                g = g|{a}
        if len(g)>len(best):
            best = g
        # Escape inclusion-maximal traps, retain a nonquadratic witness.
        trial = g-set(rng.sample(sorted(g),min(1+step%3,len(g)-4)))
        if test(trial):
            g = trial
        else:
            g = best
    key = tuple(sorted(best))
    f = witness(key)
    verify(key,f)
    return dict(n=n,seed=seed,distinct_domains=len(tested),G=key,F=f)


def run():
    path = Path(__file__).with_name('search.jsonl')
    exact = {}
    for n in range(8,15):
        exact[n] = next(size for size in range(n,3,-1)
                        if any(witness(g) for g in combinations(range(n),size)))
    print('exact small maxima',exact,flush=True)
    results = []
    for n in range(8,33):
        best = ()
        for attempt in range(12):
            r = optimize(n,357000+len(results),best if attempt%3 else ())
            if len(r['G'])>len(best):
                best = r['G']
            results.append(r)
        print(n,len(best),best,flush=True)
        if n in exact:
            assert len(best)<=exact[n]
    assert len(results)==300
    data = ''.join(json.dumps(r,separators=(',',':'))+'\n' for r in results)
    if sys.argv[1:]==['--write']:
        path.write_text(data)
    assert data==path.read_text()
    print('SEARCH_OK',len(results),'rounds',sum(r['distinct_domains'] for r in results),'within-round distinct tests')


if __name__=='__main__':
    run()
