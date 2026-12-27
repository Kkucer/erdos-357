"""Exact common refinements of finite initial levels of the paused trees."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import accumulate


def levels(n, M, depth, pause):
    # A leaf has n ranks. Labels depend on path but never on copy index.
    nodes = [(2*n, 1)]
    result = []
    for k in range(depth+1):
        scale = (2*M)**(depth-k)
        ends = list(accumulate((x*scale for x,_ in nodes), initial=0))
        result.append((ends, nodes))
        if k < depth:
            children = []
            for x,p in nodes:
                a = 0 if pause and (p+3*k)%5==0 else 1-2*(p%2)
                children.extend([(x+a,2*p),(x-a,2*p+1)]*M)
            nodes = children
    return result


def check(n, M, depth, u, pause):
    assert n > 3*depth  # no early stopping in this prefix
    tree = levels(n, M, depth, pause)
    R = tree[0][0][-1]
    offset = u*(u-1)//2+u-1
    # Coordinates in units 1/u. A cell has constant labels and signs.
    cuts=[]
    for ends,_ in tree:
        cuts.append(sorted({u*x for x in ends} |
                           {(x-offset+c*R)%(u*R) for x in ends[:-1] for c in range(u)}))
    pairs=set()
    atoms=[]
    for l,r in zip(cuts[-1],cuts[-1][1:]):
        z=[[],[]]
        paths=[]
        for side,t in enumerate((l//u,(l+offset)%R)):
            prev=None
            for ends,nodes in tree:
                x,p=nodes[bisect_right(ends,t)-1]
                if prev is not None:
                    z[side].append(F(x-prev)-F(int(x!=prev),prev))
                prev=x
            paths.append(p)
        pairs.add(tuple(paths))
        atoms.append((l,r-l,z))
    if M==1 and not pause:
        assert len(pairs)<=(u+1)*2**depth
    varied=0
    tests=0
    peak_energy=F(0)
    for side in (0,1):
        running=[F(0)]*len(atoms)
        peak=[F(0)]*len(atoms)
        mass=0
        for k in range(depth):
            active=sum(w for _,w,z in atoms if z[side][k])
            mass+=active
            assert sum(w*z[side][k] for _,w,z in atoms)==0
            for j in range(k+1):
                sums=[F(0)]*(len(cuts[j])-1)
                for l,w,z in atoms:
                    idx=bisect_right(cuts[j],l)-1
                    sums[idx]+=w*z[side][k]
                assert sum(map(abs,sums))*M**(k-j+1)<=400*active
                tests+=1
            # Last j is k. Accumulate conditional, not realized, increments.
            means=[s/(b-a) for s,a,b in zip(sums,cuts[k],cuts[k][1:])]
            for idx,(l,_,_) in enumerate(atoms):
                running[idx]+=means[bisect_right(cuts[k],l)-1]
                peak[idx]=max(peak[idx],abs(running[idx]))
        energy=sum(w*q*q for (_,w,_),q in zip(atoms,peak))
        if M>=4:
            assert energy*M<=120**2*mass
        peak_energy=max(peak_energy,energy/mass)
    if not pause:
        signs=[set() for _ in cuts[1]]
        for l,w,z in atoms:
            signs[bisect_right(cuts[1],l)-1].add(z[0][1]>0)
        varied=sum(b-a for a,b,s in zip(cuts[1],cuts[1][1:],signs) if len(s)>1)
        assert n*varied<=(2*n+1)*M*R
    return tests,len(pairs),F(varied,u*R),peak_energy


if __name__=='__main__':
    total=0
    for M,d in ((1,6),(2,4),(3,3),(4,3),(5,3)):
        t,p,var,energy=check(40,M,d,11,False)
        t2,_,_,paused=check(40,M,d,11,True)
        total+=t+t2
        print('M, depth, path pairs, source variable mass, max energy/active (ppm):',
              M,d,p,var,int(10**6*max(energy,paused)))
    print('signed cut bounds:',total)
