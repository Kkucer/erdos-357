from collections import Counter
from random import Random

def check(d,p,z,selected):
    M=2*p*p
    def mark(k,j):return 16*M*(p*(6*d*k+z[k])+(16*d+k)*j)+2*p*j*j+j
    groups=Counter();rows={};seen={};pairs=0;collision=None
    for k,j in sorted(selected):
        assert 0<=k<d and 0<=j<p
        key=(j,k%p);groups[key]+=1
        for l in rows.setdefault(key,[]):
            m=(k-l)//p
            v=z[k]-z[l]+m*j
            diff=mark(k,j)-mark(l,j)
            assert diff==16*M*p*(6*d*(k-l)+v) and 0<=v+d<3*d
            if diff in seen and collision is None:collision=(seen[diff],(l,k,j))
            seen[diff]=(l,k,j);pairs+=1
        rows[key].append(k)
    K=len(selected)
    assert K*K<=p*p*(K+2*pairs)
    assert pairs==sum(c*(c-1)//2 for c in groups.values())
    if collision is None:assert pairs*p<=3*d*d and K*K<=p*p*K+6*p*d*d
    return collision

if __name__=='__main__':
    d,p=11,5
    witness=check(d,p,[k*k%d for k in range(d)],[(0,0),(5,0),(1,1),(6,1)])
    assert witness==((0,5,0),(1,6,1));print('collision (low,high,column):',witness)
    rng=Random(357);hits=0
    for _ in range(300):
        d,p=rng.randrange(2,100),rng.randrange(2,25)
        selected=[(k,j) for k in range(d) for j in range(p) if rng.randrange(5)==0]
        hits+=check(d,p,[rng.randrange(d) for k in range(d)],selected or [(0,0)]) is not None
    print('random tests, same-class collisions:',300,hits)
