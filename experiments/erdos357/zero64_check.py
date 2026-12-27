from itertools import accumulate,product
from random import Random
import sys

words=['9ef26eec6eec9ef2','9ef26eec9eec9ef2','9ef26ef26eec9ef2',
       '9ef26ef29eec9ef2','b96db6ad799ece73']
def points(w):
    return [8*j+i for j,b in enumerate(bytes.fromhex(w)) for i in range(8) if b>>i&1]
W=list(map(points,words))
W.append(sorted(-i%64 for i in W[-1]))
V=W[3]
J={4:[3,4,5,7,8,9,11,12],5:[3,4,6,7,8,9,10,11]}

def sums(y,v):return [sum(y[i:i+v]) for i in range(len(y)-v+1)]

def check():
    if len(sys.argv)>1:
        with open(sys.argv[1]) as f:assert sorted(f.read().split())==sorted(words)
    assert len({tuple(w) for w in W})==6
    assert all(sorted(-x%64 for x in a) in W for a in W)
    for a in W:
        assert not {-x%64 for x in sums(a+a[:3],4)}&set(a)
        assert max(y-x for x,y in zip(a,a[1:]))<23
    assert sum(V)==1280
    for v,sign in [(4,-1),(16,1)]:
        residues={sign*x%64 for x in sums(V+V[:v-1],v)}
        print(v,sorted(residues));assert not residues&set(V)
    for i,a in enumerate(W):
        mandatory=range(4) if i>=4 else (1,2)
        costs=[]
        for h in mandatory:
            for t,b in enumerate(W):
                if t==i and i>=4:continue
                # Exact sums on a lifted target block at -1-h.
                costs.append(sum(64*(1+h)-x in b for x in sums(a,4))+
                             sum(256*(1+h)-x in sums(b,4) for x in sums(a,16)))
        assert min(costs)>=4
        print('type, min forced hits:',i,min(costs))
        if i in J:
            certain=[j for j in J[i] if all(any(x-64*j in b[:21] for x in sums(a,16)) for b in W)]
            assert all(any(x-64*j in a[:21] for x in sums(a,16)) for j in J[i])
            lost=[sum(j//4==h and j not in certain for j in J[i]) for h in range(4)]
            assert max(lost)<=2 and len(set(J[i]))==8
            print('universal, exceptions per branch:',certain,lost)

def count(blocks):
    R=64*len(blocks);y=[64*k+x for k,a in enumerate(blocks) for x in a];r=len(y)
    assert R==2*r
    z=y+[x+R for x in y];s=list(accumulate(z,initial=0))
    good=set();best=-10**12
    for i in reversed(range(2*r)):
        best=max(best,z[i]-23*i)
        if i<r and best==z[i]-23*i:good.add(z[i])
    Y=set(y);neg={-(s[i+4]-s[i])%(4*R) for i in range(r)}
    h=sum(-(s[i+4]-s[i])%R in Y for i in range(r))
    c=sum((s[i+16]-s[i])%(4*R) in neg for i in range(r))
    d=sum((s[i+16]-s[i])%R in good for i in range(r))
    assert 440*(2*(h+c)+d)>=3*R and 880*(h+c+d)>=3*R
    return h,c,d

if __name__=='__main__':
    check()
    trials=[count([[],*w]) for w in product(W,repeat=4)]
    print('one empty at 0:',len(trials),min(map(sum,trials)))
    rng=Random(357)
    for n in (5,31,128):
        seq=[V]*(4*n)+[[]]*n;rng.shuffle(seq)
        h,c,d=count(seq);assert h==d==0 and c>=16*n
        mixed=[rng.choice(W) if b else [] for b in seq]
        print('n, V, mixed:',n,(h,c,d),count(mixed))
