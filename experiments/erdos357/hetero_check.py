from itertools import product
from random import Random
from zero64_check import points, sums, W, J

P=points('e5799ee5799ee5799ee5d673')
ABC=[points(x) for x in ('e5799ee5799ee579','9ee5d673e5799ee5','799ee5799ee5d673')]
D=W+ABC
def neg(a,b,d):
    return sum(-x%d in b for x in sums(a+[d+x for x in a[:3]],4))

def local():
    shifts=[sorted((x+t)%96 for x in P) for t in (0,32,64)]
    matrix=[[neg(a,b,96) for b in shifts] for a in shifts]
    print('96 phase table',matrix)
    assert matrix==[[0,48,54],[48,54,0],[54,0,48]]
    y=[64*k+x for k,a in enumerate(ABC) for x in a]
    assert y==P+[x+96 for x in P] and neg(y,y,192)==0
    assert [neg(a,a,64) for a in ABC]==[25,16,23]
    costs=[]
    for i,a in enumerate(D):
        assert all(sum(8*k<=x<8*k+8 for x in a)==5 for k in range(8)) if i!=5 else len(a)==40
        branches=range(4) if i in J else (1,3) if i==6 else (1,2)
        costs.append(min(sum(64*(1+h)-x in b for x in sums(a,4))+
                         sum(256*(1+h)-x in sums(b,4) for x in sums(a,16))
                         for h in branches for t,b in enumerate(D) if t!=i or i not in J))
        if i in J:
            def hit(j,b):return any(x-64*j in b[:21] for x in sums(a,16))
            assert all(hit(j,a) for j in J[i])
            universal=[j for j in J[i] if all(hit(j,b) for b in D)]
            lost=[sum(j//4==h and j not in universal for j in J[i]) for h in range(4)]
            print(i,universal,lost)
            assert max(lost)<=3
    print('minimum costs',costs)
    assert costs==[3,3,3,3,1,4,1,1,1]
    assert max(64+b[0]-a[-1] for a,b in product(D,repeat=2))<=4
    assert max(y-x for a in D for x,y in zip(a,a[1:]))<=4

def test(blocks):
    R=64*len(blocks);n=R//320
    y=[64*k+x for k,a in enumerate(blocks) for x in a];r=len(y)
    assert R==2*r
    z=y+[x+R for x in y];Y=set(y);good=set();best=-100*R
    for i in reversed(range(2*r)):
        best=max(best,z[i]-23*i)
        if i<r and z[i]-23*i==best:good.add(z[i])
    bad=r-len(good);assert 19*bad<=64*n
    f=sums(z[:r+3],4);g=sums(z[:r+15],16)
    short={-x%(4*R) for x in f}
    h=sum(-x%R in Y for x in f);c=sum(x%(4*R) in short for x in g);d=sum(x%R in good for x in g)
    assert 190*(h+c+d)>=31*n
    return h,c,d,bad

if __name__=='__main__':
    local()
    print('one empty at zero, minimum sum:',min(sum(test([[],*w])[:3]) for w in product(D,repeat=4)))
    rng=Random(357)
    for n in (1,9,64):
        groups=[ABC]*(4*n)+[[[],[],[]]]*n;rng.shuffle(groups)
        result=test(sum(groups,[]));assert result[0]==0 and result[1]>=12*n
        mixed=[rng.choice(D) for _ in range(4*n)]+[[]]*n;rng.shuffle(mixed)
        print(n,'ABC, mixed, clustered:',result,test(mixed),test(D[:1]*(4*n)+[[]]*n))
