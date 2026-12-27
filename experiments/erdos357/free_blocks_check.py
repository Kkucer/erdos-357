from itertools import combinations,accumulate,product
from collections import defaultdict,Counter

L=list(combinations(range(8),5))

def sums(word,w):
    z=[8*i+x for i,A in enumerate(word) for x in A]
    assert len(z)>=w+4
    return {sum(z[i:i+w]) for i in range(5)}

def trim(P):
    n=0
    while P:
        X={x[:-1] for x in P};Y={x[1:] for x in P}
        Q=[x for x in P if x[1:] in X and x[:-1] in Y]
        if len(P)==len(Q):break
        P=Q;n+=1
    return P,n

def extend(P):
    D=defaultdict(list)
    for x in P:D[x[:-1]].append(x[-1])
    return [x+(y,) for x in P for y in D[x[1:]]]

def run(t,balanced=False):
    P=[(x,y) for x in L for y in L]
    if balanced:
        def gap(x,y):
            z=x+tuple(8+a for a in y)
            return max(b-a for a,b in zip(z,z[1:]))
        P=[p for p in P if gap(*p)<=2]
    depth=0
    for v in (1,4):
        while 5*len(P[0])<4*v+4:
            P=extend(P)
        F={-x%(8*v) for x in sums([t]*((v+8)//5),v)}
        P=[word for word in P if not {x%(8*v) for x in sums(word,4*v)}&F]
        P,n=trim(P);depth+=n
        if not P:return v,depth
    return 'open',depth

W=('BABADEFABCBABC','BABCBABADEFABC','T'*14)
codes=dict(zip('ABCDEFT',('01234','12567','01236','12345','03456','34567','01357')))

def points(word):
    return [8*k+int(x) for k,c in enumerate(word) for x in codes[c]]

def prefix(word,m):
    return list(accumulate((70*x-112*i-m for i,x in enumerate(points(word))),initial=0))

def certificate():
    p=[prefix(w,3) for w in W[:2]]
    t=prefix('T',0)
    bounds=[(min(f),max(f),f[-1]) for f in p+[t]]
    print('prefix extrema and totals:',bounds)
    assert bounds==[(-288,455,0),(-348,395,0),(-56,0,0)]
    for v in (1,4,16,64):
        count=0
        for i,j,a,b in product(range(70),range(5),range(2),range(2)):
            k,h=divmod(i+4*v,70)
            if k==0 and a!=b:continue
            e=p[b][h]-p[a][i]+t[(j+v)%5]-t[j]
            value=v*(448*i+112*j+952*v-268)+e
            # Independently sum the actual windows, filling complete words by P.
            word=W[a] if k==0 else W[a]+W[0]*(k-1)+W[b]
            assert value==70*(sum(points(word)[i:i+4*v])+sum(points('T'*(v+1))[j:j+v]))
            assert value%(560*v)!=0
            count+=1
        print('v, checked, matches:',v,count,0)

def table():
    rows=[]
    for w in W:
        y=points(w)
        row=[]
        for target in W:
            z=set(points(target))
            row.append([sum(112*h-sum(y[i:i+4]) in z for i in range(67)) for h in range(1,5)])
        print(w,row)
        rows.append(row)
    for i,j in product(range(3),repeat=2):
        assert min(rows[i][j])>=[[10,10,0],[10,10,0],[6,6,15]][i][j]
    checked=0
    for n in range(1,8):
        for word in product(range(3),repeat=n):
            y=points(''.join(W[i] for i in word));Y=set(y)
            z=y+y[:3]
            hits=sum(-sum(z[i:i+4])%(112*n) in Y for i in range(len(y)))
            internal=sum(rows[a][word[(-4*k-h)%n]][h-1] for k,a in enumerate(word) for h in range(1,5))
            assert hits>=internal>=12*n
            checked+=1
    print('cyclic words checked:',checked)

if __name__=='__main__':
    results={t:run(t) for t in L}
    hard=[t for t in L if results[t][0]=='open']
    assert hard==[(0,1,3,5,7),(1,3,4,5,7)]
    assert set(hard[1])=={(-x-28)%8 for x in hard[0]}
    assert all(d<=3 for v,d in results.values() if v!='open')
    restricted=Counter(run(t,True) for t in L)
    assert restricted=={(1,0):40,(1,1):16}
    print('pruning:',Counter(results.values()),'gap <= 2:',restricted)
    certificate()
    table()
