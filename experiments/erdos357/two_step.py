from itertools import combinations,accumulate

U=int.from_bytes(bytes.fromhex('b96db6ad799ece73'),'little')
from collections import Counter

def words():
    for r in range(3):
        for a in combinations([1<<i for i in range(64) if U>>i&1],r):
            for b in combinations([1<<i for i in range(64) if not U>>i&1],r):
                yield U-sum(a)+sum(b)

def masks(w):
    p=list(accumulate((i for i in range(64) if w>>i&1),initial=0))
    H=[0]*4;S=[0]*16;L=[0]*4;F=0
    for i in range(37):
        x=p[i+4]-p[i]
        H[(x-1)//64]|=1<<(-x%64)
        F|=1<<x
    for i in range(25):
        x=p[i+16]-p[i]
        S[x//64]|=1<<(x%64)
        L[x//256]|=1<<(-x%256)
    return H,S,L,F

def crossing(a,b,S):
    # Adjacent child blocks h=2 then h=1 in increasing coordinate order.
    w=a|(b<<64)
    p=list(accumulate((i for i in range(128) if w>>i&1),initial=0))
    for v in (4,16):
        m=S[4:12] if v==4 else [0]*32
        for i in range(81-v):
            z=p[i+v]-p[i]
            j=8+(-z)//64 if v==4 else z//64
            m[j]|=1<<((-z if v==4 else z)%64)
        if any(bin(x&U).count('1')>2 for x in m):return v
    return 0

def solve():
    D={}; total=0
    for w in words():
        total+=1
        H,S,L,F=masks(w)
        if all(bin(x&U).count('1')<=2 for x in H+S):D[w]=(H,S,L,F)
    assert (total,len(D))==(216241,1135)
    print('total, D:',total,len(D))
    for extra in (False,True):
        G={a:[[b for b,(_,_,_,F) in D.items() if not (x&b or (extra and z&F))]
              for x,z in zip(H,L)] for a,(H,S,L,_) in D.items()}
        hist=Counter()
        for a,(_,S,_,_) in D.items():
            hist[sum(any(all(any(not c&S[4*h+3-l] for c in G[b][l]) for l in range(4)) for b in G[a][h]) for h in range(4))]+=1
        print('with C21:',extra,'viable:',sorted(hist.items()))
        assert hist==dict(enumerate([634,470,31] if extra else [549,512,74]))
        shallow=Counter()
        for a,(_,S,_,_) in D.items():
            count=sum(any(all(bin((D[b][0][l]|S[4*h+3-l])&U).count('1')<=2
                              for l in range(4)) for b in G[a][h]) for h in range(4))
            shallow[count]+=1
            if count==4:
                print('shallow survivor:',a.to_bytes(8,'little').hex())
                def options(h):
                    return [b for b in G[a][h] if all(bin((D[b][0][l]|S[4*h+3-l])&U).count('1')<=2 for l in range(4))]
                left,right=options(2),options(1)
                failures=Counter(crossing(b,c,S) for b in left for c in right)
                print('central pair:',len(left),len(right),failures)
                assert (len(left),len(right),failures[0])==(4,14,0)
        print('shallow:',sorted(shallow.items()))
        assert shallow==dict(enumerate([345,603,169,18] if extra else [173,562,349,50,1]))
        if not extra:
            live=set(D); sizes=[]
            for _ in range(5):
                live={a for a in live if all(any(b in live for b in row) for row in G[a])}
                sizes.append(len(live))
            print('one-step pruning within D:',sizes)
            assert sizes==[106,18,6,4,0]

def coverage():
    # Midpoints in the common mesh of all five inverse images.
    count=sum(all((-4)**i*(2*k+1)%2048<1536 for i in range(5)) for k in range(1024))
    assert count==243
    print('safe cells:',count,'/ 1024')

if __name__=='__main__':
    coverage()
    solve()
