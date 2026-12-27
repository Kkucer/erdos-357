"""Actual five-block circles: enumerate self-compatible words before joining."""
from itertools import combinations,product
from hetero_check import D,J,sums

def words():
    alphabet=[sum(1<<x for x in b) for b in combinations(range(8),5)]
    seen=set()
    for i,a in enumerate(D):
        if i in J:continue
        w=bytearray(sum(1<<(x%8) for x in a if x//8==k) for k in range(8))
        for u,v in combinations(range(8),2):
            b=w.copy()
            for b[u],b[v] in product(alphabet,repeat=2):
                seen.add(bytes(b))
    return seen

def profile(w):
    if isinstance(w,list):return set(w),set(sums(w,4)),set(sums(w,16))
    a=[8*k+x for k,b in enumerate(w) for x in range(8) if b>>x&1]
    return set(a),set(sums(a,4)),set(sums(a,16))

def avoids(p,q):
    # -4k = k, 16k = k modulo 5. Offset of target from source in blocks.
    return not (any((-x)%320 in q[0] for x in p[1]) or
                any((-x)%1280 in q[1] or x%320 in q[0] for x in p[2]))

def graph(P):
    # Inverted bit indices for target values and for forbidden source values.
    full=(1<<len(P))-1
    data=[];occ={};ban={}
    for i,(a,f,g) in enumerate(P):
        target=a|{320+x for x in f}
        need={-x%320 for x in f}|{x%320 for x in g}|{320+(-x%1280) for x in g}
        data.append((target,need))
        for x in target:occ[x]=occ.get(x,0)|(1<<i)
        for x in need:ban[x]=ban.get(x,0)|(1<<i)
    G=[[] for _ in range(5)]
    for k in range(1,5):
        for target,need in data:
            bad=0
            for x in target:bad|=ban.get(x+64*(5-k) if x<320 else x+256*(5-k),0)
            for x in need:bad|=occ.get((x-64*k)%320 if x<320 else 320+(x-320-256*k)%1280,0)
            G[k].append(full^bad)
        print('offset, pairs:',k,sum(bin(x).count('1') for x in G[k]))
        for i in range(0,len(P),137):
            for j in range(0,len(P),149):
                x,y,_=P[j];a,b,_=P[i]
                forward=avoids(P[i],({v+64*k for v in x},{v+256*k for v in y}))
                backward=avoids(P[j],({v+64*(5-k) for v in a},{v+256*(5-k) for v in b}))
                assert bool(G[k][i]>>j&1)==(forward and backward)
    return G

def indices(x):
    while x:
        bit=x&-x;yield bit.bit_length()-1;x-=bit

def real(rows):
    a=[64*i+x for i,w in enumerate(rows) for x in sorted(w[0])]
    z=a+[320+x for x in a[:15]];f=sums(z[:163],4);g=sums(z,16)
    return (len(set(a)&{-x%320 for x in f}),len({x%1280 for x in f}&{-x%1280 for x in g}),
            len(set(a)&{x%320 for x in g}))

def search(P,G):
    triples=quads=0
    for i in range(len(P)):
        for j in indices(G[1][i]):
            for k in indices(G[2][i]&G[1][j]):
                triples+=1
                for l in indices(G[3][i]&G[2][j]&G[1][k]):
                    quads+=1
                    if not any(real([P[x] for x in (i,j,k,l)])):
                        print('zero:',i,j,k,l);return
    print('triples, quads, zero:',triples,quads,0)

if __name__=='__main__':
    family=words();print('two-byte family:',len(family))
    survivors=[w for w in sorted(family) if avoids((p:=profile(w)),p)]
    print('self-compatible:',len(survivors),[w.hex() for w in survivors[:3]])
    P=list(map(profile,survivors))+[profile(a) for a in D[4:6] if avoids(profile(a),profile(a))]
    print('including special words:',len(P))
    search(P,graph(P))
