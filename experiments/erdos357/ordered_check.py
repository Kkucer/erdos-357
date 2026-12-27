"""Integer tests for ordered prefixes and a fixed-carry 3:2 construction."""
from itertools import accumulate, product
from math import gcd
from collections import defaultdict, Counter


def screen(g,a,stats):
    p,m = len(g),sum(g)
    if 20*m<39*a*p:
        return
    stats['words']+=1
    b = list(accumulate(g*2,initial=0))
    f = [5*x-9*a*i for i,x in enumerate(b)]
    H = [min(f[i:i+p+1]) for i in range(p+1)]
    w = [y-x for x,y in zip(H,H[1:])]
    assert sum(w)==5*m-9*a*p and min(w)>=0
    good=[]
    bad=0
    for i,z in enumerate(w):
        if not z:
            continue
        low=failed=False
        for t in range(1,p+1):
            s=b[i+t]-b[i]
            assert 5*s>=9*a*t
            if low and 50*s>=179*a*t:
                failed=True
            if 50*s<=101*a*t:
                low=True
        if failed:
            bad+=z
        else:
            good.append(i)
    stats['bad weight']+=bad
    assert 15*bad<=7*a*p  # weights scaled by 5: 5*2*.22*.42/1.98
    assert 44*len(good)>=p
    rows=defaultdict(list)
    for i,j in product(good,repeat=2):
        rows[b[i]-b[j]].append((i,j))
    for row in rows.values():
        F,G=set(),set()
        for i,j in reversed(row):
            x,y=199*j-100*i,199*i-100*j
            assert x not in F or y not in G
            stats['repeats']+=int(x in F or y in G)
            F.add(x)
            G.add(y)
        stats['groups']+=1


def dual(g,stats):
    # Integer test for -g, a=10, q=-25, l=-19.9, h=-12.6.
    p,m=len(g),sum(g)
    if 10*m>231*p:
        return
    b=list(accumulate(g*2,initial=0))
    f=[25*i-x for i,x in enumerate(b)]
    H=[min(f[i:i+p+1]) for i in range(p+1)]
    w=[y-x for x,y in zip(H,H[1:])]
    assert sum(w)==25*p-m
    intervals=[]
    for i,z in enumerate(w):
        if z<=0:
            continue
        low=0
        for t in range(1,p+1):
            s=b[i+t]-b[i]
            assert 25*t>=s
            if low and 10*s<=126*t:
                intervals.append((i,i+low,i+t))
                break
            if 10*s>=199*t:
                low=t
    assert 730*sum(w[i] for i,_,_ in intervals)<=51*26*p
    stats['words']+=1
    stats['bad starts']+=len(intervals)
    short=cover=end=frontier=0
    for i,s,t in intervals:
        if i<end:
            continue
        end=s
        short+=s-i
        if s>frontier:
            stats['overlaps']+=int(i<frontier)
            cover+=t-i
            frontier=t
    assert 99*short<=26*cover and cover<=2*p+short


def counter(n):
    p,m=50*n*n,1000*n*n
    g=([12,24]*(5*n//2)+[33]*(10*n))*n+[30]*(10*n*n)+([20]*(3*n)+[10]*(22*n))*n
    assert len(g)==p and sum(g)==m
    b=list(accumulate(g[:-1],initial=2))
    D=2160*n*n+2
    rem=(D//2-sum(b))%(m//2)
    for level in range(1,61):
        for r in range(1,10*n*n):
            if rem and min(8*r,8*(10*n*n-r))>=level:
                b[15*n*n+r]+=1
                rem-=1
        if not rem:
            break
    assert rem==0 and (2*sum(b)-D)%m==0
    assert gcd(3*p+3,5*p+2)==gcd(3*p-2,5*p-3)==1
    b.extend([b[0]+m,b[1]+m])
    assert all(10<=b[i+1]-b[i]<=40 for i in range(p))
    src={b[j]+b[j+1]:j for j in range(p)}
    pairs=[(i,src[x]) for i in range(p) if (x:=sum(b[i:i+3])-D) in src]
    F=len({5*j-3*i for i,j in pairs})
    G=len({5*i-3*j for i,j in pairs})
    assert len(pairs)>=n*n//3 and max(F,G)<=10*n
    print('n,p,matches,F,G:',n,p,len(pairs),F,G)


if __name__=='__main__':
    stats=Counter()
    for p in range(2,9):
        for g in product(range(1,5),repeat=p):
            screen(g,1,stats)
    print('exhaustive:',dict(stats))
    special=Counter()
    for g in ([10]*10+[40]*80, [40]*100+[20]*199+[40]*100, [20]*199+[39]*20+[40]*80):
        screen(g,10,special)
    print('long:',dict(special))
    ds=Counter()
    for g in product((10,12,20,50,120),repeat=7):
        dual(g,ds)
    dual([20]+[10]*3+[20]+[10]*40+[400],ds)
    dual([20,10,10,10,25,25,25]+[10]*40,ds)
    assert ds['overlaps']>0
    print('dual:',dict(ds))
    for n in (12,24,48,96):
        counter(n)
