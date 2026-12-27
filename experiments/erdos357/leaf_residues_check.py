"""Exact residue moments and physical-coordinate correlation checks."""
from itertools import accumulate, product


def moment(n,k):
    # E[11 sum_a count[a]^2 - n^2], multiplied by (3n)^(n-1).
    base=3*n
    v=[1]+[0]*10
    pairs=n
    for d in range(1,n):
        v=[(base-k)*v[j-1]+k*v[j-4] for j in range(11)]
        pairs=base*pairs+2*(n-d)*v[0]
    den=base**(n-1)
    return 11*pairs-n*n*den,den


def check_moments():
    cases=0
    for n in range(2,11):
        for k in range(3*n+1):
            brute=0
            for word in product((1,4),repeat=n-1):
                c=[0]*11
                for t in accumulate(word,initial=0):
                    c[t%11]+=1
                m=word.count(4)
                brute+=(11*sum(x*x for x in c)-n*n)*k**m*(3*n-k)**(n-1-m)
            assert moment(n,k)[0]==brute
            cases+=1
    print('exhaustive moments:',cases)
    for n in (22,55,110,220):
        worst=0
        for k in range(3*n+1):
            v,den=moment(n,k)
            assert 0<=v<=270*n*den
            worst=max(worst,v)
        print('n, max moment/n (ppm):',n,10**6*worst//(n*den))


def correlation(b):
    # Use units of n ranks per depth-2b cell. Scaling all rank lengths
    # by another factor Q changes the relative +65 translation accordingly.
    n=2**(5*b)
    cells=2**(2*b)
    R=2*n*cells
    ends=[0]
    values=[]
    for j in range(cells):
        prefix=j>>b
        a=121*prefix//(1<<b)
        sign=1 if a//11>=a%11 else -1
        change=sign*(b-2*bin(j%2**b).count('1'))
        values.append(change)
        ends.append(ends[-1]+2*n+b-2*bin(prefix).count('1')+change)
    assert ends[-1]==R
    # Intersect source cells with all target preimages, in units of 1/11.
    i=j=l=wrap=0
    first=second=cross=0
    while l<11*R:
        right=min(11*ends[i+1],ends[j+1]+wrap*R-65)
        assert right>l
        length=right-l
        first+=length*values[i]
        second+=length*values[i]**2
        cross+=length*values[i]*values[j]
        if right==11*ends[i+1]:
            i+=1
        if right==ends[j+1]+wrap*R-65:
            j+=1
            if j==cells:
                wrap+=1
                j=0
        l=right
    den=11*R
    assert first==den*b//(2*n)
    assert second==den*b
    return (den*cross-first**2)/(den*second-first**2)


def missing_class():
    gaps=([1,1,1,4,4]*5+[1]*7+[4])*100
    Y=set(accumulate(gaps,initial=1))
    R=sum(gaps)
    assert R==2*len(gaps) and 0 not in {x%11 for x in Y}
    assert not any((11*x+54)%R+1 in Y for x in range(1,R+1))
    print('obstruction ranks:',len(gaps))


def signed():
    from itertools import combinations
    cases=0
    for four in combinations(range(15),5):
        gaps=[4 if i in four else 1 for i in range(15)]
        Y=list(accumulate(gaps,initial=1))[:-1]
        D=[a+b for a,b in zip(Y,Y[1:])]
        for t in range(3):
            hits=[v for v in D if v%3==t]
            assert hits[0]<=32 and hits[-1]>=60-32
            assert all(b-a<=24 for a,b in zip(hits,hits[1:]))
        cases+=1
    print('signed short words:',cases)
    for gaps in ([1]*6000+[4]*3000,[1]*6000+[4,1,4]*2000):
        Y=list(accumulate(gaps,initial=1))[:-1]
        R=sum(gaps)
        D={a+b:j for j,(a,b) in enumerate(zip(Y,Y[1:]))}
        counts=[]
        for c in range(1,5):
            pairs=[(z-2,D[c*R-3*z]) for z in range(2,6001)
                   if 3*z//R+1==c and c*R-3*z in D]
            assert len({78*(j+2)-52*i for i,j in pairs})==len(pairs)
            counts.append(len(pairs))
        assert sum(counts)>=6000//8-40
        print('signed matches by carry:',counts)


def orientations(B,a):
    L=11*B**a
    def label(i):
        return sum(2**k*(2*((i*B**k)%L)//L) for k in range(a))
    pairs=[(label(i),label(11*i)) for i in range(L)]
    best=min((sum(v[i]*v[j] for i,j in pairs),v)
             for v in product((-1,1),repeat=2**a))
    assert best[0]=={4:-16,6:-36}[B]
    print('B, grid size, minimum and signs:',B,L,best)


if __name__=='__main__':
    check_moments()
    missing_class()
    signed()
    orientations(4,3)
    orientations(6,2)
    for b in range(4,10):
        print('b, corr:',b,round(correlation(b),8))
    print('limit:',round(-39/1331,8))
