from branch_pressure import family,profile,live,sums,Counter,D,combinations,J
import sys

F=family()
if sys.argv[1:]==['full']:
    F=[list(w) for w in sorted({tuple(a[:5*k]+[8*k+x for x in b]+a[5*k+5:])
        for i,a in enumerate(D) if i not in J for k in range(8) for b in combinations(range(8),5)})]
if sys.argv[1:] in (['plus'],['full']):F+=D[4:6]
Q=list(map(profile,F));N=len(F)
T=[]
for p in Q:
    row=[[] for _ in range(4)]
    for j,q in enumerate(Q):
        b=live(p,q)
        if b!=15:
            for h in range(4):
                if not b>>h&1:row[h].append(j)
    T.append(row)
Z=[i for i,row in enumerate(T) if all(row)]
def export():
    if N==2481:assert Z==[449,463,624,628,636,696,1019,1035,1280]
    print(N)
    for a,row in zip(F,T):
        print(*a)
        for x in row:print(len(x),*x)
bits=[sum(1<<x for x in a[:21]) for a in F]
def masks(a):
    u=[0]*16
    for x in sums(a,16):u[x//64]|=1<<(x%64)
    return u
def costs(i):
    u=masks(F[i]);out=[]
    for h in range(4):
        out.append([sum(not any(not bits[k]&u[4*h+3-l] for k in T[j][l]) for l in range(4)) for j in T[i][h]])
    return out
if __name__=='__main__':
    if len(sys.argv)>1:export();sys.exit()
    print('zero common',Z)
    for i in Z:
        def compatible(h,j,k):
            y=F[j]+[64+x for x in F[k][:3]]
            return not any(256*(1+h)-x in sums(y,4)[37:] for x in sums(F[i],16))
        print('crossing',i,[sum(compatible(h,j,k) for j in T[i][h] for k in T[i][h-1]) for h in range(1,4)])
    A=[costs(i) for i in range(N)]
    for i in Z:print(i,[min(x) for x in A[i]])
    for w in range(1,6):
        print(w,Counter(sum(min(x+[w]) for x in a) for a in A))
