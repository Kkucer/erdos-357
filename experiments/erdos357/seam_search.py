from itertools import combinations, product, accumulate
from random import Random

def sidon(X):
    return len({y-x for x,y in combinations(sorted(X),2)})==len(X)*(len(X)-1)//2

def build(d,a,s,steps):
    Y=[0];opts=[]
    for i,g in enumerate(a):
        x=Y[-1]; y=x+g;z=y+g+s
        if (y//d-x//d,z//d-y//d)!=(1,2):return
        Y.extend((y,z))
        if i<len(steps):
            t,b=steps[i]
            opts.append([tuple(accumulate(v,initial=z))[1:-1] for v in combinations(range(g+s+1,a[i+1]),t) if sum(v)==b])
            Y.append(z+b)
    if all(opts) and sidon(Y):return Y,opts

def search(seed=357):
    rng=Random(seed);found=set() if seed==357 else {3}
    for _ in range(300000 if seed==357 else 2000000):
        d=rng.randrange(70,240);s=rng.randint(1,3);a=[rng.randrange((3*d+1)//2,17*d//10)]
        b=[]
        for i in range(4):
            g=a[-1];t=rng.randint(2,5);a.append(g+rng.randint(s+t+1,s+t+5))
            b.append((t,sum(rng.sample(range(g+s+1,a[-1]),t))))
            if (sum(2*x+s for x in a[:-1])+sum(z for _,z in b))%d+a[-1]>=2*d:break
        if len(b)!=4:continue
        if a[-1]+s>2*d:continue
        res=build(d,a,s,b)
        if not res:continue
        Y,opts=res
        for X in product(*opts):
            def ok(sub):return sidon(Y+[v for z in sub for v in z])
            if ok(X):continue
            for k in (4,3):
                if k in found:continue
                for sub in combinations(X,k):
                    if not ok(sub) and all(ok(z) for z in combinations(sub,k-1)):
                        print(k,d,a,s,b,Y,opts,sub);found.add(k);break
        if len(found)==2:return

if __name__=='__main__':
    search();search(358)
