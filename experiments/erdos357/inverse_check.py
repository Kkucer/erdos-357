"""Integer checks after Decimal exponentiation; zero-based row indices."""
from decimal import Decimal, localcontext
from itertools import accumulate, combinations


def overlap(q):
    # lambda=1, alpha=1/2. Work in units of 1/4 to avoid rounding intervals.
    T = q**3
    events = []
    with localcontext() as ctx:
        ctx.prec = 48
        for d in range((4*q+6)//7, 4*q//5+1):
            mid = int(T*(Decimal(q)/d).ln())
            a = [int(T*(Decimal(i)/T).exp()) for i in range(mid-d-3, mid+d+5)]
            s = list(accumulate(a, initial=0))
            for i in range(len(a)-d):
                x = 4*(s[i+d]-s[i])+2*d
                g = a[i+d]-a[i]
                if x <= 4*T*q < x+4*g:
                    if g != q:
                        x += 4*g
                        i += 1
                    assert a[i+d]-a[i] == q
                    events.extend([(x+q,1), (x+3*q,-1)])
                    break
            else:
                raise AssertionError(d)
    return len(events)//2, max(accumulate(v for x,v in sorted(events)))


def projection(m, b):
    p, S = len(b), sum(b)
    a = [m*t+x for t in range(26) for x in b]
    s = list(accumulate(a, initial=0))
    for h in (1,2):
        for i,x in enumerate(b,1):
            for j,y in enumerate(b,1):
                k, rem = divmod(y+h*S-x,m)
                if rem:
                    continue
                for l in (4,5,7,8,11):
                    d, e = l*h, (l+1)*h
                    r, t = d*p+1, e*p+1
                    w = s[i-1+r]-s[i-1]
                    z = s[j-1+t]-s[j-1]
                    q = k+p*(e*(e-1)-d*(d-1))//2+h*((l+1)*j-l*i)
                    assert z-w == m*q
                    v = (l*q) % r
                    u, rem = divmod(q+t*v,r)
                    assert not rem and u >= 0 and w+m*r*u == z+m*t*v
                    yield 1


if __name__ == '__main__':
    for q in (101, 211, 401, 809):
        print('q, tested lengths, max overlap:',q,*overlap(q))
    print('exact lifts:',sum(sum(projection(m,b)) for m in range(2,10)
          for p in range(1,m+1) for b in combinations(range(1,m+1),p)))
