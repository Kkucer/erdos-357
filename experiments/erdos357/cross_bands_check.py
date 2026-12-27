"""Exact CRT/rounding checks. Decimal logs only check the phase examples."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import floor, prod


def near(x):
    return floor(x + Q(1, 2))


def check_crt():
    ts = (3, 5, 7, 11, 13)
    P = prod(ts)
    count = 0
    for ms in product(range(-2, 3), repeat=5):
        z = sum(m*(P//t)*pow(P//t, -1, t) for m,t in zip(ms,ts)) % P + 100*P
        actual = []
        for j,(m,t) in enumerate(zip(ms,ts)):
            assert (z-m)%t == 0
            x = (z-m)//t
            b = 2*(m+Q(j,25))/t
            def prefix(i):
                return near(i*i+b*i+Q(m,7))
            assert 2*t*(2*x+b) == 4*(z+Q(j,25))
            actual.append(prefix(x+t)-prefix(x-t))
        assert len(set(actual)) < len(ts)
        count += 1
    print('CRT groups with a forced repeated sum:',count)
    # Equal model sums, actual distinct sums, an entire legal three-step list.
    left = [i*i+Q(13,4)*i-Q(1,4) for i in range(3)]
    right = [i*i+Q(19,2)*i+Q(41,4) for i in range(2)]
    assert left[-1]-left[0] == right[-1]-right[0] == Q(21,2)
    assert list(map(near,left)) == [0,4,10] and list(map(near,right)) == [10,21]
    S = [0,4,10,21]
    assert len({b-a for a in S for b in S if a<b}) == 6
    print('equal model sums 21/2, actual sums 10 and 11')


def exp_prefix(i,D):
    # Sum through degree 20 over denominator 20!*D^20. Tail <= 2*term_21.
    a,b = 0,1
    for j in range(20,0,-1):
        a,b = i*(a+b), j*D*b
    lo = 10*D*D*a
    hi = lo*21*D + 20*D*D*i**21
    v = (2*lo+b)//(2*b)
    assert v == (2*hi+21*D*b)//(42*D*b)
    return v


def first_collision(D):
    S = [exp_prefix(i,D) for i in range(D//10+1)]
    diff = [b-a for a,b in zip(S,S[1:])]
    assert 0 < diff[0] and diff[-1] <= 12*D and all(b-a>=8 for a,b in zip(diff,diff[1:]))
    sums = {}
    for t in range(1,len(S)):
        for x in range(len(S)-t):
            w = S[x+t]-S[x]
            if w in sums:
                print('D, m, first by max length, (start,length) pairs, sum:',D,len(diff),sums[w],(x,t),w)
                return
            sums[w] = (x,t)
    print('all distinct:',D,len(diff))


if __name__ == '__main__':
    check_crt()
    with localcontext() as ctx:
        ctx.prec = 55
        for L,D in ((3,27386101),(4,634835201)):
            err = max(abs(z-z.to_integral_value()) for t in range(2,L+1)
                      for z in [(D-1)*Decimal(t).ln()])
            assert err*100*L < 1
            print('L,D,max log error:',L,D,format(err,'.8g'))
    for D in (2000,5000,10000,30000):
        first_collision(D)
    for D,x,t,y,u,w in ((27386101,16,139,799669,135,38066799235),
                         (634835201,0,24,55237886,22,152360451120)):
        assert 0 <= x < x+t <= y < y+u <= D//10
        assert exp_prefix(x+t,D)-exp_prefix(x,D) == w
        assert exp_prefix(y+u,D)-exp_prefix(y,D) == w
        print('certified collision:',D,(x,t),(y,u),w)
