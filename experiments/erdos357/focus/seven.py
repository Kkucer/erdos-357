"""Exact seven-corner counterexample; all windows, including unmarked ranks."""
from itertools import combinations, product
from random import Random


def corner(bits):
    r,s,t = bits
    x,y = 2*(r+s+t), 5-4*s-t
    return 80+x, 400+2*y, 140+2*x+y, 426+x+2*y


def main():
    b = 80
    m = 8*b
    K = 10**10
    knots = {0:0, m:10**7}
    corners = list(product(range(2), repeat=3))
    for bits in corners:
        i,j,u,v = corner(bits)
        assert b<=i<u<2*b and 5*b<=j<v<6*b
        x,y,z,w = i-80,j-400,u-140,v-426
        knots[i] = 120000+2687*x+12*x*x
        knots[j] = 3400000+12313*y+3*y*y
        knots[u] = 510000+10000*z+4*z*z
        knots[v] = 3790000+17313*w+4*w*w
    rng = Random(357)
    S = [0]*(m+1)
    pts = sorted(knots)
    for l,r in zip(pts,pts[1:]):
        for h in range(l+1,r):
            S[h] = K*((r-h)*knots[l]+(h-l)*knots[r])//(r-l)
            S[h] -= K*(h-l)*(r-h)//100
            S[h] += rng.randrange(10**6)
        S[r] = K*knots[r]+int(426<=r<450)
    S[86] += 1
    steps = [y-x for x,y in zip(S,S[1:])]
    assert steps[0]>0 and all(x<y for x,y in zip(steps,steps[1:]))
    values = set()
    for i,j in combinations(range(m+1),2):
        assert S[j]-S[i] not in values, (i,j,S[j]-S[i])
        values.add(S[j]-S[i])
    errors = [S[i]+S[v]-S[j]-S[u]-1 for i,j,u,v in map(corner,corners)]
    assert errors == [0]*7+[1]
    assert S[86]-3*S[84]+3*S[82]-S[80]==1
    assert S[400]-S[86]+1 not in values
    print('SEVEN_OK', 'm',m,'n',steps[-1], 'distinct',len(values), 'residuals',errors)


if __name__ == '__main__':
    main()
