"""Exact finite tests for two_orders.md and mixed_cells.md."""
from collections import defaultdict
from itertools import combinations, product


def template(M, C, L, R, Y, u, h, d=1, e=2, arc=False):
    # One ratio F=d/e, including a separate test with final F=2/3.
    W = M**(2*C)
    m = C*W*R
    B = []
    for c in range(C):
        limits = [M*d//e if label == c else M for label in (*reversed(range(C)), *range(C))]
        for digits in product(*(range(t) for t in limits)):
            n = c
            for digit in digits:
                n = n*M+digit
            B.extend(n*R+y for y in Y)
    if arc:
        B = [b+m for b in B]
        m *= 8
        need = L*W*R-sum(B)
        body = set(B)
        for x in range(1,m+1):
            y = (need-x-1)%m+1
            if x!=y and x not in body and y not in body:
                B = sorted(B+[x,y])
                break
        assert len(B)==len(body)+2
    else:
        del B[len(B)//3]
        z = (L*W*R-sum(B))*pow(len(B), -1, m) % m
        B = sorted((b+z-1) % m+1 for b in B)
    p = len(B)
    S = sum(B)
    assert S % m == L*W*R
    if arc:
        points = set(B)
        near = sum((S-b+t-1)%m+1 in points for b in B for t in range(-3,4))
        assert near <= 28
        print('arc near:',near)
    B.extend(b+m for b in B[:u])
    A = [sum(B[i:i+u]) for i in range(p)]
    index = defaultdict(list)
    for j, a in enumerate(A):
        index[a % m].append(j)
    F, G, lastF, lastG = set(), set(), set(), set()
    matches = both = 0
    for i in reversed(range(p)):
        for j in index.get((A[i]-h*S) % m, ()):
            matches += 1
            x, y, carry = e*j-d*i, e*i-d*j, A[i]-A[j]
            both += (carry, x) in lastF and (carry, y) in lastG
            lastF.add((carry, x))
            lastG.add((carry, y))
            F.add(x)
            G.add(y)
    if arc:
        assert matches >= (C-h*L//u)*W*len(Y)//16 - 4*u*u*(C*W//M+4)
    else:
        assert matches >= u*(p+1)*d*d//(e*e) - 2*u*u*(C*W//M+4)
    assert matches-both <= (2*u+1)*(len(F)+len(G))
    print('M,u,d,e,p,matches,F,G,both:', M,u,d,e,p,matches,len(F),len(G),both)
    return both


def digits():
    # Two columns with disjoint constrained positions. All affine shifts.
    M = 6
    W = M**4
    E = [x for x in range(W) if x % M < 3 and x//M**3 < 3]
    H = {x for x in range(W) if x//M % M < 3 and x//M**2 % M < 3}
    keys = 0
    for k in (-3,-1,1,3):
        for v in range(W):
            assert sum((k*x+v) % W in H for x in E)*16 == W
            keys += 1
    # Check the actual large multiplier, including negative carries.
    for k in (1000,-1000):
        for v in range(-1000,1000):
            assert sum((k*x+v) % 2000 < 1000 for x in range(2000)) == 1000
            keys += 1
    return keys


def bottom():
    count = 0
    for R in range(2,15,2):
        r = R//2
        for Y in combinations(range(R),r):
            q, rem = divmod(1000,r)
            block = sum(Y)*q+r*R*q*(q-1)//2
            A = { (block+i*q*R+sum(Y[(i+j)%r]+((i+j)//r+q)*R for j in range(rem))) % R
                  for i in range(r) }
            for z in range(R):
                P = {(y+z)%R for y in Y}
                Q = {(-y-z)%R for y in Y}
                U = {(a+1000*z)%R for a in A}
                assert P & Q or P & U or Q & U
                count += 1
    return count


def spread():
    # Check the preimage charge with long holes, including a wrap at zero.
    checks = 0
    for k in (1, 3, 1000):
        N = k*2000
        E = sorted((i-7*k)%N for i in range(500*k))
        for v in range(min(20,k)):
            bad = [y for y in E if y%k==v and k <= (493*k-1-y)%N and
                   1500*k > 199*((493*k-1-y)%N+1)]
            assert 99*k*len(bad) <= N-len(E)
            checks += len(bad)
    assert checks
    return checks


def triple():
    # Exhaust every column offset pair in small composite moduli.
    count = 0
    for C in (16,25,32):
        for u in (2,3,4):
            for a,b in product(range(C),repeat=2):
                bad = sum(len({x,(a-u*x)%C,(b+u*x)%C,C-1})<4 for x in range(C))
                assert bad <= 6*u+1
                count += 1
    # Six positions, each label owns two, two signed affine maps.
    M = 4
    W = M**6
    def ok(x, c):
        return x//M**c%M<2 and x//M**(5-c)%M<2
    E = [x for x in range(W) if ok(x,0)]
    for a,b in product(range(-12,13), repeat=2):
        assert 64*sum(ok(a-2*x,1) and ok(b+2*x,2) for x in E)==W
    return count,625


if __name__ == '__main__':
    for M in (8,16,24,32):
        assert template(M,2,1,1,[1],1,1)>0
    template(4,4,2,6,[1,2,5],2,1)
    assert template(18,2,1,1,[1],1,1,2,3)>0
    assert template(24,2,1,1,[1],1,1,arc=True)>0
    print('affine tests:',digits(), 'bottom tests:',bottom(), 'charged targets:',spread())
    print('column and triple tests:',triple())
