"""Run at repo root with python3 -B -W error. Finite checks only."""
from collections import Counter
from itertools import accumulate, combinations, product
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PREV = HERE.parent / 'r201'


def archive():
    old = runpy.run_path(str(PREV / 'verify.py'))
    old['snapshot']()
    sha = old['sha']
    manifest = HERE / 'r201.sha256'
    assert sha(manifest) == 'f9ca250e7d44a51cf0055014c503fc8bae3f81f388479217c5adf3a1ed5b734a'
    rows = manifest.read_text().splitlines()
    assert len(rows) == 49
    for row in rows:
        assert sha(PREV / row[66:]) == row[:64], row
    print('r201 archive', len(rows), 'OK')


def windows():
    # Independent counts: enumerate the tuples, then convolve their joint
    # rank and remainder histograms. Keep the shifted rank-zero layer separate.
    q = 3
    cases = layers = zero = nonzero = 0
    for n in range(10, 23, 2):
        for steps in combinations(range(n//2, n+1), 5):
            P = [0, *accumulate(steps)]
            diffs = [y-x for x, y in combinations(P, 2)]
            if len(set(diffs)) < len(diffs):
                continue
            cases += 1
            for c in [(1,-1,1,-1), (2,-3,4,2)]:
                table = Counter()
                truth = Counter()
                for k in (0, q):
                    a = P[k+1]-P[k]
                    j, t = (k//q)*3-1, 1-k
                    R = [P[k+i]-P[k]-a*i for i in range(q)]
                    A = Counter({(j, t): 1})
                    for b in c:
                        nxt = Counter()
                        for (l, u), count in A.items():
                            for x in range(q):
                                nxt[l+b*x, u+b*R[x]] += count
                        A = nxt
                    for (l, u), count in A.items():
                        table[l, a*l+u] += count
                    for ix in product(range(q), repeat=len(c)):
                        l = j+sum(b*x for b, x in zip(c, ix))
                        h = j*a+t+sum(b*(P[k+x]-P[k]) for b, x in zip(c, ix))
                        truth[l, h] += 1
                assert table == truth
                Z = sum(v for (l, h), v in table.items() if not l)
                assert Z <= 2*q**(len(c)-1)
                zero += Z
                N = Counter()
                for (l, h), v in table.items():
                    if l:
                        N[h] += v
                nonzero += sum(N.values())
                # Integer Cauchy test against an inhomogeneous error table.
                e = {h: ((h*h+3*h+1) % 11)-5 for h in N}
                assert sum(abs(e[h])*N[h] for h in N)**2 <= sum(
                    v*v for v in N.values())*sum(x*x for x in e.values())
                layers += 1
    assert cases and layers == 2*cases and zero > 0 and zero+nonzero == 162*layers
    print('legal blocks q=3: sequences, tables, zero, nonzero', cases, layers, zero, nonzero)


def residue():
    # A first-point exception on every block is invisible to a random pair.
    for q in (3, 7, 33, 101):
        s = [1]+[0]*(q-1)
        assert sum(x != y for x in s for y in s) == 2*(q-1)
        assert (sum(x-s[0] == 0 for x in s), sum(x == 0 for x in s)) == (1, q-1)
    print('first-point residue obstruction OK (relaxed model)')


def tensor():
    import numpy as np
    tol = 1e-10
    tested = 0
    for q in range(2, 8):
        p = np.arange(q)**2+7*np.arange(q)
        for b, c in [(1, -1), (2, 2), (-3, 4)]:
            t = np.arange(17)/17
            w = (1+np.arange(17)%5)/17
            v, u = [np.exp(2j*np.pi*j*np.outer(t,p))/np.sqrt(q) for j in (b,c)]
            W = np.einsum('ij,ik->ijk', v, u).reshape(len(t), -1)

            def gram(V, weight):
                return np.einsum('ij,i,ik->jk', V, weight, V.conj())

            H, K, T = gram(v,w), gram(u,w), gram(W,w)
            assert np.linalg.eigvalsh(np.kron(H, np.eye(q))-T).min() >= -tol
            d, V = np.linalg.eigh(H)
            total = 0
            for e in V.T:
                m = abs(np.einsum('ij,j->i', v, e.conj()))
                norm = np.linalg.eigvalsh(gram(u,w*m**2))[-1]
                assert norm**2 <= np.sum(w*m**4)*np.linalg.eigvalsh(K)[-1]+tol
                total += norm
            assert np.linalg.eigvalsh(T)[-1] <= min(total,d[-1])+tol
            tested += 1
    print('tensor compression', tested, 'absolute tolerance', tol)


def coupled():
    # Both outputs use all eight inputs. Use two odd moduli for det -2.
    import numpy as np
    tol = 1e-10
    q, M, N = 3, 11, 13
    a = 17
    p = [0, 17, 36]
    R = [p[i]-a*i for i in range(q)]
    l, t = np.indices((M, N))
    forms = [(1,-1,1,-1)*2, (1,-1,1,-1,-1,1,-1,1)]
    tests = [((a*l+t+j)**2 % (5+j) < 3).astype(float) for j in (0,1)]
    weights = [[1, (-1)**i, 1j**i] for i in range(8)]
    direct = 0j
    for x in product(range(q), repeat=8):
        z = 1
        for i, j in enumerate(x):
            z *= weights[i][j]/q
        for row, test in zip(forms, tests):
            z *= test[sum(b*i for b,i in zip(row,x))%M, sum(b*R[i] for b,i in zip(row,x))%N]
        direct += z
    F, G = [np.fft.fftn(test)/(M*N) for test in tests]
    spec = F[:,:,None,None]*G[None,None,:,:]
    for i, (b,c) in enumerate(zip(*forms)):
        u = (b*l[:,:,None,None]+c*l[None,None,:,:])/M
        v = (b*t[:,:,None,None]+c*t[None,None,:,:])/N
        spec *= sum(weights[i][j]*np.exp(2j*np.pi*(j*u+R[j]*v))/q for j in range(q))
    assert abs(direct-spec.sum()) <= tol
    print('two fully shared rows, direct vs Fourier:', q**8, 'tuples, tolerance', tol)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    archive()
    if '--snapshot' not in sys.argv:
        windows()
        residue()
        tensor()
        coupled()
        print(subprocess.check_output(['lake','env','lean','--version'], text=True).strip())
        lean = runpy.run_path(str(HERE.parent/'r198'/'verify.py'))['lean']
        for src in sorted(HERE.glob('*.lean')):
            lean(src)
