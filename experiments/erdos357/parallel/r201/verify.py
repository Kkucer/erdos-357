"""From repo root: python3 -B -W error experiments/erdos357/parallel/r201/verify.py"""
import hashlib
import itertools
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
EXP = HERE.parent.parent
BASE = HERE / 'baseline'
OLD = HERE.parent / 'r198'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot():
    assert sha(BASE/'SHA256SUMS') == '85c8df790e0eb505d7bdee10ead702e3d02032ce0401101f1d66d974c2f980cf'
    assert sha(BASE/'r198.sha256') == '120cfbbad4e0df310a240bf2b0e3d813375613a835080145ad5e9a92c1dd611c'
    for name, directory in [('r198.sha256', OLD), ('SHA256SUMS', BASE)]:
        manifest = {s[66:]: s[:64] for s in (BASE/name).read_text().splitlines()}
        if directory == OLD:
            assert set(manifest) == {str(x.relative_to(OLD)) for x in OLD.rglob('*') if x.is_file()}
        else:
            assert set(manifest) == {'STATUS.md','shift_energy.md','ShiftEnergy.lean','shift_energy_check.py'}
        for path, digest in manifest.items():
            assert sha(directory/path) == digest, path
            if directory == BASE:
                old, new = (BASE/path).read_bytes(), (EXP/path).read_bytes()
                if path == 'STATUS.md':
                    a, sep, z = old.partition(b'## ')
                    assert sep and new.startswith(a) and new.endswith(sep+z)
                elif path == 'shift_energy.md':
                    assert new.startswith(old)
                else:
                    assert old == new
        print(name, len(manifest), 'OK', sha(BASE/name))


def streams():
    # The byte table is untrusted. Rebuild the independent verifier in a
    # temporary directory; compare only the deterministic part of its log.
    source = HERE/'E/streams.cpp'
    table = HERE/'potential.bin'
    assert sha(source) == 'c08badd775f20cf37955cce021f9c6e0239f72e71270b0f811495988510b3e7a'
    assert sha(table) == '3779a220d7eb1852907db70fbddf6bc83866c8732ff5088a3811b19ccd626594'
    with tempfile.TemporaryDirectory() as where:
        exe = Path(where)/'streams'
        subprocess.run(['clang++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-Werror',
                        '-pedantic', source, '-o', exe], check=True)
        out = subprocess.check_output([exe, table], text=True)
    expected, ok, _ = (HERE/'E/streams.log').read_text().partition('E_STREAMS_OK\n')
    assert ok and out == expected+ok
    print(out, end='')


def check():
    # Finite permutation versions only. No numerical integration of a cutoff.
    import numpy as np
    cases = grids = shifts = 0
    error = 1e-10
    for n in range(6, 19, 2):
        for steps in itertools.combinations(range(n//2, n+1), 4):
            s = [0, *itertools.accumulate(steps)]
            diffs = [j-i for i, j in itertools.combinations(s, 2)]
            if len(set(diffs)) != len(diffs):
                continue
            cases += 1
            for X in [n+1, 2*n, 4*n+1]:
                grids += 1
                N = 16*X
                freq = np.zeros(N)
                for h in diffs:
                    if h < X:
                        freq[h] = freq[-h] = (X-h)/X**2
                C = np.fft.fft(freq).real
                M = X/N
                d = len(s)/X
                assert C.min() >= -d-error
                assert M*(C@C) <= 1+error
                for a in [d, 1.5*d, 2*d]:
                    V = M*np.sum(C[np.abs(C) <= a]**2)
                    G = np.clip(C, 0, a)**2
                    assert M*a*a*np.count_nonzero(C > a) <= M*G.sum()+error
                    for offset in [1, 5, 16, 32, 63]:
                        # Discrete L1 difference, no replacement by a continuous derivative.
                        tv = M*np.abs(G-np.roll(G, offset)).sum()/2
                        corr = M*(C @ np.roll(C, offset))
                        assert M*G.sum() <= corr + 2*V**0.5 + tv + error
                        shifts += 1
    print('finite clipped permutation: legal', cases, 'spectra', grids,
          'shifts', shifts, 'absolute tolerance', error)


def overlaps():
    cases = 0
    worst = 0.
    for r in range(251):
        y = math.pi*r/500
        def overlap(H):
            value = ((1-math.sin(2*H*y)*math.cos(y)/(2*H*math.sin(y))) /
                     (H*math.sin(y))**2 if r else 2/3+1/(3*H**2))
            direct = (1+2*sum((1-h/H)**2*math.cos(2*h*y) for h in range(1,H)))/H
            assert abs(value-direct) < 1e-9
            return value
        for X in range(4,72):
            a,b = overlap(X//2),overlap(X)
            assert a > b
            for t in (2,3,5):
                c = overlap(t*X)
                assert b > c
                worst = max(worst, (b-c)/(t*t*(a-b)))
                cases += 1
    assert cases == 51204 and worst < 1.051
    print('Fejer overlap checks', cases, 'max ratio', worst, 'absolute tolerance 1e-9')


def gram():
    import numpy as np
    def mm(x, y):
        return np.einsum('ab,bc->ac', x, y, optimize=False)
    def sq(x):
        return float(np.sum(np.abs(x)**2))
    cases = 0
    tol = 1e-10
    err = 0.
    G = np.array([0., .31, .667])
    A = np.array([.42, .21, .19])
    for n in range(6, 17, 2):
        for a in itertools.combinations(range(n//2, n+1), 4):
            S = [0, *itertools.accumulate(a)]
            diffs = [x-y for x in S for y in S if x != y]
            if len(set(diffs)) != len(diffs):
                continue
            for H in (2*n+1, 4*n):
                D = .31*H
                L = int(D/4)
                t = np.arange(H)
                J = np.isin(t[:, None]-t, diffs).astype(float)/H
                freq = (G[:, None]+np.arange(-L, L+1)/H).ravel()
                B = np.exp(2j*np.pi*np.outer(t, freq))/np.sqrt(H)
                V = B[:, L::2*L+1]
                W = mm(V*A, V.conj().T)
                Z = np.zeros((S[-1]+H, len(freq)), dtype=complex)
                for y in S:
                    Z[y:y+H] += B[::-1]/np.sqrt(H)
                gram0 = mm(Z.conj().T, Z) - len(S)/H * mm(B.conj().T, B)
                exact = mm(B.conj().T, mm(J, B))
                err = max(err, np.max(np.abs(gram0-exact)))
                assert err <= tol
                assert sq(gram0-mm(B.conj().T, mm(W, B))) <= (2+8*np.pi**2)**2*sq(J-W)+tol
                R = np.isin(t, diffs)-np.sum(A*np.exp(-2j*np.pi*np.outer(t,G)), axis=1)
                assert abs(sq(J-W) - (2*np.sum((1-t/H)*abs(R)**2)-abs(R[0])**2)/H) <= tol
                Y = mm(B.conj().T, V)
                Y[L::2*L+1] -= np.eye(len(G))
                assert np.max(np.sum(np.abs(Y)**2, axis=0)) <= 4/D+tol
                cases += 1
    assert cases == 504
    print('joint Gram: cases', cases, 'max entry error', float(err), 'absolute tolerance', tol)


def vector_moments():
    cases = 0
    for n in range(6, 17, 2):
        for a in itertools.combinations(range(n//2, n+1), 4):
            P = [0, *itertools.accumulate(a)]
            diffs = [x-y for x in P for y in P if x != y]
            if len(diffs) != len(set(diffs)):
                continue
            for H in (n, 2*n+1, 4*n):
                # Frequencies 0 and 1/2, exact signed integer tests.
                g = [(-1)**j * (1+j%3) for j in range(H)]
                for A, B in [(1, 2), (2, 1)]:
                    lhs = 0
                    for z in range(1-H, P[-1]+1):
                        v = [(x, g[x-z]) for x in P if 0 <= x-z < H]
                        lhs += A * sum(y for x, y in v)**2
                        lhs += B * sum(y * (-1)**x for x, y in v)**2
                    diag = len(P) * (A+B) * sum(y*y for y in g)
                    other = sum((A+B*(-1)**abs(h)) * sum(
                        g[j]*g[j+h] for j in range(H) if 0 <= j+h < H) for h in diffs)
                    assert lhs == diag + other
                    cases += 1
    assert cases == 1512
    print('vector moment finite expansion: exact', cases)


def boxes():
    # Exact cyclic averages multiplied by T.  These artificial inputs only
    # check finite accounting, not the analytic estimates for genuine spectra.
    cases = 0
    for n in range(4, 10):
        for g in itertools.product((-1, 0, 2), repeat=n):
            if sum(g) != 0:
                continue
            high = {i for i in range(n) if g[i] > 1}
            for length in range(1, n+1):
                support = {(i+t) % n for i in high for t in range(length)}
                total = [sum(g[(x-t) % n] for t in range(length)) for x in support]
                low = [sum(g[(x-t) % n] for t in range(length)
                           if (x-t) % n not in high) for x in support]
                mass = sum(total)-sum(low)
                assert mass == length * sum(g[i] for i in high)
                assert mass**2 <= 2 * len(support) * sum(x*x for x in total+low)
                cases += 1
    assert cases == 21225
    print('cyclic box test: exact integer cases', cases)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions enabled')
    snapshot()
    if '--streams' in sys.argv:
        streams()
    if '--snapshot' not in sys.argv:
        check()
        boxes()
        vector_moments()
        gram()
        overlaps()
        print(subprocess.check_output(['lake','env','lean','--version'], text=True).strip())
        lean = runpy.run_path(str(OLD/'verify.py'))['lean']
        for file in ['Clipped.lean', 'StreamLoss.lean', 'BoxMass.lean', 'Gram.lean',
                     'PositiveMeasure.lean', 'SlidingGrid.lean']:
            lean(HERE/file)
