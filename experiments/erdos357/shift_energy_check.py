"""Exact coefficient tests and independent circle checks for shift_energy.md."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import accumulate, combinations, product
from math import factorial, ceil, log, gcd
from random import Random

import numpy as np


def check(a, x):
    s = list(accumulate(a, initial=0))
    intervals = {(i, j): s[j]-s[i] for i, j in combinations(range(len(s)), 2)}
    if len(set(intervals.values())) < len(intervals):
        return None
    b = {sign*h: x-h for h in intervals.values() if h < x for sign in (-1, 1)}
    # Laurent polynomial multiplication, all coefficients scaled by X^3.
    coeff = Counter()
    for h, v in b.items():
        for l, u in b.items():
            coeff[h+l] += v*u
    assert coeff[0] == 2*sum((x-h)**2 for h in intervals.values() if h < x)
    for k in range(-2*x-1, 2*x+2):
        assert coeff[k] == coeff[-k] == sum(v*b.get(h+k, 0) for h, v in b.items())
        if abs(k) >= 2*x-1:
            assert coeff[k] == 0
    # Compute E from actual sliding windows of prefixes, independently of b.
    n = 4*x+5
    z = np.arange(n)/n
    waves = np.exp(2j*np.pi*np.outer(s, z))
    energy = np.zeros(n)
    for left in range(1-x, s[-1]+1):
        idx = [i for i, t in enumerate(s) if left <= t < left+x]
        energy += abs(waves[idx].sum(axis=0))**2
    mu = x*(energy/x**2-len(s)/x)**2
    r = np.array([coeff[k if k <= n//2 else k-n]/x**3 for k in range(n)])
    assert np.max(abs(np.fft.fft(mu)/n-r)) < 1e-11
    for k in (1, 3, x):
        f = abs(np.exp(2j*np.pi*np.outer(np.arange(k), z)).sum(axis=0))**2/k
        q = sum((k-abs(i))*coeff[i]**2 for i in range(1-k, k))/(k*x**6)
        assert abs(mu @ np.fft.ifft(np.fft.fft(mu)*np.fft.fft(f))/n**2-q) < 1e-10
    return sum(1 for h in b if h > 0)**2


def moments(a, x):
    s = list(accumulate(a, initial=0))
    diffs = [v-u for u, v in combinations(s, 2)]
    assert len(set(diffs)) == len(diffs)
    d = len(s)/x
    times = np.array([h for h in diffs if h < x])
    count = 0
    for length, shift in ((x, 0), (x, .137), (x, .5), (2*x, 0)):
        c = 2*np.cos(2*np.pi*np.outer((np.arange(length)+shift)/length, times)) @ (1-times/x)/x
        assert min(c) >= -d-1e-10
        assert max(abs(np.fft.fft(c))) <= length/x+1e-10
        for cut in (.005, .04):
            f = np.where((cut <= c) & (c < .4), c, 0.)
            u, v = sum(f), f@f
            if not u:
                continue
            # Elementary symmetric polynomials count distinct inputs exactly.
            es = np.zeros(6)
            es[0] = 1
            for w in f*f:
                es[1:] += es[:-1]*w
            b = np.sqrt(v)
            g = f
            for k in range(2, 6):
                g = np.fft.ifft(np.fft.fft(f)*np.fft.fft(g)).real
                new = np.linalg.norm(g)
                assert factorial(k)**2*es[k] <= new**2 + 1e-9
                assert new**2 <= (length/x)*b*new + d*u**(2*k-1) + 1e-9
                b = new
                count += 1
    return count


def near(a, x, k, h):
    n = max(a)
    t = ceil(2*x/n)
    s = list(accumulate(a, initial=0))
    windows = [(i, j-i, s[j]-s[i]) for i, j in combinations(range(len(s)), 2) if s[j]-s[i] < x]
    total = 0
    for (i, r, v), (j, l, w) in combinations(windows, 2):
        if j-i > h or not 0 < abs(v-w) < k:
            continue
        assert i < j and l <= r
        if r == l:
            assert w-v >= r*(j-i)
        else:
            delta = a[min(len(a), i+h+t)-1]-a[i]
            assert n*(r-l) <= 4*l*delta and 4*l >= r
        total += 1
    assert total <= n*k*(1+log(t))+4*(h+t)*(t*(t+1)/2+8*k*t)
    return total


def singer(q, points):
    n = q*q+q+1
    assert sorted((a-b) % n for a in points for b in points if a != b) == list(range(1, n))
    g = np.cos(2*np.pi*np.outer(np.arange(n), points)/n).sum(axis=1)/np.sqrt(q)
    g[0] = 0
    assert abs(g).max() <= 1+1e-10
    r = np.fft.ifft(abs(np.fft.fft(g))**2).real/n
    assert max(abs(r[1:])) <= 3/q
    assert abs(r[0]-.5) <= 3/q


def residue_hist(a, x, k, r):
    # Integer h weights scaled by X. Sliding sums are constant on unit cells.
    b = Counter()
    s = list(accumulate(a, initial=0))
    for i, j in combinations(range(len(s)), 2):
        h = s[j]-s[i]
        if h < x:
            assert b[h] == 0
            b[h] = b[-h] = x-h
    hist, diff = Counter(), Counter()
    for h, v in b.items():
        for l, w in b.items():
            diff[(h-l) % r] += v*w*max(0, k-abs(h-l))
    loss = 0
    for left in range(1-x-k, x):
        bins = [0]*r
        for h in range(left, left+k):
            bins[h % r] += b[h]
        loss += sum(bins)*(sum(bins)-max(bins))
        for i in range(r):
            for j in range(r):
                hist[(i-j) % r] += bins[i]*bins[j]
    # Python 3.9 Counter equality distinguishes absent and explicit zero.
    assert all(hist[i] == diff[i] for i in range(r))
    assert loss <= sum(diff.values())-diff[0]
    for j in range(1, r):
        root = np.exp(2j*np.pi*j/r)
        def deficit(mult):
            return sum(v*(1-(root**(mult*h)).real) for h, v in diff.items())
        assert deficit(2) <= 4*deficit(1) + 1e-7


def projection(a, x):
    s = list(accumulate(a, initial=0))
    diffs = [v-u for u, v in combinations(s, 2)]
    assert len(set(diffs)) == len(diffs)
    h = np.arange(-x, x)
    w = 1-abs(h)/x
    for z in (0, .125/x, .35/x):
        lam = 2*w*np.isin(abs(h), diffs)*np.exp(2j*np.pi*h*z)
        c = np.fft.ifft(np.fft.ifftshift(lam))
        assert abs(c.imag).max() < 1e-10
        f = np.maximum(c.real, 0)
        F = np.fft.fftshift(np.fft.fft(f))
        op = 2*w*np.exp(2j*np.pi*h*z)
        assert abs(lam**2-op*lam).max() < 1e-10
        assert np.linalg.norm(lam*F-op*lam) <= 2*np.linalg.norm(F-lam)+1e-10
        assert abs(np.mean(abs(F-lam)**2)-sum((c.real-f)**2)) < 1e-10
        b = np.fft.ifft(np.fft.ifftshift(op)).real
        assert min(b) > -1e-10 and abs(sum(b)-2) < 1e-10
        d = len(s)/x
        for cut in (0, d, d**(1/3)):
            f = np.where(c.real > cut, c.real, 0.)
            residual = np.maximum(conv(f, f)-conv(b, f), 0.)
            R, delta = np.linalg.norm(residual), np.linalg.norm(f-c.real)
            assert R**2 <= 2*delta*R+d*sum(f)**3+1e-10


def conv(a, b):
    return np.array([sum(a[j]*b[(i-j) % len(a)] for j in range(len(a)))
                     for i in range(len(a))])


def exterior(a, x):
    # A grid shift is allowed: products of degree <2X integrate exactly.
    s = list(accumulate(a, initial=0))
    grid = 2*x+1
    z = (np.arange(grid)+.31)/grid
    phases = 2*np.cos(2*np.pi*np.outer(z, np.arange(x)))

    def spectrum(p):
        w = np.zeros(x, dtype=int)
        for i, j in combinations(p, 2):
            if j-i < x:
                assert not w[j-i]
                w[j-i] = x-(j-i)
        # Avoid the platform BLAS mixed-dtype matmul path on these small arrays.
        return w, (phases*w).sum(axis=1)/x**2

    w, c = spectrum(s)
    scale = x/grid
    for cut in range(1, len(a)):
        v, left = spectrum(s[:cut+1])
        u, right = spectrum(s[cut:])
        assert v @ u == 0 and min(w-u-v) >= 0
        # Orthogonality at every grid displacement, not just at zero.
        assert max(abs(np.fft.ifft(np.fft.fft(left)*np.fft.fft(right).conj()))) < 1e-10
        err = c-left-right
        assert abs(scale*(err @ err)-2*sum((w-u-v)**2)/x**3) < 1e-10
        for A, B, length in ((left, right, cut), (right, left, len(a)-cut)):
            da, db = (length+1)/x, (len(a)-length+1)/x
            assert min(A) >= -da-1e-10 and scale*(A @ A) <= 1+1e-10
            overlap = scale*sum(np.maximum(A*B, 0))
            for t in (da, 3*da, 12*da):
                inside = scale*sum(A[abs(A) <= t]**2)
                assert overlap <= np.sqrt(inside*scale*(B @ B))+db/t*scale*(A @ A)+1e-10
            if overlap > 1e-12:
                m = overlap/2
                t = max(da, db/m)
                assert scale*sum(A[abs(A) <= t]**2) >= m**2-1e-10
    return len(a)-1


def prefix_gram(a, x, q):
    s = np.array(list(accumulate(a, initial=0)))
    diffs = [j-i for i, j in combinations(s, 2) if j-i < x]
    assert len(set(diffs)) == len(diffs)
    groups = len(s)//q
    blocks = s[:groups*q].reshape(groups, q)
    beta = max(blocks[:, -1]-blocks[:, 0])/x
    assert beta < 1
    tests = 0
    for z in (0., .19, .47):
        theta = (np.arange(2*x)+z)/(2*x)
        c = 2*(np.cos(2*np.pi*np.outer(theta, diffs))*(1-np.array(diffs)/x)).sum(axis=1)/x
        v = np.exp(-2j*np.pi*blocks[:, :, None]*theta)
        means = abs(v.mean(axis=1))**2
        D = means.mean(axis=0)
        assert abs(sum((D-1/q)**2)-2*x*(q-1)/(groups*q**3)) < 1e-9
        for cut in (0., len(s)/x, np.sqrt(len(s)/x)):
            f = np.where(c > cut, c, 0.)
            h = np.einsum('bij,bkj,j->bik', v, v.conj(), f)
            centered = h-h.mean(axis=1, keepdims=True)-h.mean(axis=2, keepdims=True)
            centered += h.mean(axis=(1, 2), keepdims=True)
            hs = np.mean(abs(centered)**2)
            loss = 4*x*sum((c-f)**2)/(groups*q*q)
            bound = 8*beta**2+loss+(sum(f)-2)**2/q
            assert np.mean(np.sum(f**2*(1-means)**2, axis=1)) <= hs+1e-9
            assert hs <= bound+1e-9
            for t in (.1, .6):
                lhs = (1-2/q)*sum(f[f < t]**2)
                assert lhs <= hs+4*t*np.sqrt(2*x/(groups*q*q))+1e-9
            tests += 1
    return tests


def phase_blocks(a, q, r):
    # §§47–51: discrete probability measure on an alias-free grid. Truncation
    # is on this grid only. No convergence or (F) assumption is tested here.
    s = np.array(list(accumulate(a, initial=0)))
    n = max(a)
    assert n <= 2*min(a)
    x = 4*n*q+1
    grid = 6*x+1
    k = n//4
    shifts = np.array([-x, -n, -1, 0, 1, n//2, n, x])
    diff = np.array([j-i for i, j in combinations(s, 2)])
    assert len(diff) == len(set(diff))
    p = sum(1/i for i in a)
    freq = np.arange(grid)
    h = np.where(freq <= grid//2, freq, freq-grid)
    w = np.maximum(1-abs(h)/x, 0)
    b = w*np.isin(abs(h), diff)
    ref = w*(h % r == 0)*r*p
    c = np.fft.fft(b).real/x
    c0 = np.fft.fft(ref).real/x
    assert min(c) >= -len(s)/x-1e-10 and min(c0) >= -1e-10
    f = np.where(c > len(s)/x, c, 0.)
    assert max(f) > 0
    coeff = x*np.fft.ifft(f)
    v = x*np.mean((f-c)**2)
    assert abs(np.sum(abs(coeff-b)**2)-x*v) < 1e-8
    weights = np.maximum(1-abs(h)/k, 0)
    kernel = np.fft.fft(weights).real
    def bands(values):
        return np.fft.ifft(np.fft.fft(abs(values)**2)*kernel).real/k
    def convolve(values):
        return np.fft.ifft(np.fft.fft(values)*weights).real
    delta = max(abs(c-c0))
    residual = x*(c-c0)**2
    assert max(convolve(residual)) <= delta*(2*len(s)+k+r*p*k)+1e-8
    assert max(bands(np.fft.ifft(residual))) <= np.mean(residual)*max(convolve(residual))/k+1e-8
    real_corr, model_corr = [x*np.fft.ifft(g*g).real for g in (c, c0)]
    for z in shifts:
        for corr, val in ((real_corr, b), (model_corr, ref)):
            assert abs(corr[z]-sum(val*np.roll(val, z))/x) < 1e-9
    assert max(abs(real_corr-model_corr-np.fft.ifft(residual))) <= 2*r*p*delta+1e-9
    assert max(bands(real_corr-model_corr)) <= 2*max(bands(np.fft.ifft(residual)))+8*(r*p*delta)**2+1e-9
    charges = np.zeros(len(shifts))
    cover = np.zeros((len(s), len(s)), dtype=int)
    test = 0
    for i in range(len(s)-q+1):
        block = s[i:i+q]
        cover[i:i+q, i:i+q] += 1
        offsets = block[:, None]-block
        theta = freq/grid
        waves = np.exp(2j*np.pi*np.outer(block-block[0], theta))
        bu = abs(waves.mean(axis=0))**2
        assert max(abs(convolve(bu)-1/q)) < 1e-9
        gram = coeff[offsets]
        norm = lambda mat: np.linalg.norm(mat, ord=2)/q
        loss = norm(gram-1)
        z = np.exp(2j*np.pi*np.arange(q)/q)/np.sqrt(q)
        cross = abs(np.einsum('i,ij->j', z.conj(), waves))*np.sqrt(q*bu)
        assert x*np.mean(f*cross)/q <= np.sqrt(loss*(1+loss))+1e-9
        lam = x*(f-c0)*bu
        assert np.mean(abs(lam)) <= 1+loss+r*p+1e-9
        assert max(bands(np.fft.ifft(lam))) <= (1+loss+r*p)*x*max(abs(f-c0))/(k*q)+1e-8
        for j, shift in enumerate(shifts):
            idx = offsets+shift
            twisted = coeff[idx]
            direct = np.einsum('ij,kj,j->ik', waves, waves.conj(),
                               f*np.exp(2j*np.pi*shift*theta))*x/grid
            assert np.max(abs(twisted-direct)) < 1e-8
            assert norm(twisted-twisted.mean()) <= 2*np.sqrt(loss*(1+loss))+1e-9
            charges[j] += np.sum(abs((twisted-b[idx])[~np.eye(q, dtype=bool)])**2)
            hit = np.isin(abs(idx), diff).astype(float)
            assert np.max(abs(w[shift]*hit-b[idx])) <= q*n/x+1e-9
            density = hit.mean()
            corners = np.mean((np.einsum('ij,kj->ik', hit, hit)/q)**2)
            assert -1e-9 <= corners-density**4 <= 4*norm(hit-density)+1e-9
            model = ref[idx].mean()
            assert abs(model-ref[shift]) <= r*p*(q*n/x+np.mean(offsets % r != 0))+1e-9
            test += 1
    assert max(charges) <= q*x*v+1e-8
    assert cover.max() <= q
    for i, j in combinations(range(len(s)), 2):
        if q <= i <= len(s)-q and 2*(j-i) <= q:
            assert 2*cover[i, j] >= q
    return test, grid


def greedy_steps(n):
    a, p, occupied = [], [0], set()
    for step in range(n//2, n+1):
        end = p[-1]+step
        new = {end-y for y in p}
        if new.isdisjoint(occupied):
            occupied.update(new)
            p.append(end)
            a.append(step)
    return tuple(a)


def multi_arc_blocks(n, q):
    # §§81–84. K is assembled from projected vectors on the *same* block.
    a = greedy_steps(n)
    pref = np.array(list(accumulate(a, initial=0)))
    x = n*q
    group_count = len(pref)//q
    blocks = pref[:group_count*q].reshape(group_count, q)
    diffs = [y-z for z, y in combinations(pref, 2) if y-z < x]
    assert len(diffs) == len(set(diffs))
    co = np.zeros(2*x)
    co[diffs] = (1-np.array(diffs)/x)/x
    d = len(pref)/x
    tests = sets = far_pairs = 0
    for z in (0., .23, .47):
        theta = (np.arange(2*x)+z)/(2*x)
        c = np.fft.ifft(co*np.exp(2j*np.pi*z*np.arange(2*x)/(2*x))).real*(2*x)
        assert min(2*c) >= -d-1e-11
        for b in (1, 2, 3):
            avg = np.zeros((q, q))
            for part in np.array_split(np.arange(q), b):
                avg[np.ix_(part, part)] = 1/len(part)
            P = np.eye(q)-avg
            v = np.exp(2j*np.pi*blocks[:, :, None]*theta)
            pv = np.einsum('ik,bkj->bij', P, v)
            D = np.mean(abs(v-pv)**2, axis=(0, 1))
            assert abs(np.sum((D-b/q)**2)-2*x*(b-np.trace(avg**2))/(group_count*q*q)) < 1e-9
            W = 1-abs(blocks[:, :, None]-blocks[:, None, :])/x
            assert np.max(abs(np.einsum('bij,bkj,j->bik', v, v.conj(), c)
                              -W+np.eye(q))) < 1e-9
            for cut in (0., d/4, 3*d):
                pick = np.flatnonzero(c > cut)
                f, u = c[pick], c[pick].sum()
                w = pv[:, :, pick]
                K = np.mean(abs(np.einsum('bij,bik->bjk', w.conj(), w)/q)**2, axis=0)
                assert np.all(K.diagonal() >= 1-2*D[pick]-1e-10)
                R = np.einsum('bij,bkj,j->bik', w, w.conj(), f)-(u-1)*P
                delta = np.linalg.norm(c[c <= cut])
                factor = np.sqrt(2*x/group_count)/q
                assert np.sqrt(np.mean(abs(R)**2)) <= factor*delta+4/b+1e-9
                for g in (f, f*np.cos(pick), np.where(f < .05, f, 0.)):
                    left = np.einsum('j,jl,l', f, K, g)-(u-1)/q*np.sum(g*(1-D[pick]))
                    H = np.einsum('bij,bkj,j->bik', v[:, :, pick], v[:, :, pick].conj(), g)
                    assert abs(left-np.mean(R*H.conj())) < 1e-9
                    bound = (factor*delta+4/b)*factor*np.linalg.norm(g)
                    bound += (np.sqrt(b)*factor*delta+2/b)*abs(g.sum())/q
                    assert abs(left) <= bound+1e-9
                    tests += 1
                for i, row in enumerate(w):
                    # Select the maximizing unit vector independently per group.
                    labels = (pick*(i+1)+i) % 5
                    loss = 0.
                    for lab in np.unique(labels):
                        cols = row[:, labels == lab]
                        H = np.einsum('ij,kj,j->ik', cols, cols.conj(), f[labels == lab])/q
                        loss += max(0., np.linalg.eigvalsh(H)[-1]-u/q)**2
                        sets += 1
                    assert loss <= np.mean(abs(R[i])**2)+1e-9
                dist = abs(pick[:, None]-pick[None, :])
                far = np.minimum(dist, 2*x-dist) > 2*q
                s = np.where(f < .05, f, 0.)
                B = np.einsum('j,jl->l', s, far*(1/q-K))
                Z = np.einsum('j,jl->l', f, K-1/q)
                near = np.einsum('j,jl->l', f, ~far)+(f-s).sum()
                assert np.all(s-B <= Z+2*s*D[pick]+near/q+1e-9)
                far_pairs += np.count_nonzero(far & (s[:, None]*s[None, :] > 0))
    return tests, sets, int(far_pairs)


def sparse_shifts(n, q):
    # §83 sampling from a finer grid; §85 modulation at irregular shifts.
    pref = list(accumulate(greedy_steps(n), initial=0))
    x, grid = n*q, 16*n*q
    h = np.arange(grid)
    h = np.minimum(h, grid-h)
    differences = [y-z for z, y in combinations(pref, 2) if y-z < x]
    w = np.maximum(1-h/x, 0.)
    Ehat = w*np.isin(h, differences)
    Ehat[0] = len(pref)
    E = np.fft.fft(Ehat).real/x
    d = len(pref)/x
    c = E-d
    Lplus = 2*np.maximum(1-h/(2*x), 0.)+w
    above = np.where(c > d, c, 0.)
    cap = np.fft.ifft(Lplus*np.fft.fft(above)).real
    assert np.all(c <= cap+3*d+1e-9)
    for i in range(8):
        sample = c[i::8]
        assert sample[sample > 6*d].sum()/2 <= 6*x*above.mean()+1e-9
    t = .06
    mass = x*np.where((c > 0) & (c <= t), c**2, 0.)
    hat = np.fft.fft(mass)/grid
    checks = 0
    for ks in ([0, 2, 9, 11, 41, 46], [-x, -1, 2, x+3],
               list(range(-3*q, 3*q, 3)), [j*j+3*j for j in range(1, 12)]):
        idx = np.array(ks)
        assert np.ptp(idx) < grid-x and len(set(ks)) == len(ks)
        z = hat[idx]
        norm = np.linalg.norm(z)
        if norm:
            z = z/norm
        poly = np.zeros(grid, complex)
        poly[idx] = z
        wave = np.fft.ifft(poly)*grid
        assert abs(np.mean(wave*mass)-norm) < 1e-8
        assert norm**2 <= mass.mean()*np.mean(abs(wave)**2*mass)+1e-8
        assert np.mean(abs(wave)**2*mass) <= t*(len(pref)+len(idx))+1e-8
        checks += 1
    for m in (3, q, 2*q, 17, 59):
        for alpha in (0., .137):
            vals = np.cos(2*np.pi*np.outer(alpha+np.arange(m)/m, differences))
            total = m*d+2*np.einsum('ij,j->', vals, 1-np.array(differences)/x)/x
            exact = m*d+2*m*sum((1-y/x)*np.cos(2*np.pi*alpha*y)
                                for y in differences if y % m == 0)/x
            assert abs(total-exact) < 1e-9
            assert total <= m*d+2+1e-9
    return 8, checks, 10


def local_phase_tests(n, q, r):
    # §§86–90: sample all starting positions, without assuming (F).
    pref = r*np.array(list(accumulate(greedy_steps(n), initial=0)))
    x = r*n*q+1  # deliberately keep nonintegral centers for odd r > 1
    idx = np.arange(2*x)
    signed = np.where(idx < x, idx, idx-2*x)
    diffs = [y-z for z, y in combinations(pref, 2) if y-z < x]
    occupied = np.isin(abs(signed), diffs).astype(float)
    subgroup = (signed % r == 0).astype(float)
    rho = .38
    assert np.max(abs((occupied-rho*subgroup)**2
                      -(1-2*rho)*occupied-rho**2*subgroup)) < 1e-12
    coeff = (1-abs(signed)/x)*(occupied-rho*subgroup)
    near_k = np.minimum((idx*r) % (2*x), (-idx*r) % (2*x)) <= 2*x/n
    scans = splits = comparisons = 0
    Q = np.zeros((q, q))
    for part in np.array_split(np.arange(q), 2):
        Q[np.ix_(part, part)] = 1/len(part)
    P = np.eye(q)-Q
    for z in (0., .17, .43):
        spec = np.fft.ifft(coeff*np.exp(2j*np.pi*z*signed/(2*x)))
        assert np.max(abs(spec.imag)) < 1e-10
        auto = np.fft.ifft(abs(np.fft.fft(spec.real))**2)
        exact = np.fft.ifft(coeff**2)
        assert np.max(abs(auto-exact)) < 1e-10
        for k in (0, 1, 5, x//r, x-2):
            assert abs(spec.real @ np.roll(spec.real, k)-exact[k]) < 1e-10
            comparisons += 1
        # Keep a sparse positive test vector, and compare the two expansions.
        cells = np.argsort(spec.real)[-min(80, x//2):]
        s = np.maximum(spec.real[cells], 0.)
        theta = (cells+z)/(2*x)
        shifts = (cells[:, None]-cells[None, :]) % (2*x)
        near = near_k[shifts]
        weight = s[:, None]*s[None, :]
        spec_s = np.zeros(2*x)
        spec_s[cells] = s
        corr_s = np.fft.ifft(abs(np.fft.fft(spec_s))**2).real
        for i in range(len(pref)-q+1):
            pts = pref[i:i+q]-pref[i]
            W = 1-abs(pts[:, None]-pts[None, :])/x
            assert np.mean(W**2) >= (1+q**-2)/2-1e-12
            v = np.exp(2j*np.pi*pts[:, None]*theta)
            H = np.einsum('ij,kj,j->ik', v, v.conj(), s)
            A = H-s.sum()*np.eye(q)
            assert abs(np.trace(P@A@P)+np.trace(Q@A)) < 1e-9
            kernels = []
            for L in (np.eye(q), P, Q):
                vec = np.einsum('ik,kj->ij', L, v)
                kernel = abs(np.einsum('ij,ik->jk', vec.conj(), vec)/q)**2
                norm = np.mean(abs(np.einsum('ij,jk,kl->il', L, H, L))**2)
                assert abs(np.sum(weight*kernel)-norm) < 1e-9
                kernels.append(kernel)
                splits += 1
            direct = np.zeros(2*x)
            direct[pts] = 1/q
            lookup = abs(np.fft.fft(direct))**2
            assert np.max(abs(lookup[shifts]-kernels[0])) < 1e-9
            assert abs(np.sum((weight*kernels[0])[near])
                       -np.sum((lookup*corr_s)[near_k])) < 1e-9
            raw, projected, means = [np.sum((weight*k)[near]) for k in kernels]
            assert abs(np.sqrt(raw)-np.sqrt(projected)) <= np.sqrt(means)+1e-9
            assert np.sum((weight*(1/q-kernels[1]))[~near]) <= s.sum()**2/q+1e-10
            scans += 1
    return comparisons, scans, splits


def shifted_series():
    # F(v) = 4*(pi*v-sin(pi*v))/(pi*v)^3. Absolute tail bounded by 3/N.
    N = 2048
    y = np.linspace(-.99, .99, 41)
    for z in (0., .25, -.5, 1/3, -.4, 2/7):
        v = np.arange(-N, N+1)+z
        t = np.pi*v
        f = np.full(len(t), 2/3)
        ok = t != 0
        f[ok] = 4*(t[ok]-np.sin(t[ok]))/t[ok]**3
        val = np.einsum('i,ij->j', f, np.exp(1j*np.pi*np.outer(v, y)))
        assert np.max(abs(val-2*(1-abs(y))**2)) < 3/N
    return 6*len(y)


def adjacent_grams(n, q, m):
    # §§91–94. Distinct integer differences, including those outside [-X,X].
    pref = np.array(list(accumulate(greedy_steps(n), initial=0)))
    x = n*q
    diff = pref[:, None]-pref[None, :]
    assert len(set(diff.ravel())) == len(pref)*(len(pref)-1)+1
    theta = ((np.arange(37)**2+7*np.arange(37)+.5)/997) % 1
    xi = (1+np.sin(7*np.arange(len(theta))))/len(theta)
    phi = np.exp(2j*np.pi*pref[:, None]*theta)
    H = np.einsum('ij,kj,j->ik', phi, phi.conj(), xi)
    W = np.maximum(1-abs(diff)/x, 0.)
    off = H-np.eye(len(H))*xi.sum()
    assert abs(np.trace(off)) < 1e-9
    near = abs(theta[:, None]-theta[None, :])
    far = np.minimum(near, 1-near) > 1/n
    wt = xi[:, None]*xi[None, :]
    P = np.eye(q)
    for a in np.array_split(np.arange(q), 2):
        P[np.ix_(a, a)] -= 1/len(a)
    starts = rects = 0
    for start in range(len(pref)-m*q+1):
        ids = np.arange(start, start+m*q).reshape(m, q)
        blocks = phi[ids]
        bil = np.einsum('bij,ik,bkl->bjl', blocks.conj(), P, blocks)
        gram = np.einsum('ijk,ljk,jk->il', bil, bil.conj(), wt)
        distant = np.einsum('ijk,ljk,jk->il', bil, bil.conj(), wt*far)
        for mat in (gram, distant, gram-distant):
            assert np.linalg.eigvalsh(mat)[0] >= -1e-10
        A = np.zeros((m, m))
        for i, j in product(range(m), repeat=2):
            ij = np.ix_(ids[i], ids[j])
            projected = np.einsum('ij,jk,kl->il', P, H[ij], P)
            assert abs(gram[i, j]-np.sum(abs(projected)**2)) < 1e-9
            A[i, j] = np.mean(W[ij]**2)
            rects += 1
        assert np.linalg.eigvalsh(A)[-1] <= (4*x/(3*n)+1)/q+1e-10
        rank = np.arange(m*q)
        lower = np.maximum(1-abs(rank[:, None]-rank)/q, 0.)**2
        assert A.sum()/m >= lower.sum()/(m*q*q)-1e-12
        starts += 1
    for alpha in (0., 1/3, 2/5):
        grid = 2*(pref[-1]+x)+1
        atoms = np.zeros(grid)
        atoms[pref] = 1
        energy = abs(np.fft.fft(atoms))**2
        y = np.arange(grid)/grid-alpha
        values = []
        for size in (x, x//2):
            L = (np.sinc(size*y)/np.sinc(y))**2
            got = np.mean(energy*L)
            exact = np.sum(np.maximum(1-abs(diff)/size, 0.)*np.cos(2*np.pi*alpha*diff))/size
            assert abs(got-exact) < 1e-9
            values.append(got)
        assert values[1]+1e-10 >= values[0]
    return starts, rects, 6


def folding_examples():
    pairs = []
    for n, i, h, k in ((32, 3, 158, 98), (64, 9, 277, 235)):
        p = list(accumulate(greedy_steps(n), initial=0))
        cross = {b-a for a in p[i:i+4] for b in p[i+4:i+8]}
        assert h in cross and k in cross and h+k == 8*n and h > 4*n > k
        pairs.append((h, -k))
    return pairs


def clipped_correlations():
    # §95. Integer three-point inequalities, with all shifts on short cycles.
    tests = 0
    for a in product(range(4), repeat=6):
        for j in range(6):
            C = lambda k: sum(v*a[(i+k) % len(a)] for i, v in enumerate(a))
            assert 2*C(j)-C(2*j) <= 3*sum(a)
            tests += 1
    low = Fraction(63, 4)/Fraction(31416, 10000)**2
    low -= Fraction(459, 32)*Fraction(17321, 10000)/Fraction(31415, 10000)**3
    assert low > Fraction(794, 1000)
    return tests, float(low)


def artificial_pulses(q, separated=False):
    # §95. Sample the exact bandlimited polynomial by inverse FFT.
    x, k = q**5, 3*q
    i = np.arange(k)
    numer = 4*k*k*i+i*i
    assert len(set((numer[:, None]-numer[None, :]).ravel())) == k*(k-1)+1
    D = 16*k**3
    if separated:
        x = max(x, 2*D)
    symmetric = np.r_[4*k**3+numer, -4*k**3-numer]
    delta = (symmetric[:, None]-symmetric[None, :]) % (2*D)
    assert max(Counter(delta[delta != 0]).values()) <= 4
    residual = []
    for points, den, mult in ((numer/D, D, 1), (symmetric/(2*D), 2*D, 4)):
        grid = 4*x
        h = np.arange(grid)
        h = np.where(h < grid//2, h, h-grid)
        w = np.maximum(1-abs(h)/x, 0.)
        coef = sum(np.exp(-2j*np.pi*b*h) for b in points)*w/np.sqrt(len(points))
        s = np.fft.ifft(coef).real*grid/x
        assert min(s) > -1e-9 and abs(x*s.mean()-np.sqrt(len(points))) < 1e-9
        assert max(s) < x*s.mean()/(2*q)
        cosine = np.cos(2*np.pi*np.arange(grid)/grid)
        assert np.mean(s**2*((2*cosine-1)**2-1)) < 0  # §96 filter
        err = np.max(abs(np.fft.ifft(abs(coef)**2-w**2)))*grid/x
        # Each nonzero residue has multiplicity at most mult. The nearest
        # contributes <= 1; the j-th other is at distance >= j/(2*den).
        # The second-difference kernel estimate gives <= (den/x)^2/(2*j^2).
        assert err <= mult*(1+(den/x)**2)/len(points)+1e-9
        residual.append(round(float(err), 6))
    return tuple(residual)


def integer_filters():
    # §§96–97. Exact expansion before taking the slowly varying weight limit.
    tests = 0
    for z in product(range(-3, 4), repeat=4):
        if sum(z) != 1:
            continue
        for I in product(range(2), repeat=4):
            b = sum(u*v for u, v in zip(z, I))
            for rho in (Fraction(1, 5), Fraction(1, 2), Fraction(2, 3)):
                assert (b-rho)**2-((1-2*rho)*b+rho**2) == b*(b-1) >= 0
                tests += 1
    return tests


def folded_moments(r, x, Y):
    # §§98–100. Symmetric atomic measure; all three carries and exact counts.
    denom = 7*Y
    pts = [0, 1, 5, 8, 13, 16, 25, 31]
    pts = [(sgn*r*i) % denom for i in pts for sgn in (1, -1)]
    triples = list(product(pts, repeat=3))
    exact = Counter(sum(t) % denom for t in triples)
    c = Counter((sum(t) % denom)//7 for t in triples)
    b = Counter(sum(i//7 for i in t) % Y for t in triples)
    cc = sum(v*v for v in c.values())
    bb = sum(v*v for v in b.values())
    assert cc <= 9*bb and bb <= 9*cc
    for i in range(Y):
        assert c[i] <= sum(b[(i-j) % Y] for j in range(3))
        assert b[i] <= sum(c[(i+j) % Y] for j in range(3))
    j = np.arange(1-Y, Y)
    prob = (1-abs(j)/Y)/Y
    Z = np.cos(2*np.pi*np.outer(j, pts)/denom).mean(axis=1)
    atom = np.zeros(denom)
    for i, v in exact.items():
        atom[i] = v/len(triples)
    assert np.max(abs(np.fft.fft(atom)[j]-Z**3)) < 1e-10
    y = np.arange(denom)/denom
    L = (np.sinc(Y*y)/np.sinc(y))**2
    assert abs(np.sum(prob*Z**3)-np.sum(atom*L)) < 1e-10
    pairs = np.fft.ifft(abs(np.fft.fft(atom))**2).real
    assert abs(np.sum(prob*Z**6)-np.sum(pairs*L)) < 1e-10
    l = Y//2
    ids = np.arange(2*l)
    k = np.where(ids < l, ids, ids-2*l)
    w = 1-abs(k)/l
    v = 1-abs(k)*r/x
    a = np.fft.ifft(w*Z[k+Y-1])
    b = np.fft.ifft(w*v)
    assert min(a.real) >= -1e-12 and min(b.real) >= -1e-12
    assert abs(b.sum()-1) < 1e-12
    grid = ids/(2*l)
    D = grid[:, None]-np.array(pts)[None, :]/denom
    direct = np.mean((np.sinc(l*D)/np.sinc(D))**2, axis=1)/2
    assert np.max(abs(direct-a)) < 1e-10
    for rho in (.21, .5, .66):
        f = a+rho*b
        d = w*v*((abs(k) % 5 == 1) | (abs(k) % 7 == 2))
        error = np.fft.fft(f)-d
        res = np.array([sum((f[t]-b[t])*f[(i-t) % (2*l)] for t in ids) for i in ids])
        assert np.max(abs(np.fft.fft(res)-(2*d-w*v)*error-error**2)) < 1e-10
        assert np.mean(abs(error)**4)**2 <= np.mean(abs(error)**2)*np.mean(abs(error)**6)+1e-12
    return len(triples), 3


def signed_sixth(k):
    # Count balanced signed sextuples by matching two triples of formal vectors.
    basis = np.eye(k//2, dtype=int)
    signs = np.vstack((basis, -basis))
    count = Counter(tuple(i+j+l) for i, j, l in product(signs, repeat=3))
    pairs = sum(v*v for v in count.values())
    assert pairs <= 15*k**3  # choose a pairing of six positions, then three signed labels
    return pairs


def gap_weights(n, q, r, m):
    # §§101–102. Integer coefficients of X E g, with common denominator X*l².
    p = list(accumulate(greedy_steps(n), initial=0))
    x, l = n*q, n//(8*r*m)
    assert l >= 2
    E = Counter()
    for a, b in product(p, repeat=2):
        E[a-b] += max(0, x-abs(a-b))
    assert E[0] == len(p)*x
    assert all(v <= x for h, v in E.items() if h)
    moments = bands = 0
    for phase in (1, -1):  # t = 0 and 1/2
        coeff = Counter()
        for h in range(1-l, l):
            for y, v in E.items():
                coeff[y+r*m*h] += v*(l-abs(h))*phase**abs(h)
        scale = x*l*l
        u = coeff[0]
        assert u == x*l*len(p)
        for j in range(-n, n+1):
            if 8*abs(r*j) < 3*n:
                h = abs(j)//m
                target = x*len(p)*max(l-h, 0)*phase**h if j % m == 0 else 0
                assert coeff[r*j] == target
        assert all(abs(v) <= scale for y, v in coeff.items() if 2*abs(y) >= n)
        gap = (p[1]-1)//r
        for start in (-gap, 0, n//4, x//r-1):
            assert sum(coeff[r*j]**2 for j in range(start, start+gap+1)) <= len(p)*scale*u
            bands += 1
        for k in (1, 2, 3):
            cost = sum(coeff[r*j]**(2*k) for j in range(-gap, gap+1))
            assert cost <= (2*len(p)*scale*u-u*u)*u**(2*k-2)
            assert (cost-u**(2*k))*2**(2*k) >= 2*(l//2)*u**(2*k)
            moments += 1
    return bands, moments


def regrouped_tests(n, l):
    # §§103–105. Two independent partitions, arbitrary group offsets, common columns.
    p = np.array(list(accumulate(greedy_steps(n), initial=0)), dtype=int)
    x, groups = n*l, len(p)//l
    U = p[:groups*l].reshape(groups, l)
    V = np.random.default_rng(n+l).permutation(p)[:groups*l].reshape(groups, l)
    occupied = {int(a-b) for a, b in product(p, repeat=2) if a != b}
    assert len(occupied) == len(p)*(len(p)-1)
    target = {int(a-b): {a, b} for a, b in product(p, repeat=2) if a != b}
    def table(A, B, offsets, cols):
        return Counter(int(a-b+t+k) for row, col, t in zip(A, B, offsets)
                       for a, b, k in product(row, col, cols))
    def cost(t):
        return sum(v*v for v in t.values())
    def centered(y):
        return max(0., 1-abs(y)/x)*((y in occupied)-.31)
    checks = matrices = phases = 0
    for cols in ([0], [0, n//2, n//2+1, 2*x+3], list(range(-3, 4)), list(np.diff(p)[:8])):
        H = len(cols)
        origin = [0]*groups
        base = [cost(table(A, A, origin, cols)) for A in (U, V)]
        bound = H*(groups*l*(l-1))**.5+groups*l*H**.5
        assert max(base) <= bound**2+1e-8
        # §103 sparse columns: an actual selected segment with a sharp cutoff.
        part = p[:len(p)//2]
        support = {int(b-a) for a, b in combinations(part, 2)}
        row = np.array([(float(y in support)-.21) if x//4 <= y < x else 0.
                        for y in range(x)])
        grid = x+max(cols)-min(cols)+1
        mat = np.array([[row[h+k] if 0 <= h+k < x else 0. for k in cols]
                        for h in range(-max(cols), x-min(cols))])
        v = np.exp(1j*np.arange(H)**2)/H**.5
        test = np.zeros(grid, dtype=complex)
        test[(-np.array(cols)) % grid] = v
        lhs = sum(abs(np.einsum('hk,k->h', mat, v))**2)
        assert abs(lhs-np.mean(abs(np.fft.fft(row, grid)*np.fft.fft(test))**2)) < 1e-8
        for offsets in (origin, V[:, 0]-U[:, 0], np.arange(groups)**2-n//2):
            assert cost(table(U, U, offsets, cols)) <= base[0]
            paired = table(U, V, offsets, cols)
            assert cost(paired)**2 <= base[0]*base[1]
            checks += 1
            # Independent phase choices in (154); each nonzero difference used at most once.
            norms = 0.
            for i, (a, b, t) in enumerate(zip(U, V, offsets)):
                modes = Counter()
                for k in cols:
                    if t+k:
                        shared = sum(bool({y, z} & target.get(int(y-z+t+k), set()))
                                     for y, z in product(a, b))
                        assert shared <= 6*l
                    A = np.array([[centered(int(y-z+t+k))/l for z in b] for y in a])
                    left, singular, right = np.linalg.svd(A)
                    sigma = singular[0]
                    f, g = sigma*left[:, 0], sigma*right[0]
                    assert max(max(abs(f)), max(abs(g))) <= l**(-.5)+1e-9
                    assert abs(np.einsum('i,ij,j->', f, A, g)-sigma**3) < 1e-10
                    matrices += 1
                    for j, z in enumerate(b):
                        modes[z-t-k] += np.exp(1j*(i*k+j*j))/l**.5
                norms += sum(abs(value)**2 for value in modes.values())
                phases += 1
            assert norms <= groups*H+H*(H-1)/l+1e-8
    return checks, matrices, phases


def distant_corners():
    # §106. Cross-check every window of the witness, including long differences.
    p = list(accumulate(greedy_steps(16384), initial=0))
    assert len(p) == 439 and all(8192 <= b-a <= 16384 for a, b in zip(p, p[1:]))
    assert all(c-b > b-a for a, b, c in zip(p, p[1:], p[2:]))
    windows = {p[j]-p[i]: (i, j) for i, j in combinations(range(len(p)), 2)}
    assert len(windows) == len(p)*(len(p)-1)//2
    k = p[301]-p[300]
    y = [p[x]-p[z]+k for x in (15, 17) for z in (12, 14)]
    assert k == 8683 and y == [33298, 16889, 49713, 33304]
    assert y[0]+y[3] == y[1]+y[2]
    out = [windows[v] for v in y]
    assert out == [(131, 135), (238, 240), (91, 97), (390, 393)]
    parts = sorted(out+[(12, 17), (300, 301)])
    separation = min(v[0]-u[1] for u, v in zip(parts, parts[1:]))
    assert separation == 34 > 2*12+3
    tests = 0
    for width in (1, 4, 12, 27, 34, 90):
        for i in range(0, len(p)-5, 6):
            for j in (0, 12, 300, 437):
                shift = p[j+1]-p[j]
                rows = [Counter(windows[t][0]//width for z in p[i:i+3]
                                if (t := x-z+shift) in windows) for x in p[i+3:i+6]]
                counts = sum(rows, Counter())
                near = sum(v*(counts[h-1]+v+counts[h+1]) for h, v in counts.items())
                assert near <= 3*sum(v*v for v in counts.values())
                assert near <= 9*sum(v*v for row in rows for v in row.values())
                tests += 1
    return len(windows), separation, tests


def inserted_witness():
    # §107. First member of the padded family. Check all differences, not just the six spans.
    l = 16
    counts = {1: l-15, **{i: l*l for i in (17, 97, 135, 240, 301)}}
    m = sum(counts.values())
    A = 2*m*m+1
    D = 1 << (m*(A+m)).bit_length()
    steps, pos, j = [], [0], 0
    for i, step in enumerate(greedy_steps(16384), 1):
        steps.append(D*step)
        pos.append(len(steps))
        for _ in range(counts.get(i, 0)):
            j += 1
            steps.append(D*step+A+j)
    assert j == m and pos[15] == l and pos[14] < l and pos[17] < 2*l
    assert 8192*D <= steps[0] and steps[-1] <= 16384*D
    assert all(a < b for a, b in zip(steps, steps[1:]))
    assert sum(steps) < 2**63
    p = np.array(list(accumulate(steps, initial=0)), dtype=np.int64)
    diffs = np.concatenate([p[i+1:]-p[i] for i in range(len(steps))])
    assert np.unique(diffs).size == len(steps)*(len(steps)+1)//2
    y = [p[pos[x]]-p[pos[z]]+steps[pos[300]] for x in (15, 17) for z in (12, 14)]
    out = [(131, 135), (238, 240), (91, 97), (390, 393)]
    assert y == [p[pos[b]]-p[pos[a]] for a, b in out] == [D*v for v in (33298, 16889, 49713, 33304)]
    spans = sorted(out+[(12, 17), (300, 301)])
    assert min(pos[b[0]]-pos[a[1]] for a, b in zip(spans, spans[1:])) >= l*l
    return len(steps), len(diffs)


def reuse_tests(n, width):
    # §§108–110. Keep even unseparated hits to test the combinatorial bounds.
    l = 5
    a = greedy_steps(n)
    p = list(accumulate(a, initial=0))
    windows = {p[j]-p[i]: i for i, j in combinations(range(len(p)), 2)}
    records = {}
    budget = 0
    for i in range(0, len(p)-2*l+1, 2*l):
        for j, k in enumerate(a):
            hits = {(x, z): x-z+k for x in p[i+l:i+2*l] for z in p[i:i+l] if x-z+k in windows}
            cell = {v: windows[v]//width for v in hits.values()}
            budget += sum(v*v for v in Counter(cell.values()).values())
            for (x, z), y in hits.items():
                for (b, c), far in hits.items():
                    if b != x and c != z and (x, c) in hits and (b, z) in hits:
                        records.setdefault(y, []).append((i//width, j//width, cell[hits[x, c]],
                                                          cell[hits[b, z]], cell[far]))
    cost = pairs = 0
    for group in records.values():
        assert len(group) <= len(a)*l*l
        cost += sum(v*v for v in Counter(row[-1] for row in group).values())
        f = Counter(t for row in group for t in row)
        degree = [sum(any(abs(b-c) <= 3 for b in row for c in other)
                      for other in group) for row in group]
        pairs += sum(degree)
        assert sum(degree) <= 7*sum(v*v for v in f.values())
        assert sum(Fraction(1, d) for d in degree)*sum(degree) >= len(group)**2
    assert cost <= len(a)*l*l*budget
    return len(records), sum(map(len, records.values())), pairs


def shared_witness(s, t):
    # §111. Construct integer packets and verify all window sums, including separators.
    rng = Random(357000+100*s+t)
    D, l, R = 10**14, 4*s, 32*s+3
    y = (30*s+14)*D
    inputs = sorted(rng.sample(range(10*D, 10*D+D//1000), 5*s*t))
    packets = [(Fraction(y, 3*s+1), 'root', 0, y, 3*s+1)]
    for i in range(t):
        u = inputs[5*s*i:5*s*(i+1)]
        A, B, C = sum(u[:3*s]), sum(u[:2*s]), sum(u[3*s:])
        for name, total, d in [('in', sum(u), 5*s), ('k', y-A, 1), ('left', y-B, s+1),
                               ('right', y+C, 5*s+1), ('both', y+C-B, 3*s)]:
            packets.append((Fraction(total, d), name, i, total, d))
    packets.sort()
    spans, segments, steps = {}, [], []
    for mean, name, i, total, d in packets:
        if name == 'in':
            u = inputs[5*s*i:5*s*(i+1)]
        else:
            # Last offset determined by the total. Small independent perturbations.
            u = [total//d + (2*j-d+1)*10**6 + rng.randrange(10000) for j in range(d-1)]
            u.append(total-sum(u))
        assert len(u) == d and sum(u) == total
        gap = R+2*l+1
        if name == 'in':
            gap += (s-len(steps)-gap) % (2*l)
        low = steps[-1] if steps else 8*D
        steps.extend(sorted(rng.sample(range(low+1, u[0]), gap)))
        start = len(steps)
        steps.extend(u)
        spans[name, i] = (start, start+d)
        segments.append((start-s, start-s+2*l-1) if name == 'in' else spans[name, i])
    assert all(8*D < a < b < 16*D for a, b in zip(steps, steps[1:]))
    assert sum(steps) < 2**63
    p = np.array(list(accumulate(steps, initial=0)), dtype=np.int64)
    diffs = np.concatenate([p[i+1:]-p[i] for i in range(len(steps))])
    assert len(diffs) == len(steps)*(len(steps)+1)//2 == np.unique(diffs).size
    def window(name, i):
        a, b = spans[name, i]
        return int(p[b]-p[a])
    assert window('root', 0) == y
    for i in range(t):
        start, end = spans['in', i]
        assert start % (2*l) == s and end-start == 5*s
        actual = [int(p[x]-p[z])+window('k', i) for x in (start+3*s, end)
                  for z in (start, start+2*s)]
        assert actual == [y, window('left', i), window('right', i), window('both', i)]
    distance = min(c-b for (_, b), (c, _) in zip(segments, segments[1:]))
    assert distance > R
    return t, len(steps), len(diffs), distance


def outward_counts(n, L):
    # §112. Do not assume any output occupied. Check every outward rectangle.
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    side1, side2, outer, starts = Counter(), Counter(), Counter(), {}
    tests = 0
    for u in range(len(p)):
        for i, j, v in combinations(range(u+1, min(u+L+1, len(p))), 3):
            d = v-j+i-u
            for k in steps:
                y = p[j]-p[i]+k
                z = p[v]-p[u]+k
                side1[y, p[j]-p[u]+k] += 1
                side2[y, p[v]-p[i]+k] += 1
                outer[y, z] += 1
                lo, hi = starts.get((y, z, d), (u, v))
                starts[y, z, d] = max(lo, u), min(hi, v)
                tests += 1
    assert all(lo < hi for lo, hi in starts.values())
    peak = max(max(side1.values()), max(side2.values()))
    assert peak <= 2*L and max(outer.values()) <= 2*L*L
    return tests, peak, max(outer.values())


def completion_tests(n, b):
    # §§113–115. Exact enumeration against the doubly rooted matrix product.
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    starts = {p[j]-p[i]: i for i, j in combinations(range(len(p)), 2)}
    def block(i):
        return p[i*b:(i+1)*b]
    def hit(x, z):
        return x-z+k in starts
    matrices = roots = records = 0
    costs = Counter()
    for i in range(2, len(p)//b-3):
        for k in steps:
            z1, z2, x1, x2 = block(i), block(i-2), block(i+1), block(i+3)
            M = np.array([[int(hit(a, c)) for c in z2] for a in x2])
            rho = .37
            error = np.linalg.svd(M-rho, compute_uv=False)[0]/b
            matrices += 1
            for x, z in product(x1, z1):
                f = np.array([int(hit(x, c)) for c in z2])
                g = np.array([int(hit(a, z)) for a in x2])
                actual = [(a, c) for a, c in product(x2, z2)
                          if hit(a, z) and hit(x, c) and hit(a, c)]
                assert len(actual) == int(np.einsum('i,ij,j->', g, M, f))
                assert abs(len(actual)/b**2-rho*f.mean()*g.mean()) <= error+1e-12
                assert abs(len(actual)/b**2-rho**3) <= error+abs(f.mean()-rho)+abs(g.mean()-rho)+1e-12
                roots += 1
                if hit(x, z):
                    for a, c in actual:
                        records += 1
                        for v in (x-z+k, x-c+k, a-z+k, a-c+k):
                            costs[starts[v]] += 1
    # At one output start there are at most len(steps) window lengths; fixing
    # an output and k fixes its input pair and leaves at most b² choices.
    assert all(v <= 4*len(steps)**2*b*b for v in costs.values())
    assert sum(costs.values()) == 4*records
    return matrices, roots, records


def rank_kernel(p, shifts, n):
    # §§116–117. Three independent counts: ordered nested records, fourfold
    # signed differences, and rank-and-value sums of triples.
    N, H = len(p), len(shifts)
    D = Counter((j-i, p[j]-p[i]) for i, j in product(range(N), repeat=2))
    B = Counter(h-k for h, k in product(shifts, repeat=2))
    C = Counter()
    for (r, a), v in D.items():
        for (s, b), w in D.items():
            if a-b in B:
                C[r-s, a-b] += v*w
    triples = Counter((i+j+k, p[i]+p[j]+p[k]) for i, j, k in product(range(N), repeat=3))
    J = sum(v*v for v in triples.values())
    four = sum(B[u]*v*v for (t, u), v in C.items())
    six_two = 0
    for (t, u), v in D.items():
        if u in B:
            if u:
                assert 2*abs(u) == n and B[u] == 1 and abs(t) == 1
            six_two += B[u]*v*sum(c*triples[i-t, a-u] for (i, a), c in triples.items())
    edges = sum(B[u]*v for (_, u), v in D.items() if u)
    assert edges in (0, 2)
    assert four <= six_two <= (N*H+edges)*J
    U = Counter((j1-i1-j+i, p[j]-p[i]+k, p[j1]-p[i1]+k)
                for i1, i, j, j1 in combinations(range(N), 4) for k in shifts)
    assert sum(v*v for v in U.values()) <= four
    return edges, len(U), sum(B[u]*v*v for (t, u), v in C.items() if t)


def rank_examples():
    a = greedy_steps(32)
    p = list(accumulate(a, initial=0))
    assert len({y-x for x, y in combinations(p, 2)}) == 66
    records = [(0, 1, 7, 10, 16), (2, 4, 9, 11, 21)]
    lengths = []
    for u, i, j, v, k in records:
        assert k in a and (p[j]-p[i]+k, p[v]-p[u]+k, v-u-j+i) == (133, 225, 4)
        lengths.append(j-i)
    assert lengths == [6, 5]
    invalid = list(accumulate(range(6, 13), initial=0))
    assert len({y-x for x, y in combinations(invalid, 2)}) == 26
    results = []
    for n in (12, 16, 24, 32, 48, 64):
        for steps in (greedy_steps(n), tuple(range(n//2, n+1))):
            full = list(accumulate(steps, initial=0))
            for pts in (full[:12], full[-9:]):
                for shifts in (steps, steps[1:], steps[::2], steps[:1]):
                    results.append(rank_kernel(pts, shifts, n))
    return len(results), sum(e == 2 for e, _, _ in results), sum(v for _, v, _ in results), sum(
        t > 0 for _, _, t in results)


def nested_energy(n, L):
    # §§118–120. All occurrences, then independently keep only actual hits.
    a = greedy_steps(n)
    p = list(accumulate(a, initial=0))
    windows = {p[j]-p[i]: (i, j) for i, j in combinations(range(len(p)), 2)}
    counts, layers, blocks, hits = Counter(), Counter(), Counter(), Counter()
    first_block = {}
    for u in range(len(p)):
        for i, j, v in combinations(range(u+1, min(len(p), u+L+1)), 3):
            d = v-u-j+i
            for k in a:
                y, z = p[j]-p[i]+k, p[v]-p[u]+k
                key = d, y, z
                counts[y, z] += 1
                layers[key] += 1
                blocks[u//L, key] += 1
                assert u//L-first_block.setdefault(key, u//L) <= 1
                if y in windows and z in windows and p[j]-p[u]+k in windows and p[v]-p[i]+k in windows:
                    hits[y, z] += 1
    assert sum(v*v for v in layers.values()) <= 2*sum(v*v for v in blocks.values())
    assert sum(v*v for v in counts.values()) <= L*sum(v*v for v in layers.values())
    energy, selected = Counter(), {}
    for (y, z), v in counts.items():
        energy[y] += v*v
    for (y, z), v in hits.items():
        selected.setdefault(y, {})[z] = v
    zones = 0
    for y, row in selected.items():
        for width in (1, 2, L):
            cells = Counter()
            for z, v in row.items():
                cells[windows[z][0]//width] += v
            # Choose two zones depending on y, including the heaviest one.
            banned = {j for j, _ in cells.most_common(2)}
            values = [v for z, v in row.items() if windows[z][0]//width in banned]
            assert sum(values)**2 <= len(values)*energy[y]
            assert len(values) <= len(banned)*width*(2*L+2)
            zones += 1
    return sum(counts.values()), sum(hits.values()), zones


def side_matching(n, L):
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    windows = {p[j]-p[i]: (i, j) for i, j in combinations(range(len(p)), 2)}
    assert len(windows) == len(steps)*(len(steps)+1)//2
    pairs, layers, sides, hits = Counter(), Counter(), Counter(), {}
    for u in range(len(p)):
        for i, j, t in combinations(range(u+1, min(len(p), u+L+1)), 3):
            for k in steps:
                y, v, left, right = [p[x]-p[z]+k for x, z in ((j,i),(t,u),(j,u),(t,i))]
                pairs[y, v] += 1
                layers[y, v, t-u-j+i] += 1
                for z in (left, right):
                    sides[y, v, z] += 1
                    assert sorted((windows[z-y], windows[v-z])) == [(u, i), (j, t)]
                if all(x in windows for x in (y, v, left, right)):
                    hits.setdefault((y, v), []).append((u, i, j, t, k))
    assert max(sides.values()) == 1
    for (y, v), records in hits.items():
        assert 2*len(records) <= sum(y < z < v and y+v-z in windows and z-y in windows
                                    and v-z in windows for z in windows)
        for (u,i,j,t,_), (U,I,J,T,_) in combinations(records, 2):
            if t <= U:
                assert t-u-j+i > T-U-J+I
    if (n, L) == (64, 8):
        assert (0,2,4,5,36) in hits[105,206] and (14,15,16,17,54) in hits[105,206]
    return sum(pairs.values()), max(pairs.values()), max(layers.values()), max(sides.values())


def coded_input(n, b, d):
    a, c, C, G = d//2, d//2+1, 32*b, 13*b+d
    assert 4*b < d <= 4*b+b//3 and d == a+c
    z = [3*j if j < a else C-G+3*(j-a) for j in range(d)]
    T = 3*b*n-11*c*C-G
    B, r = divmod(T-sum(z), d)
    if r == d-1:
        B, r = B+1, -1
    for j in [i for i in range(d) if i not in (0,a)][:abs(r)]:
        z[j] += 1 if r > 0 else -1
    w = [B+z[j%d]+C*(j//d) for j in range(12*d+1)]
    assert all(x < y for x, y in zip(w, w[1:])) and w[-1]-w[0] == 12*C
    assert w[d]-w[a] == G and sum(w[:a])+sum(w[-c:]) == 3*b*n
    p = list(accumulate(w, initial=0))
    for t in range(1, 13):
        for s in range(len(p)-t*d):
            assert p[s+t*d]-p[s] == t*T+C*(s*t+d*t*(t-1)//2)
    return w


def double_root_witness(b, ds, R):
    # §§126–127. Independent integer choices only outside the input packets.
    n, rng = 10**15, Random(357127+b)
    delta = 3*b*n
    y = 11*delta+134*n//100
    packets = []
    def output(label, total):
        count = 39*b
        step = total//count
        w = [step+(2*j-count+1)*10**5+rng.randrange(-500,500) for j in range(count-1)]
        w.append(total-sum(w))
        packets.append((label, w))
    output(('y',0), y)
    output(('v',0), y+delta)
    for d in ds:
        assert all(gcd(d, e) == 1 for e in ds if e != d)
        a, c = d//2, d//2+1
        w = coded_input(n, b, d)
        packets.extend([(('input',d), w), (('k',d), [y-sum(w[a:-c])])])
        output(('left',d), y+sum(w[:a]))
        output(('right',d), y+sum(w[-c:]))
    steps, spans, segments = [], {}, []
    for (name, d), w in sorted(packets, key=lambda item: item[1][0]):
        gap = R+2*b+2
        if name == 'input':
            a, h = d//2, 11*d+1
            gap += next(t for t in range(b) if (len(steps)+gap+t+a)%b >= a-2*b
                        and (len(steps)+gap+t+a+h)%b < b-(d-a-2*b))
        low = steps[-1] if steps else n//2
        steps.extend(sorted(rng.sample(range(low+1, w[0]), gap)))
        u = len(steps)
        steps.extend(w)
        t = len(steps)
        spans[name,d] = u,t
        segments.append((u//b*b,t//b*b+b-1) if name == 'input' else (u,t))
    steps.extend(sorted(rng.sample(range(steps[-1]+1,n), b)))
    assert all(n//2 < x < z < n for x, z in zip(steps, steps[1:]))
    assert sum(steps) < 2**63
    p = np.array(list(accumulate(steps, initial=0)), dtype=np.int64)
    def value(name, d):
        s,t = spans[name,d]
        return int(p[t]-p[s])
    for d in ds:
        u,t = spans['input',d]
        i,j = u+d//2,t-d//2-1
        assert i//b-u//b == t//b-j//b == 2 and j-i == 11*d+1
        assert [int(p[x]-p[z])+value('k',d) for x in (j,t) for z in (i,u)] == [
            value('y',0), value('left',d), value('right',d), value('v',0)]
    distance = min(c-b1 for (_,b1),(c,_) in zip(segments,segments[1:]))
    assert distance > R
    sums = np.concatenate([p[i+1:]-p[i] for i in range(len(steps))])
    sums.sort()
    assert np.all(sums[1:] > sums[:-1])
    return len(ds), len(steps), len(sums), distance


def translated_witness():
    # §134. Pairwise coprime output lengths suffice; 391 = 17*23.
    b, n, R = 10, 10**14, 20
    ds, lengths = (41,43), (391,397)
    assert gcd(*lengths) == 1
    rng = Random(357134)
    delta = 3*b*n
    roots = [11*delta+rng.randrange(133*n//100,134*n//100) for _ in range(2)]
    packets = {('in',d): coded_input(n,b,d) for d in ds}
    for root in roots:
        angles = {root, root+delta}
        for d in ds:
            w = packets['in',d]
            a,c = d//2,d//2+1
            k = root-sum(w[a:-c])
            packets['step',root,d] = list(range(k,k+len(lengths)))
            angles.update((root+sum(w[:a]), root+sum(w[-c:])))
        assert len(angles) == 2+2*len(ds)
        for z in sorted(angles):
            for s,l in enumerate(lengths):
                D,r = divmod(z+s,l)
                w = [D+2*i-(l-1)+int(i>=l-r) for i in range(l)]
                assert sum(w) == z+s and w[-1]-w[0] < 2*l
                packets['out',z+s] = w
    steps, spans, segments = [], {}, []
    for key, w in sorted(packets.items(), key=lambda item: item[1][0]):
        gap = R+2*b+2
        if key[0] == 'in':
            d = key[1]
            a,h = d//2,11*d+1
            gap += next(t for t in range(b) if (len(steps)+gap+t+a)%b >= a-2*b
                        and (len(steps)+gap+t+a+h)%b < b-(d-a-2*b))
        low = steps[-1] if steps else n//2
        steps.extend(sorted(rng.sample(range(low+1,w[0]),gap)))
        u = len(steps)
        steps.extend(w)
        t = len(steps)
        spans[key] = u,t
        segments.append((u//b*b,t//b*b+b-1) if key[0]=='in' else (u,t))
    distance = min(c-b1 for (_,b1),(c,_) in zip(segments,segments[1:]))
    assert distance > R and all(n//2 < x < y < n for x,y in zip(steps,steps[1:]))
    assert sum(steps) < 2**63
    p = np.array(list(accumulate(steps, initial=0)), dtype=np.int64)
    records = 0
    for root,d,s in product(roots,ds,range(len(lengths))):
        u,t = spans['in',d]
        i,j = u+d//2,t-d//2-1
        assert i//b-u//b == t//b-j//b == 2
        k = steps[spans['step',root,d][0]+s]
        corners = [int(p[x]-p[z])+k for x in (j,t) for z in (i,u)]
        assert corners[0] == root+s and corners[-1] == root+delta+s
        for z in corners:
            lo,hi = spans['out',z]
            assert hi-lo == lengths[s] and int(p[hi]-p[lo]) == z
        records += 1
    # Split by VALUE, so that duplicates across different lengths cannot escape.
    checked = 0
    for base in range(0,int(p[-1])+1,256*n):
        bounds = np.searchsorted(p,p+base)
        ends = np.searchsorted(p,p+base+256*n)
        values = np.concatenate([p[max(i+1,int(bounds[i])):ends[i]]-p[i] for i in range(len(steps))])
        values.sort()
        assert np.all(values[1:] > values[:-1])
        checked += len(values)
    assert checked == len(steps)*(len(steps)+1)//2
    return len(roots), len(ds), len(lengths), records, len(steps), checked, distance


def signed_layers(n, Q):
    # §136. Keep the sign of the length difference of the two crossed windows.
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    layers, groups, extremal = Counter(), Counter(), {}
    disjoint = set()
    for u in range(len(p)):
        for i,j,t in combinations(range(u+1,min(u+Q+1,len(p))),3):
            e, d, osc = i-u-t+j, i-u+t-j, steps[t-1]-steps[u]
            if not e:
                continue
            for k in steps:
                x,z = p[j]-p[u]+k,p[t]-p[i]+k
                key = x,z,e
                assert abs(x-z-e*steps[u]) <= d*osc
                layers[key] += 1
                groups[key,u//Q] += 1
                first,end,width = extremal.setdefault(key,(u,t,osc))
                if end <= u:
                    disjoint.add(key)
                assert abs(e)*(u-first) <= (width+osc)*Q
                extremal[key] = first,min(end,t),max(width,osc)
    if n == 64 and Q == 8:
        assert (131,174,-1) in disjoint
    for key,count in layers.items():
        e, width = abs(key[2]), extremal[key][2]
        squares = sum(groups[key,b]**2 for b in range(len(steps)//Q+1))
        assert e*count**2 <= (2*e+2*width)*squares
    return sum(layers.values()),len(layers),len(disjoint)


def difference_projection(n,Q):
    # (196), counting all potential records before imposing true output hits.
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    inverse, totals = {}, {}
    joint = [Counter(),Counter()]
    for u in range(len(p)):
        for i,j,t in combinations(range(u+1,min(u+Q+1,len(p))),3):
            A,B,I = p[i]-p[u],p[t]-p[j],p[j]-p[i]
            D,E = A+B,abs(A-B)
            assert E and inverse.setdefault((D,E),(u,i,j,t)) == (u,i,j,t)
            joint[0][i-u,t-j,D] += 1
            joint[1][i-u,t-j,A-B] += 1
            for k in steps:
                N = (p[j]-p[i]+k)+(p[t]-p[u]+k)
                assert N == D+2*I+2*k
                totals.setdefault((D,E),set()).add(N)
    assert all(len(row)==len(steps) and max(row)-min(row)<=n for row in totals.values())
    # §139 local bound via rank-and-value triple sums. No FFT or rounding.
    P = p[:Q+1]
    triple = Counter((i+j+k,P[i]+P[j]+P[k]) for i,j,k in product(range(len(P)),repeat=3))
    C = Counter()
    for h in range(-Q,Q+1):
        diff = [P[i+h]-P[i] for i in range(len(P)) if 0<=i+h<len(P)]
        C.update(x-y for x,y in product(diff,repeat=2))
    assert sum(v*v for v in C.values()) <= len(P)*sum(v*v for v in triple.values())
    return len(inverse), *(sum(v*v for v in row.values()) for row in joint)


def center_tables(n,Q):
    # §§141–144. The first three tests include records without output hits.
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    windows = {p[j]-p[i] for i,j in combinations(range(len(p)),2)}
    assert len(windows) == len(steps)*(len(steps)+1)//2
    left, right, tables = set(), set(), Counter()
    local = Counter()
    for u in range(len(p)):
        for i,j,t in combinations(range(u+1,min(u+Q+1,len(p))),3):
            A,B = p[i]-p[u],p[t]-p[j]
            L,R = p[i]+p[u],p[j]+p[t]
            if t<=Q:
                local[u+i,j+t,R-L] += 1
            for k in steps:
                y,v = p[j]-p[i]+k,p[t]-p[u]+k
                N = y+v
                assert 2*k == N+L-R
                assert [2*z-N for z in (y,y+A,y+B,v)] == [-A-B,A-B,B-A,A+B]
                assert (A,t-j,N) not in left and (B,i-u,N) not in right
                left.add((A,t-j,N))
                right.add((B,i-u,N))
                tables[u+i,j+t,N,k] += 1
    if n==64 and Q==8:
        assert tables[3,11,344,32]==2
    C = Counter()
    for h in range(2*Q+1):
        pairs = [p[i]+p[h-i] for i in range(Q+1) if 0<=h-i<=Q]
        C.update(x-y for x,y in product(pairs,repeat=2))
    assert sum(v*v for v in local.values()) <= sum(v*v for v in C.values())
    checks = hits = 0
    for u,i in combinations(range(len(p)-2),2):
        J = range(i+1,min(i+4,len(p)))
        T = range(i+4,min(i+7,len(p)))
        for k in steps:
            def common(zone):
                return sum(p[z]-p[i]+k in windows and p[z]-p[u]+k in windows for z in zone)
            total = sum(all(p[z]-p[x]+k in windows for x,z in product((u,i),(j,t)))
                        for j,t in product(J,T))
            assert common(J)*common(T)==total
            hits += total
            checks += 1
    return len(left),max(tables.values()),checks,hits


def ordered_recombination():
    # §§152,157. Compare integer sums with actual triangles in three copies
    # of a cyclic group, including every translate of the matching.
    cases = triangles = selected = asymmetric = 0
    for n in (12, 16, 24, 32):
        s = list(accumulate(greedy_steps(n), initial=0))
        for v in range(4):
            by_step = {}
            for i,j in combinations(range(1,len(s)),2):
                h,k = s[j]-s[i], s[i]-s[i-1]
                if h//n==v:
                    by_step.setdefault(k,[]).append(h-v*n)
            if not by_step:
                continue
            assert max(map(len,by_step.values()))<=2
            A = [(vals[0],k) for k,vals in by_step.items()]
            Y = {h+k for h,k in A}
            assert len(Y)==len(A)==len({h for h,_ in A})
            N = 4*n
            edges = [set() for _ in range(3)]
            for h,k in A:
                for x in range(N):
                    y,z = (x+h)%N,(x+h+k)%N
                    for E,e in zip(edges,((x,y),(y,z),(x,z))):
                        assert e not in E
                        E.add(e)
                    selected += 1
            count = sum((y,z) in edges[1] and (x,z) in edges[2]
                        for x,y in edges[0] for z in range(N))
            directions = Counter((i>j)-(i<j) for i,(h,_) in enumerate(A)
                                 for j,(_,k) in enumerate(A) if h+k in Y)
            assert count==N*sum(directions.values()) and directions[0]==len(A)
            triangles += count
            asymmetric += directions[1]!=directions[-1]
            cases += 1
    assert asymmetric and triangles>selected
    return cases,selected,triangles,asymmetric


def opposite_shifts(n,q,steps=None):
    # §§159–160. Equality of the two directions is not assumed.
    if steps is None:
        steps = greedy_steps(n)
    s = list(accumulate(steps,initial=0))
    groups = {}
    for l in range(q,2*q):
        for i in range(len(steps)-l-1):
            h,z,k = (s[i+j+l]-s[i+j] for j in range(3))
            e = h+k-2*z
            assert e==steps[i+l+1]-steps[i+l]-steps[i+1]+steps[i]
            assert min(k-z,z-h)>=l
            groups.setdefault((h//q,e),[]).append((h,k,i,l))
    T = [x for x in range(q) if x%3!=1]
    weight = Counter(x-y for x,y in product(T,repeat=2))
    plus = minus = separated = translates = repeated = 0
    for G in groups.values():
        H = {a[0]:a for a in G}
        K = {a[1]:a for a in G}
        assert len(H)==len(K)==len({h+k for h,k,_,_ in G})==len(G)
        hits = set()
        for d in G:
            h,k,_,_ = d
            for t in range(1-q,q):
                if not t or h+t not in H or k-t not in K:
                    continue
                a,b = H[h+t],K[k-t]
                hits.add((a,b,d))
                assert a[0]+b[1]==h+k and len({a,b,d})==3
                plus += t>0
                minus += t<0
                ranges = sorted((i,i+l+2) for _,_,i,l in (a,b,d))
                separated += all(r<x for (_,r),(x,_) in zip(ranges,ranges[1:]))
                repeated += weight[t]
        assert hits=={(a,b,d) for a,b,d in product(G,repeat=3)
                      if a!=d and a[0]+b[1]==d[0]+d[1]}
        # Count each solution again by a common translate of T.
        for u in {h-x for h in H for x in T}:
            sub = [a for a in G if a[0]-u in T]
            translates += sum(a!=d and d[0]+d[1]-a[0] in K for a,d in product(sub,repeat=2))
    assert translates==repeated
    return len(groups),plus,minus,separated,repeated


def opposite_witness():
    # Three arithmetic blocks with h_a=h_d+8 and h_b=h_d-16.
    h = 4561225
    steps = []
    for l,v in ((53,h+8),(47,h-16),(43,h)):
        assert v%l==0 and v//40==h//40
        z = v//l-l//2
        if steps:
            steps.append((steps[-1]+z)//2)
        steps.extend(range(z,z+l+2))
        assert sum(steps[-l-2:-2])==v and sum(steps[-l:])==v+2*l
    assert h-16+2*47==h+2*43-8
    assert 2*steps[0]>=steps[-1] and all(x<y for x,y in zip(steps,steps[1:]))
    s = list(accumulate(steps,initial=0))
    differences = {y-x for x,y in combinations(s,2)}
    assert len(differences)==len(s)*(len(s)-1)//2
    counts = opposite_shifts(steps[-1],40,steps)
    assert counts[1] and counts[3] and counts[4]
    return len(steps),len(differences),counts


def tilted_witness():
    # §162. CRT example with five times and two nonzero slope changes.
    q,J = 128,2
    lengths = (173,149,137,163,193,199,139,181)
    blocks = [(157,0,0,0)]
    H,M = q//2,q
    for (j,t),l in zip(product((-2,-1,1,2),(3,4)),lengths):
        blocks.append((l,j*(157+t-l),j,t))
    for l,D,_,_ in blocks:
        H += M*((-D-H)*pow(M,-1,l)%l)
        M *= l
    H += M
    steps = []
    rng = Random(357)
    for l,D,j,t in sorted(blocks,reverse=True):
        low = (H+D)//l-l//2-J
        if steps:
            width = (low-steps[-1]-1)//4
            left = steps[-1]+1
            steps.extend(left+b*width+rng.randrange(width) for b in range(4))
        start = len(steps)+J
        steps.extend(range(low,low+l+2*J))
        assert (H+D)//q==H//q
        for s in range(-J,J+1):
            w = sum(steps[start+s:start+s+l])
            assert w==H+D+s*l
            if s==j:
                assert w==H+j*(157+t)
    assert 2*steps[0]>=steps[-1] and all(a<b for a,b in zip(steps,steps[1:]))
    p = list(accumulate(steps,initial=0))
    count = len({y-x for x,y in combinations(p,2)})
    assert count==len(p)*(len(p)-1)//2
    return H,len(steps),count


def kernel_lifts():
    # §164. Exhaust the four vertex classes of a small product group.
    mod = (3,3,2,2,2)
    V = list(product(*(range(n) for n in mod)))
    def columns(p):
        H,X,h,x,z = p
        return (X,x),(X,(x+z)%2),(H,h),(H,(h+z)%2)
    E = {(a,a,b,b,0) for a,b in product(range(3),range(2)) if (a,b)!=(2,1)}
    labels = list(map(set,zip(*(columns(p) for p in E))))
    K = [[p for p in V if columns(p)[i]==(0,0)] for i in range(4)]
    assert all(len(c)==len(E) for c in labels)
    counts = Counter()
    faces = [set() for _ in K]
    for U in product(*K):
        p = tuple(sum(x)%m for x,m in zip(zip(*U),mod))
        counts[p] += 1
        if p in E:
            for i,F in enumerate(faces):
                edge = U[:i]+U[i+1:]
                assert edge not in F
                F.add(edge)
    assert len(counts)==len(V) and len(set(counts.values()))==1
    allowed = [p for p in V if all(x in L for x,L in zip(columns(p),labels))]
    assert E.issubset(allowed)
    return len(V),counts[V[0]],len(faces[0]),len(allowed)


def translated_grids(n,q):
    # §§163–166. Check the full translation and diagonal on real endpoints;
    # off-diagonal targets are not presumed to be occupied.
    a = greedy_steps(n)
    S = list(accumulate(a,initial=0))
    terms = (-1,0,1)
    rows = {}
    for i in range(1,len(a)):
        for r in range(i+q,min(i+2*q,len(a))):
            H = S[r]-S[i]
            rows.setdefault((H//n,a[i]-a[i-1],a[r]-a[r-1]),[]).append((i,r,H))
    tests = distant = diagonal = 0
    for G in rows.values():
        for (i,r,H),(j,_,_),(k,s,B) in product(G,repeat=3):
            if not 0<abs(a[j]-a[k])<q or a[j]//q!=a[k]//q:
                continue
            x,y = a[j],a[s]
            z = y-x
            D = H-(S[s]-S[j])
            assert D==H-B+S[j]-S[k]
            assert 2*abs(D)>=n*abs(j-k)-2*n
            for u,v in product(terms,repeat=2):
                value = S[r+v]-S[i+u]-u*(x-a[i])+v*(y-a[r])
                assert value==S[s+v]-S[j+u]+D
                high = H//q+(v-u)*(x//q)
                low = H%q+(v-u)*(x%q)+v*z
                assert q*high+low==H-u*x+v*y
                if u==v:
                    assert value==S[r+v]-S[i+u]+u*(z-(a[r]-a[i]))
                    diagonal += 1
            tests += 1
            distant += abs(D)>n
    return tests,distant,diagonal


def transfer_check(n,q):
    # §§169–170: weighted autocorrelation and the diagonal in (232).
    a = greedy_steps(n)
    S = list(accumulate(a,initial=0))
    X,N = 8*n*q,64*n*q
    pairs = [(i,j) for i,j in combinations(range(len(S)),2) if q<=2*(j-i)<=6*q]
    rng = Random(357+n)
    g = {e:rng.choice((-1,1)) for e in pairs}
    energy = np.zeros(N)
    freq = Counter()
    coverage = Counter()
    for i in range(len(S)):
        ends = [j for u,j in pairs if u==i]
        coeff = np.zeros(N)
        for j in ends:
            coeff[S[j]-S[i]] = g[i,j]
            for k in ends:
                if j!=k:
                    coverage[S[j]-S[k]] += 1
                    freq[S[j]-S[k]] += g[i,j]*g[i,k]
        energy += abs(np.fft.fft(coeff))**2
    assert max(coverage.values())<=3*q+1
    exact = N*sum(c*c for c in freq.values())
    assert abs(np.sum((energy-len(pairs))**2)-exact)<1e-6*exact
    # Dualize (231), once via Delta and once via the center value h.
    w = [rng.choice((-1,1)) for _ in range(2*X+1)]
    centers = {S[j]-S[i]:g[i,j] for i,j in pairs}
    assert len(centers)==len(pairs)
    by_shift = Counter()
    total = 0
    for i,j in pairs:
        U = S[j]-S[i]
        for h,v in centers.items():
            by_shift[h-U] += g[i,j]*v*centers.get(h-a[i],0)
        for y,v in centers.items():
            total += g[i,j]*v*centers.get(y+a[i],0)*w[X+y-(S[j]-S[i+1])]
    assert total==sum(w[X+k]*v for k,v in by_shift.items())
    return len(pairs),max(coverage.values()),len(by_shift),total


def endpoint_smoothing(n,X,Y):
    # §§171–172: integer multiplicities for each rounded left endpoint.
    a = greedy_steps(n)
    S = np.array(list(accumulate(a,initial=0)))
    m = len(a)
    L = (2*Y+n-1)//n+1
    origins = np.arange(1-Y,S[-1]+1)
    block = ((origins[:,None]<=S)&(S<origins[:,None]+Y)).astype(np.int64)
    p = np.searchsorted(S,origins,side='right')-1
    mult = np.array([block[p==i].sum(axis=0) for i in range(m+1)]).T
    assert mult.sum(axis=0).max()<=(L+1)*n
    assert all(0<=i-j<=L for i,j in zip(*np.nonzero(mult)))
    assert np.all(block.sum(axis=0)==Y)
    assert np.all(mult.sum(axis=1)<=Y)
    W = np.zeros((m+1,m+1),dtype=np.int64)
    profile = [Fraction(0) for _ in range(X+2)]
    for i,j in combinations(range(m+1),2):
        if S[j]-S[i]<=X:
            W[i,j] = (i//3+2*(j//4))%3-1
            v = Fraction(int(W[i,j]),a[j-1])
            for h in range(S[j-1]-S[i]+1,S[j]-S[i]+1):
                profile[h] += v
    assert sum(profile)==W.sum()
    tv = sum(abs(np.diff(np.pad(W,1),axis=b)).sum() for b in (0,1))
    assert sum(abs(x-y) for x,y in zip(profile,profile[1:]))<=Fraction(int(2*tv+m),n)
    smooth = mult@W@mult.T
    err = abs(W*Y**2-smooth).sum()
    assert err<=L*tv*Y*max(Y,int(mult.sum(axis=0).max()))
    # Independent direct expansion: aggregate all physical windows by p(x).
    for theta in (0,1/13,1/37,0.173):
        v = np.exp(2j*np.pi*S*theta)
        waves = (block*v).sum(axis=1)
        grouped = np.array([waves[p==i].sum() for i in range(m+1)])
        direct = (grouped.conj()[:,None]*W*grouped).sum()
        assert abs(direct-(v.conj()[:,None]*smooth*v).sum())<1e-6
        assert abs(direct)<=4*X*(abs(waves)**2).sum()+1e-6
    return int(tv),int(err),int(np.trace(smooth))


def slope_law():
    # §§173–175: finite root identity, affine images, and an illegal control.
    n = 4096
    a = [int(n*(.55 if 20*s<=n else .65)*np.exp(3*s/n)) for s in range(1,n//10+1)]
    assert n//2<=a[0]<a[-1]<=n and min(np.diff(a))>=1
    S = list(accumulate(a,initial=0))
    losses = len(a)*(len(a)+1)//2-len({y-x for x,y in combinations(S,2)})
    assert losses>0
    g = np.pad(np.diff(a).astype(float),(0,n-len(a)+1))
    levels = [np.repeat(g.reshape(-1,2**k).mean(axis=1),2**k) for k in range(13)]
    tests = 0
    for f,h in combinations(levels,2):
        use = h>0
        gap = (np.sqrt(h)-np.sqrt(f)).mean()
        rhs = ((np.sqrt(f[use])-np.sqrt(h[use]))**2/(2*np.sqrt(h[use]))).sum()/n
        assert abs(gap-rhs)<1e-12
        for R in (1,3,10):
            assert (abs(f-h)*(h<=R)).mean()**2<=8*np.sqrt(R)*gap+1e-12
        tests += 1
    # Count values in a short interval by slope. Equal slopes form the atoms.
    widths = atoms = 0
    for k in (-20,-3,0,5,30):
        for u,v in product((1,2,3,3,6),repeat=2):
            values = [u*x-v*(x+k) for x in range(101) if 0<=x+k<=100]
            assert all(z==-v*k for z in values) if u==v else len(set(values))==len(values)
            if u==v:
                atoms += 1
            else:
                for w in range(-200,201,10):
                    assert sum(abs(z-w)<=4 for z in values)<=1+8//abs(u-v)
                    widths += 1
    return tests,atoms,widths,losses


def motion_checks(n,q):
    # §§176–180. Count inversions directly and via the exact shift interval.
    a = greedy_steps(n)
    S = list(accumulate(a,initial=0))
    windows = [(i,j,S[j]-S[i],a[j]-a[i]) for i,j in combinations(range(len(a)),2)
               if S[j]-S[i]<=n*q]
    pairs = crosses = 0
    for i,j,x,z in windows:
        for u,v,y,d in windows:
            if x>=y:
                continue
            gap = S[v+1]-S[u+1]-S[j+1]+S[i+1]
            assert gap==y-x+d-z and gap!=0
            assert (gap<0)==(0<y-x<z-d)
            pairs += 1
            crosses += gap<0
    centers = 0
    for i,j,x,z in windows:
        if not i:
            continue
        l = j-i
        V = Fraction(x,l)
        nxt = Fraction(S[j+1]-S[i-1],l+2)
        assert (nxt-V)*(l+2)==a[i-1]+a[j]-2*V
        assert 0<=Fraction(S[j+1]-S[i],l+1)-V<=(a[j]-a[i])/Fraction(l+1)
        centers += 1
    return pairs,crosses,centers


def shifted_multipliers(q):
    # §§179–183. Short-group expansions with and without a twist.
    H = 7
    l = np.arange(q,2*q,dtype=float)
    checks = 0
    for xi,rate,step in product((0,1,q/3,q,5*q,q**2,q**3), (0,1/3,1/5), (1,2)):
        powers = np.exp(2j*np.pi*rate*np.arange(H)[:,None]
                        -1j*xi*np.log((l+step*np.arange(H)[:,None])/q))
        sq = np.sum(abs(powers.mean(axis=0))**2/l)
        expansion = np.sum(1/l)/H
        for u,v in combinations(range(H),2):
            phase = 2*np.pi*rate*(u-v)-xi*np.log1p(step*(u-v)/(l+step*v))
            expansion += 2*np.sum(np.cos(phase)/l)/H**2
        assert abs(sq-expansion)<1e-9
        checks += 1
    return checks


def value_pieces(n):
    # §§181–184. Exact preimages and divisibility obstruction for equal-sum splits.
    from bisect import bisect_right
    a = greedy_steps(n)
    S = list(accumulate(a,initial=0))
    copies = Counter()
    splits = bad = 0
    for i,j in combinations(range(len(S)),2):
        h = S[j]-S[i]
        for r in range(2,8):
            if h<=4*r*n:
                continue
            cuts = [bisect_right(S,S[i]+t*h//r)-1 for t in range(r+1)]
            assert cuts[0]==i and cuts[-1]==j
            pieces = []
            for t,(u,v) in enumerate(zip(cuts,cuts[1:])):
                d = S[v]-S[u]
                assert u<v and abs(r*d-h)<=r*n
                assert abs(S[i]-S[u]+t*d)<=(t+1)*n
                assert abs(S[j]-S[u]-(r-t)*d)<=(r-t+1)*n
                copies[r,t,u,v] += 1
                assert copies[r,t,u,v]<=(4*(t+1)+1)*(4*(r-t+1)+1)
                pieces.append(d%r)
            if h%r:
                assert len(set(pieces))>1
                bad += 1
            splits += 1
    return splits,bad,max(copies.values())


def block_phases(q):
    # §§186–188: variable inputs, grouping, Cauchy, partial summation.
    l = np.arange(q,2*q,dtype=float)
    j = np.arange(6)[:,None]
    d = np.exp(2j*np.pi*np.sqrt(2)*l**2/q)*(1+np.cos(l))/2
    tests = 0
    for xi in (1,q/3,q,3*q,q**1.7,q*q):
        z = np.exp(-1j*xi*np.log((l+j)/q))
        u = z.mean(axis=0)*d
        for size in (1,3,7,q):
            sums = np.add.reduceat(u,np.arange(0,q,size))
            assert np.sum(abs(sums)**2)<=size*np.sum(abs(u)**2)+1e-9
            tests += 1
        for s,t in combinations(range(6),2):
            w = abs(d)**2
            v = z[s]*z[t].conj()
            p = np.cumsum(v)
            assert abs(np.sum(v*w)-p[-1]*w[-1]+np.sum(p[:-1]*np.diff(w)))<1e-9
            tests += 1
    return tests


def sampled_harmonics():
    # §190: squared Fejer expansion and the phase after differencing in y.
    rng = Random(357)
    tests = 0
    for M in (2,5,9,16):
        weights = M-np.abs(np.arange(1-M,M))
        coeff = np.convolve(weights,weights)
        coeff = coeff/coeff[2*M-2]
        freq = np.arange(2-2*M,2*M-1)
        for _ in range(64):
            a,y,h = rng.uniform(0.5,1),rng.uniform(-20,20),rng.uniform(-8,8)
            l = rng.choice((-1,1))*rng.randrange(5,80)
            v = rng.uniform(-0.5,0.5)
            assert abs((a-l*a/(l+v))*(l+v)-v*a)<1e-12
            phases = np.exp(2j*np.pi*freq*y/a)
            kernel = abs(np.exp(2j*np.pi*np.arange(M)*y/a).sum())**4
            assert abs(np.sum(coeff*phases)-kernel/np.sum(weights**2))<1e-9
            pair = phases*np.exp(-2j*np.pi*freq*(y+h)/a)
            assert np.max(abs(pair-np.exp(-2j*np.pi*freq*h/a)))<1e-10
            tests += 1
    return tests


def common_frequency(n,q):
    # §§187,191–193: use real prefix phases and an asymmetric complex test.
    a = greedy_steps(n)
    s = list(accumulate(a,initial=0))
    l = np.arange(-4*q,4*q+1)
    alpha = np.sqrt(2)/5
    pair_errors = checks = coeffs = 0
    for H in (2,3,5):
        size = 3*(len(l)+H)
        beta = np.arange(size)/size
        for i in range(len(a)-H+1):
            t = np.arange(H)
            d = np.array(s[i:i+H])-s[i]
            z = np.exp(-2j*np.pi*alpha*d)
            y = l*a[i]/n
            f = np.exp(2j*np.pi*(y**2/7+y/11))/(1+(y/q)**2)
            A = np.fft.ifft(f,size)*size*np.exp(2j*np.pi*l[0]*beta)
            pi = abs(A)**2/q
            Zneg = np.fft.ifft(z,size)*size/H
            direct = np.sum(abs(np.convolve(f,z/H))**2)/q
            assert abs(direct-np.mean(pi*abs(Zneg)**2))<1e-10
            assert abs(np.mean(abs(Zneg)**2)-1/H)<1e-12
            assert np.max(pi/q)<=np.sum(abs(f))**2/q**2+1e-10
            checks += 1
            for h in range(1,H+1):
                assert abs(np.mean(pi*np.exp(-2j*np.pi*h*beta))-
                           np.sum(f[h:]*f[:-h].conj())/q)<1e-10
                coeffs += 1
            for r in range(H,min(len(a)-i,2*q)+1):
                w = s[i+r]-s[i]
                err = abs(w-d-(r-t)*a[i])
                assert np.all(err<=abs(w-r*a[i])+abs(d-t*a[i]))
                pair_errors += H
    return checks,coeffs,pair_errors


def switching_phases(q):
    # §194: this control is strictly increasing but has an explicit collision.
    r = int(q**0.5)
    assert r*r==q and q>=16 and q & (q-1)==0
    n = q**4
    base = n//2+2
    i = (base+8)//6
    assert (base+8)%6==0 and i+3<n//8
    assert sum(base+2*s for s in range(1,5)) == sum(base+2*s for s in range(i+1,i+4))
    starts = 0
    low = 1.0
    # Check one full cycle of blocks; all later blocks repeat these parities.
    for j in range(r):
        x = np.arange(q*q)
        phase = np.exp(2j*np.pi*j*x/r)
        signs = np.where(phase.real>=0,1,-1)
        steps = base+2*(n//8+j*q*q+x[1:])+(signs[1:]!=signs[:-1])
        assert np.all(np.diff(steps)>0) and steps[-1]<=n
        assert np.array_equal(1-2*(np.cumsum(steps)%2),signs[1:]*signs[0])
        corr = np.cumsum(signs*phase.conj())
        amps = abs(corr[q-1:]-np.r_[0,corr[:-q]])/q
        assert min(amps)>=0.5-1e-10
        low = min(low,min(amps))
        starts += len(amps)
    return starts,round(float(low),6),i


def angle_tables():
    # §§146–147. For an arithmetic progression of steps, n is big enough
    # to separate lengths. The angles here need not be actual output hits.
    n = 10**14
    def S(j):
        return j*(n+j-1)//2
    def cell(p,r,i,t):
        u,j = p-i,r-t
        A,B = S(i)-S(u),S(t)-S(j)
        Z = S(t)+S(j)-S(u)-S(i)
        return Z,[(r-p+sign*(i-u)+other*(t-j),sign*A+other*B)
                  for sign,other in product((-1,1),repeat=2)]
    tested = 0
    for b in range(3,10):
        for p,r in product(range(2*b,4*b-1),range(18*b,20*b-1)):
            rows = [[],[]]
            for i,t in product(range(2*b,3*b),range(10*b,11*b)):
                if 0<=p-i<b and 8*b<=r-t<9*b:
                    Z,angles = cell(p,r,i,t)
                    rows[Z%2].extend(x for _,x in angles)
            for row in rows:
                row.sort()
                assert all(y-x>=2*b for x,y in zip(row,row[1:]))
                tested += len(row)
    # Choose l,b for the local slope hypotheses directly (no density claim).
    b,l = 4096,160
    W = l//8
    p,r = 3*l-1,14*b+l-1
    groups = {}
    for i,t in product(range(2*l,3*l),range(8*b,8*b+l)):
        Z,angles = cell(p,r,i,t)
        groups.setdefault((Z%2,Z//(2*W)),[]).append((i,t,Z,angles))
    repeats = pairs = 0
    for row in groups.values():
        assert max(z for _,_,z,_ in row)-min(z for _,_,z,_ in row)<=2*W
        for (i,t,z,_),(ii,tt,zz,_) in combinations(row,2):
            assert 0<4*(tt-t)<ii-i
            repeats += z==zz
            pairs += 1
        angles = [item for *_,a in row for item in a]
        assert len({h for h,_ in angles}) == len(angles)
        vals = sorted(x for _,x in angles)
        assert all(2*(y-x)>=n for x,y in zip(vals,vals[1:]))
    assert pairs>0
    return tested,len(groups),pairs,repeats,max(map(len,groups.values()))


def relaxed_graph():
    # §§137,140. Sample two separate gap graphs with exact integer arithmetic.
    b,n = 1000,10**18
    Is = range(501,531,2)
    Js = range(4001,4101,2)
    T = 3*b*b*n//2
    isprime = lambda x: all(x%l for l in range(2,int(x**.5)+1))
    old = 0
    for i,j in product(filter(isprime,Is),filter(isprime,Js)):
        D,E = T//(2*i)*2,T//(2*j)*2-200*b*b
        A,B,a,c = (D+E)//2,(D-E)//2,(j+i)//2,(j-i)//2
        assert 80*b*a*c < B*a-A*c < 120*b*a*c
        old += 1
    ratios = {Fraction(i,j):(i,j) for i,j in product(Is,Js) if gcd(i,j)<=10}
    def ramp(l,Z):
        U,v = divmod(Z-l*(l-1)//2,l)
        assert l*U+l*(l-1)//2+v == Z
        return U,U+l-1+int(v>0)
    pairs, shared = set(),set()
    tested = 0
    for i,j in ratios.values():
        a,c = (j+i)//2,(j-i)//2
        # Force a common A on many different labels to expose the failure.
        shared_A = 165*b*n//100
        start = (2*j*(shared_A+100*b*b)+i+j-1)//(i+j)
        for D in (290*b*n//100,296*b*n//100,start):
            assert 290*b*n//100 <= D <= 296*b*n//100
            A = (j+i)*D//(2*j)-100*b*b
            B,E = D-A,2*A-D
            if A == shared_A:
                shared.add(a)
            assert (D,E) not in pairs
            pairs.add((D,E))
            assert 200*b*b*j <= i*D-j*E < (200*b*b+2)*j
            N0 = 70*b*n+(i+j-9*b//2)*n
            h = ((N0-D)*j+D)//(2*D)
            I = (2*h*D+j)//(2*j)
            l1,l2 = ramp(a,A)
            m1,m2 = ramp(h,I)
            r1,r2 = ramp(c,B)
            assert n//2<l1<l2<m1<m2<r1<r2<n and r2-l1<150*b
            for k in (n//2,n):
                N = D+2*I+2*k
                assert abs(N-N0)<=3*n and 32*b*n<I+k<I+k+D<40*b*n
            tested += 1
    assert len(shared)>1
    return old,len(ratios),tested,len(shared)


def translated_rows(n, L, span):
    # §§128–129: finite row pigeonhole and equal-length exclusion.
    steps = greedy_steps(n)
    p = list(accumulate(steps, initial=0))
    windows = {p[j]-p[i]: (i, j) for i, j in combinations(range(len(p)), 2)}
    assert len(windows) == len(steps)*(len(steps)+1)//2
    rows, patterns = {}, Counter()
    for u in range(len(p)):
        for i,j,t in combinations(range(u+1, min(len(p),u+span+1)), 3):
            corners = tuple(p[x]-p[z] for x in (j,t) for z in (i,u))
            for k in steps:
                if all(x+k in windows for x in corners):
                    rows.setdefault((corners,k//L), []).append(k)
    checks = 0
    for (corners,_), ks in rows.items():
        k = ks[0]
        P = tuple(x-k for x in steps if k <= x <= ks[-1])
        S = tuple(x-k for x in ks)
        assert 0 == S[0] == P[0] and S[-1] == P[-1] < L and set(S) <= set(P)
        patterns[P,S] += 1
        for s,t in combinations(S, 2):
            for h in corners:
                i,j = windows[h+k+s]
                a,b = windows[h+k+t]
                if j-i == b-a:
                    assert a > i and t-s >= (a-i)*(j-i)
                checks += 1
    assert len(patterns) <= 3**L and max(patterns.values())*3**L >= len(rows)
    return len(rows), len(patterns), sum(c for (_,s),c in patterns.items() if len(s)>1), checks


def packet_control():
    # The affine replacement has identical 2d-window sums across both packets.
    D = 41*43*10**8+1
    for d in (41,43):
        w = [(D-1)//d-12*d-11+2*j for j in range(12*d+1)]
        a, c, s = d//2,d//2+1,5*d+6
        assert sum(w[:a])+sum(w[-c:]) == D == 1+sum(w[s:s+2*d])//2
        assert sum(w[s:s+2*d]) == 2*(D-1)
    return 2*(D-1)


def diagonal_control():
    p = [0, 1, 3, 7]
    assert len({b-a for a, b in combinations(p, 2)}) == 6
    def cost(t, diagonal):
        R = Counter(y-z+offset for pts, offset in ((p[:2], 0), (p[2:], t))
                    for y, z in product(pts, repeat=2) if diagonal or y != z)
        return sum(v*v for v in R.values())
    result = [(cost(0, d), cost(-3, d)) for d in (False, True)]
    assert result == [(4, 6), (20, 14)]
    return result


def orthogonal_control(q):
    idx = np.arange(q)
    v = np.exp(2j*np.pi*np.outer(idx*(idx+1)//2, idx)/q)
    w = v-v.mean(axis=0)
    gram = np.einsum('ij,ik->jk', w.conj(), w)/q
    cost = (abs(gram)**2-1/q)/q
    assert abs(np.trace(cost)-(1-2/q)) < 1e-10
    assert abs(cost.sum()-np.trace(cost)+1-1/q) < 1e-10
    return 1


def extension_tests(a, n, x):
    # §§52–56: enumerate by actual endpoints first, then by difference values.
    p = list(accumulate(a, initial=0))
    m = len(a)
    assert n//2 <= min(a) <= max(a) <= n
    windows = {(i, j): p[j]-p[i] for i, j in combinations(range(m+1), 2)}
    inverse = {y: ij for ij, y in windows.items()}
    assert len(inverse) == len(windows)
    q, t = x//(4*n), ceil(2*x/n)
    out, columns, rows = Counter(), Counter(), Counter()
    for (i, j), h in windows.items():
        for u in (i-1, j):
            if 0 <= u < m and h+a[u] <= x:
                y = h+a[u]
                assert inverse[y] == (min(i, u), max(j, u+1))
                out[y] += 1
                columns[a[u]] += 1
                rows[h] += 1
    assert out == Counter({y: 2 for y in inverse if y <= x and y not in a})
    assert max(columns.values(), default=0) <= 2*t and max(rows.values(), default=0) <= 2
    # Positive directed counts and arbitrary complex input coefficients; the
    # target consists of windows wholly inside the last two thirds.
    size = 4*x+2*n+1
    source = {h: (2*i-j+1)+1j*(j-i) for (i, j), h in windows.items()
              if h <= x and j <= 2*m//3}
    target = {h for (i, j), h in windows.items() if i >= m//3 and h <= x}
    u, v = np.zeros(size, complex), np.zeros(size)
    for h, z in source.items():
        u[h] = z
    v[list(target)] = 1
    corr = np.fft.ifft(np.fft.fft(u).conj()*np.fft.fft(v))
    for k in (-n, -1, 0, 1, n, *a):
        direct = sum(z.conjugate() for h, z in source.items() if h+k in target)
        assert abs(corr[k]-direct) < 1e-7
    pairs = [(i, j) for i, j in combinations(range(m), 2)
             if j >= i+2 and a[i]//q == a[j]//q]
    shifts = Counter(a[j]-a[i] for i, j in pairs)
    assert max(shifts.values(), default=0) <= n
    far = same = deleted = 0
    for i, j in pairs:
        k = a[j]-a[i]
        h = windows[i+1, j]
        assert h+a[i] == windows[i, j] and h+a[j] == windows[i+1, j+1]
        assert j-i <= k < q and h+a[j] <= x//4
        for y, first in inverse.items():
            if y+k > x or y+k not in inverse:
                continue
            second = inverse[y+k]
            ends = sorted([first, second, (i, j+1)])
            if any(b >= c for (_, b), (c, _) in zip(ends, ends[1:])):
                continue
            far += 1
            (l, r), (s, u0) = sorted([first, second])
            w1, w2 = windows[l, r], windows[s, u0]
            gap = a[s]-a[r-1]
            assert gap >= s-r+1
            assert (u0-s)*gap-k <= ((r-l)-(u0-s))*a[r-1]
            same += r-l == u0-s
            for left, right in product((a[l], a[r-1]), (a[s], a[u0-1])):
                assert abs((w1-left)-(w2-right)) >= gap-k
                deleted += 1
    return sum(out.values()), len(pairs), far, same, deleted


def constant_examples(h):
    # §59: enumerate all windows, including windows crossing either join.
    r, s, length = 3*h+1, 2*h+1, h//2
    off = 4*(sum(range(length, length+r))-sum(r*i//s for i in range(s)))
    base = 10000*s**4+(-off-2)*pow(r, -1, s) % s
    high, rem = divmod(r*base+off+2, s)
    low = base-base//(10*s)
    assert not rem and gcd(r, s) == 1
    if h % 2 == 0:
        assert off % s == s-1 and low % (2*s) == 2
    a = ([low, low+1, low+2]+[base+4*i for i in range(r+3*length)]
         + [high+4*(r*i//s) for i in range(s+2*length)])
    assert 2*a[0] >= a[-1] and all(x < y for x, y in zip(a, a[1:]))
    p = list(accumulate(a, initial=0))
    diffs = {y-x for x, y in combinations(p, 2)}
    assert len(diffs) == len(a)*(len(a)+1)//2
    b, d = 3+length, 3+r+3*length
    for t in range(length+1):
        assert p[d+t+s]-p[d+t]-p[b+t+r]+p[b+t] == a[2]-a[0] == 2
    return len(diffs), length+1


def trajectory_tests(a, length, q):
    # §§57–60: test actual trajectories without discarding sign changes.
    p = list(accumulate(a, initial=0))
    rows = []
    for b, end in combinations(range(len(p)-length), 2):
        vals = [p[end+t]-p[b+t] for t in range(length+1)]
        vel = a[end]-a[b]
        variation = max(a[i+length-1]-a[i] for i in (b, end))
        for t, y in enumerate(vals):
            assert abs(y-vals[0]-t*vel) <= t*variation
        rows.append((b, end-b, vals, vel, variation))
    total = skip = flat = curvature = 0
    half = length//2
    for b, r, ref, vel, variation in rows:
        partners = []
        for d, s, vals, speed, var in rows:
            if abs(vals[0]-ref[0]) > q:
                continue
            gaps = [y-x for x, y in zip(ref, vals)]
            for t, k in enumerate(gaps):
                assert abs(k-gaps[0]) <= t*(abs(speed-vel)+variation+var)
            if r != s and gaps[0] > 0:
                total += 1
                skip += min(gaps) < 0 and 0 not in gaps
                flat += len(set(gaps)) == 1
            partners.append((d, s, max(abs(k-gaps[0]) for k in gaps)))
        for (d, s, e), (d2, s2, e2) in combinations(partners, 2):
            h = d2-d
            if not 1 <= h <= half or s <= s2:
                continue
            for t in range(length-half-h+1):
                diff = ref[t+h+half]-ref[t+h]-ref[t+half]+ref[t]
                assert diff >= half*(s-s2)-2*(e+e2)
                curvature += 1
    return total, skip, flat, curvature


def slide_tests(a):
    # §§61–63. Two pairs of partners with the same length drop, measured
    # relative to the first window. Errors need not be small for these tests.
    p = list(accumulate(a, initial=0))
    count = comparisons = centers = 0
    for u, w, delta, offset, s, size in product((1, 2), (2, 3), (-1, 0, 1),
                                                (1, 3), (7, 9), (1, 3)):
        d = 2
        h, g = w+u, w+u+delta
        # Second pair begins at the end of the first pair in the sorted list
        # of starts; v is the difference of the two later right endpoints.
        v = g-u+offset
        windows = [(d, s), (d+h, s-u), (d+h+offset, s-u), (d+h+offset+g, s-2*u)]
        last = len(a)-max(b+r for b, r in windows)
        vals = [[p[b+r+t]-p[b+t] for t in range(last+1)] for b, r in windows]
        vel = [[row[t+size]-row[t] for t in range(last-size+1)] for row in vals]
        base = vel[0]
        err = max(abs(x-y) for row in vel for x, y in zip(row, base))
        f = [x-y for x, y in zip(base[h:], base)]
        def slide(t, k):
            assert t+k <= len(f)
            return sum(f[t:t+k])
        for t in range(s):
            assert abs(slide(t+v, h)-slide(t, g)) <= 4*h*err
            comparisons += 1
        for t in range(v):
            assert abs(slide(t+s, w)-slide(t, h)) <= 4*h*err
            comparisons += 1
        lhs = sum(slide(t, g)-slide(t, h) for t in range(s))
        rhs = sum(slide(t+s+w, u) for t in range(v))
        assert abs(lhs-rhs) <= 4*h*(s+v)*err
        e = d+s
        for t in range(last+1):
            z = p[e+t+w]-p[e+t]-p[d+t+h]+p[d+t]
            assert z == vals[1][t]-vals[0][t]
            if e+t+w < len(a):
                wider = p[e+t+w+1]-p[e+t-1]-p[d+t+h+1]+p[d+t-1]
                assert wider-z >= 2*s-u
                centers += 1
        count += 1
    return count, comparisons, centers


def periodic_rows(a, length):
    # §§66–68: reconstruct matches from complete window sums first.
    pref = list(accumulate(a, initial=0))
    n = len(a)
    words = {}
    for h in range(1, 13):
        for d in range(n-h-length+1):
            vals = [pref[d+h+t]-pref[d+t] for t in range(length+1)]
            word = tuple(y-x for x, y in zip(vals, vals[1:]))
            assert word == tuple(a[d+h+t]-a[d+t] for t in range(length))
            words[d, h] = word
    periods = {}
    matches = twins = tiles = blocks = 0
    for (d, h), word in words.items():
        for p in range(1, 5):
            if word[p:] == word[:-p]:
                periods.setdefault((d, p), []).append(h)
        for w in range(max(1, h-4), h):
            valid = [e for e in range(d+h+1, n-w-length+1) if words[e, w] == word]
            matches += len(valid)
            for e, f in zip(valid, valid[1:]):
                if f-e <= 4:
                    assert h in periods[d, f-e]
                    twins += 1
    for (d, period), lengths in periods.items():
        for h, h2 in zip(lengths, lengths[1:]):
            k, x = h2-h, d+h
            r = k*period
            delta = [a[x+k+t]-a[x+t] for t in range(length)]
            assert delta[:-period] == delta[period:]
            for t in range(length-2*r):
                assert a[x+t+2*r]-2*a[x+t+r]+a[x+t] == 0
                tiles += 1
            vals = [pref[x+(j+1)*r]-pref[x+j*r] for j in range(length//r-1)]
            assert len({y-z for z, y in zip(vals, vals[1:])}) <= 1
            blocks += len(vals) >= 3
    return matches, twins, tiles, blocks


def quotient_tests(a, r, size, legal):
    # §69: odd composite multipliers included, and overlapping starts kept.
    pref = list(accumulate(a, initial=0))
    all_windows = {v-u for u, v in combinations(pref, 2)}
    assert (len(all_windows) == len(a)*(len(a)+1)//2) == legal
    b = [pref[i+r]-pref[i] for i in range(len(a)-r+1)]
    assert sum(y-x for x, y in zip(b, b[r:])) <= max(a)*r*r
    records, owners = Counter(), {}
    progressions = collisions = composite = 0
    for x in range(len(a)-16*size*r+1):
        vals = b[x:x+(16*size-1)*r:r]
        gap = vals[1]-vals[0]
        if any(y-z != gap for z, y in zip(vals, vals[1:])):
            continue
        progressions += 1
        for q in range(size, 2*size):
            if gcd(q, 2*gap) != 1:
                continue
            j = next(j for j in range(2*size, 4*size) if not vals[j] % q)
            i = x+j*r
            key = b[i]//q
            records[i, q] += 1
            composite += any(q % v == 0 for v in range(2, q))
            for v in range(size, 2*size):
                if v % 2:
                    lo = i-(v//2)*r
                    assert pref[lo+v*r]-pref[lo] == v*b[i]
            if owners.setdefault(key, (i, q)) != (i, q):
                i0, q0 = owners[key]
                assert q0*b[i] == q*b[i0]
                collisions += 1
    assert max(records.values(), default=0) <= 2*size
    if legal:
        assert not collisions and sum(records.values()) <= 2*r*max(a)
    return progressions, sum(records.values()), composite, collisions


def folded_arcs(n, s, width, alpha):
    # §§71–74. Compress consecutive integer z that have the same prefix set.
    a = greedy_steps(n)
    pref = np.array(list(accumulate(a, initial=0)))
    x, t = n*s, 2*s
    grid = np.arange(-2*width*s, 2*width*s+1, dtype=np.int64)
    theta = alpha+grid/(2*x)
    dx = abs(grid[:, None]-grid[None, :])
    near = dx <= 4
    edges = sorted(set(pref) | set(pref-x))
    total = np.zeros(len(grid))
    bad = np.zeros(len(grid))
    counts = Counter()
    rows = []
    for lo, hi in zip(edges, edges[1:]):
        left, right = np.searchsorted(pref, [lo+1, lo+x+1])
        pts = pref[left:right]
        q = len(pts)
        if not q:
            continue
        assert q <= t
        g = abs(np.exp(2j*np.pi*np.outer(pts-pts[0], theta)).sum(axis=0)/t)**2
        weight = (hi-lo)*(t/x)**2
        total += weight*g
        if left in (0, len(a)) or a[min(left+t, len(a))-1]-a[left] > 2*t:
            bad += weight*(g-q/t**2)
            counts.update({v-u: hi-lo for u, v in combinations(pts, 2)})
            continue
        slope = a[left]
        assert np.max(abs(pts-pts[0]-np.arange(q)*slope)) <= 2*t*t
        bins = (x+slope-1)//slope
        cell = (grid*slope % (2*x))*bins//(2*x)
        same = cell[:, None] == cell[None, :]
        rem = dx*slope % (2*x)
        assert np.all(np.minimum(rem, 2*x-rem)[same] <= 2*n)
        cap = np.zeros(bins)
        np.maximum.at(cap, cell, g)
        rows.append((weight, g, cell, cap, same))
    diffs = [v-u for u, v in combinations(pref, 2) if v-u < x]
    assert len(set(diffs)) == len(diffs) and max(counts.values(), default=0) <= x
    waves = 2*np.cos(2*np.pi*np.outer(diffs, theta))
    c = np.einsum('i,ij->j', x-np.array(diffs), waves)/x**2
    assert np.max(abs(total-c-len(pref)/x)) < 1e-10
    bad_exact = np.einsum('i,ij->j', np.array([counts[h] for h in diffs]), waves)/x**2
    assert np.max(abs(bad-bad_exact)) < 1e-10
    good = sum(w*g for w, g, *_ in rows)
    far = np.zeros_like(dx, dtype=float)
    for w, g, cell, cap, same in rows:
        far += w*(same & ~near)
    # There are at most z/s+1 positive integer targets and 2n/z+1
    # slopes per target for z=dx/2; each slope has weight at most 4/n.
    z = dx[~near]/2
    assert np.all(far[~near] <= 4/n*(z/s+1)*(2*n/z+1)+1e-12)
    for f in (total, np.maximum(0, c), np.where(c > .01, c, 0.)):
        for w, g, cell, cap, same in rows:
            m = np.bincount(cell, weights=f*g, minlength=len(cap))
            u = np.bincount(cell, weights=f, minlength=len(cap))
            assert abs(m.sum()-f@g) < 1e-10
            assert (f@g)**2 <= cap.sum()*(m@u)+1e-10
        A = f@good
        bound = A*np.max(np.einsum('ij,j->i', near, f))+np.einsum('i,ij,j', f, far, f)
        assert A*A <= sum(r[0] for r in rows)*max(r[3].sum() for r in rows)*bound+1e-10
    assert np.all(np.maximum(c, 0)**2 <= 2*np.maximum(c, 0)*good+bad**2+1e-10)
    return len(rows), int(np.count_nonzero(far)), 3*len(rows)


def short_operators(n, s, k):
    # §75: direct shifted matrix vs the modulated product in Parseval.
    a = greedy_steps(n)
    x = n*s
    p = list(accumulate(a, initial=0))
    occupied = {v-u for u, v in combinations(p[:len(p)//2+1], 2)}
    prob = sum(1/y for y in a[:len(p)//2])
    b = np.array([float(h in occupied)-prob if x//4 <= h <= 3*x//4 else 0.
                  for h in range(x+1)])
    size = k*(2+(x+k)//k)
    u = np.fft.ifft(b, size)*size/x
    for ell in (-2*k, 0, x//2):
        col = np.arange(ell, ell+k)
        idx = np.arange(1-ell-k, x-ell+1)[:, None]+col
        matrix = np.where((idx >= 0) & (idx <= x), b[idx.clip(0, x)], 0.)
        v = np.exp(2j*np.pi*col**2/(k+3))/np.sqrt(k)
        freq = np.zeros(size, complex)
        freq[col % size] = v
        wave = np.fft.fft(freq)
        norm = np.linalg.norm(np.einsum('ij,j->i', matrix, v))**2
        assert abs(norm-x*x*np.mean(abs(u*wave)**2)) < 1e-8
        local = np.max((abs(u)**2).reshape(k, -1).sum(axis=1))*x/size
        assert norm <= x*local*(abs(wave)**2).reshape(k, -1).max(axis=1).sum()+1e-8
    return 3


def six_hits():
    # §§76–80. Real offsets represented exactly as rationals. Integers are
    # perturbed after rounding to test the allowed two-unit error.
    projections = identities = paths = 0
    for u, v, w in combinations(range(1, 42), 3):
        times = (v, w, u+v, u+w)
        a, b, c, d = [Fraction(u-j, j) for j in times]
        h = a/b
        assert a/c == 1-Fraction(u, v)**2
        assert (a/c-h*h*b/d)/(2*(h-1)) == a
        identities += 1
        for i in range(3):
            base = Fraction(17*v+13*i, 19)
            period = Fraction(1200+120*i+w, 11)
            def hit(j):
                return round(base+j*period)+(i+j) % 3-1
            x, y = hit(0), hit(u)
            if i:
                assert y-x > prev
            prev = y-x
            for j in times:
                z = hit(j)
                assert abs((u-j)*x+j*y-u*z) <= 4*j
                projections += 1
    for m in (4, 6, 8, 10):
        left, right = range(m), range(0, m*m, m)
        assert len({y-x for x, y in product(left, right)}) == m*m
        assert len({y+m*x for x, y in product(left, right)}) == 2*m-1
        edges = {(x, y) for x, y in product(left, right) if (x+y) % 3}
        for u, t in ((1, 4), (2, 7), (3, 9), (4, 11)):
            def proj(x, y):
                return (u-t)*x+t*y
            partial = {proj(x, y) for x, y in edges}
            reps = {}
            for x, y in product(left, right):
                reps.setdefault(proj(x, y), (x, y))
            used = set()
            for target, (x, y) in reps.items():
                for xx, yy in product(left, right):
                    if (x, yy) in edges and (xx, yy) in edges and (xx, y) in edges:
                        record = proj(x, yy), proj(xx, yy), proj(xx, y)
                        assert record[0]-record[1]+record[2] == target
                        assert record not in used
                        used.add(record)
                        paths += 1
            assert len(used) <= len(partial)**3
    return identities, projections, paths


def sumset_tests():
    def add(a, b):
        return {x+y for x, y in product(a, b)}
    def scale(a, k):
        return {k*x for x in a}
    checks = 0
    for size in range(2, 7):
        for a in combinations(range(7), size):
            subsets = [y for k in range(1, size+1) for y in combinations(a, k)]
            for r, s in ((1, 1), (2, -3), (-4, 1), (5, -2)):
                d = scale(a, -1) | scale(a, -r) | scale(a, -s)
                rate, y = min((Fraction(len(add(y, d)), len(y)), y) for y in subsets)
                yd = add(y, d)
                assert len(add(yd, d)) <= rate**2*len(y)
                assert len(add(a, scale(a, -r-s))) <= rate**3*len(y)
                checks += 1
    return checks


def exp_drift_tests(scale, t):
    # §64: high precision sample only. Check the two rounded windows directly.
    with localcontext() as ctx:
        ctx.prec = 65
        d = Decimal(scale)
        def prefix(i):
            return 10*d*d*((Decimal(i)/d).exp()-1)
        def window(b, r):
            return round(prefix(b+r))-round(prefix(b))
        pairs = samples = 0
        for s, ratio, b in product((t//1900, t//1600), (1021, 1028),
                                   (0, scale//100, scale//50)):
            r = s*ratio//1000
            root = d*(prefix(r)/prefix(s)).ln()
            j = ceil(root)+1
            assert b+j+s+4*t < scale//10
            real = prefix(b+j+s)-prefix(b+j)-prefix(b+r)+prefix(b)
            assert 10*r <= real <= 25*r
            gap = window(b+j, s)-window(b, r)
            for shift in (0, 1, t//2, t, 2*t, 4*t):
                k = window(b+j+shift, s)-window(b+shift, r)
                assert 0 < k < t//16
                assert abs(k-real*(Decimal(shift)/d).exp()) <= 2
                if shift >= t//2:
                    assert k-gap >= 10*r*Decimal(shift)/d-4
                samples += 1
            pairs += 1
        return pairs, samples


def convex_groups(a, x, height):
    n = max(a)
    assert min(a)*2 >= n
    s = list(accumulate(a, initial=0))
    assert len(set(v-u for u, v in combinations(s, 2))) == len(s)*(len(s)-1)//2
    grid = 6*s[-1]+1
    theta = np.arange(grid)/grid
    total = np.zeros(grid)
    squares = np.zeros(grid)
    deltas = 0
    tests = 0
    for start in range(0, len(s), height):
        points = s[start:start+height]
        h = len(points)
        gap = points[-1]-points[-2]-points[1]+points[0] if h > 1 else 0
        deltas += gap
        rank, value = Counter(), Counter()
        for triple in product(range(h), repeat=3):
            y = sum(points[j] for j in triple)
            rank[sum(triple), y] += 1
            value[y] += 1
        joint = sum(v*v for v in rank.values())
        ordinary = sum(v*v for v in value.values())
        assert n*ordinary <= (n+6*h*gap)*joint
        z = np.exp(2j*np.pi*np.outer(theta, points)).sum(axis=1)
        assert abs(np.mean(abs(z)**6)-ordinary) < 1e-7
        diffs = np.array([v-u for u, v in combinations(points, 2) if v-u < x])
        c = 2*(np.cos(2*np.pi*np.outer(theta, diffs))*(1-diffs/x)).sum(axis=1)/x
        assert np.mean((x*c+h)**3) <= ordinary+1e-7
        assert max(abs(c)) <= 2*height*ceil(2*x/n)/x+1e-9
        total += c
        squares += c*c
        tests += 1
    assert deltas <= n
    assert np.max(squares-2*height*ceil(2*x/n)/x*(total+2*len(s)/x)) < 1e-8
    assert abs(x*np.mean(total**2-squares)) < 1e-9
    return tests


def slope_witness(b, c, t, k, height):
    return next(((r, s) for s in range(1, t+1)
                 for r in range((s+3)//4, min(t, 4*s)+1)
                 if abs(r*b-s*c) <= k+(r+s)*height), None)


def slope_grid(n, a, x, k, height):
    # §§26–28, include all cuts except the isolated S_0 (its C is zero).
    t = ceil(2*x/n)
    assert n//2 <= min(a) and max(a) <= n and t <= height and 4*k <= n
    base = (n+1)//2
    groups = {}
    for step, point in zip(a, accumulate(a)):
        b = base+(step-base)//height*height
        groups.setdefault(b, []).append(point)
    rel = np.array([[slope_witness(b, c, t, k, height) is not None
                     for c in groups] for b in groups])
    assert np.array_equal(rel, rel.T)
    q = 4*x+1
    theta = np.arange(q)/q
    spectra = []
    for pts in groups.values():
        coeff = np.zeros(q)
        for l, h in combinations(pts, 2):
            if h-l < x:
                coeff[h-l] += (x-h+l)/x**2
                coeff[l-h] += (x-h+l)/x**2
        spectra.append(np.fft.fft(coeff).real)
    spectra = np.array(spectra)
    total = spectra.sum(axis=0)
    near = x*np.einsum('ij,ik,jk->k', rel, spectra, spectra)
    ds = np.array([len(pts)/x for pts in groups.values()])
    shifted = spectra+2*ds[:, None]
    major = x*np.einsum('ij,ik,jk->k', rel, shifted, shifted)
    assert np.min(major-abs(near)) > -1e-10
    constant = 4*x*np.einsum('ij,i,j->', rel, ds, ds)
    assert max(abs(np.fft.fft(major-near-constant)[:n//2]))/q < 1e-10
    far = x*total**2-near
    assert max(abs(np.fft.fft(far)[:k]))/q < 1e-10
    u = 2*rel.sum(axis=1).max()*height*t/x
    d = (len(a)+1)/x
    assert np.max(abs(near)-x*u*(total+2*d)) < 1e-10
    assert min(far) >= -x*(u*u/4+2*u*d)-1e-10
    kernel = abs(np.exp(2j*np.pi*np.outer(np.arange(k), theta)).mean(axis=0))**2
    for power in (1, 2, 3):
        if power*(k-1) < 2*x:
            # Use a smaller base for higher powers so the degree stays below k.
            size = (k-1)//power+1
            f = abs(np.exp(2j*np.pi*np.outer(np.arange(size), theta)).mean(axis=0))**(2*power)
            assert np.max(abs(np.fft.ifft(np.fft.fft(f)*np.fft.fft(far))))/q < 1e-10
    assert abs(np.mean(kernel*far)) < 1e-10
    return int(np.max(abs(far)) > 1e-8)


def slope_cover(t):
    # Large n, sparse actual steps. Only use the relevant length band here.
    n, height, z = 8*t**5, 2*t, t//16
    k = n//t**2
    bases = [n//2, 5*n//8, 3*n//4]
    assert all((b-n//2) % height == 0 for b in bases)
    a = [b+j for b in bases for j in range(t//4+4)]
    blocks = np.array(list(accumulate(a)), dtype=object).reshape(len(bases), -1)
    witnesses = {(b, c): slope_witness(b, c, t, k, height) for b, c in product(bases, repeat=2)}
    windows = [(b, j-i, pts[j]-pts[i]) for b, pts in zip(bases, blocks)
               for i, j in combinations(range(len(pts)), 2) if t//8 <= j-i <= t//4]
    assert t*((z+1)*k+4*t*height) < n//2
    tests = 0
    for (b, r, h), (c, s, w) in product(windows, repeat=2):
        if not witnesses[b, c] or abs(h-w) >= z*k:
            continue
        p, q = witnesses[b, c]
        assert r*q == s*p
        assert abs(h-w) <= gcd(r, s)*(k+2*t*height)+2*t*height
        tests += 1
    mult = Counter()
    sets = []
    for g in range(1, z+1):
        bins = {}
        for idx, (_, r, h) in enumerate(windows):
            if r % g == 0:
                bins.setdefault(4*h//(g*k), []).append(idx)
        pairs = {(i, j) for cell in bins.values() for i, j in product(cell, repeat=2)}
        assert len(pairs)*len(bins) >= sum(map(len, bins.values()))**2
        for i, j in pairs:
            b, r, h = windows[i]
            c, s, w = windows[j]
            assert witnesses[b, c] and 4*abs(h-w) < g*k
            assert abs((r//g)*b-(s//g)*c) <= k+((r+s)//g)*height
        mult.update(pairs)
        sets.append(pairs)
    moment = sum(len(u & v) for u, v in product(sets, repeat=2))
    assert moment == sum(v*v for v in mult.values())
    assert moment*len(mult) >= sum(map(len, sets))**2
    return tests, len(mult), sum(v > 1 for v in mult.values())


def overlap_squares(t, shift, seed):
    # §§41–43: units K*y and K*delta, so all lengths are integers. Include
    # containment, exact contact, a partial ramp and many repeated witnesses.
    n, k, height = 8*t**5, 8*t**3, 2*t**2
    bases = [n//2, n//2+k+2*height, n//2+k+3*height,
             5*n//8, 3*n//4, 3*n//4+k+4*height, 7*n//8]
    assert all((b-n//2) % height == 0 for b in bases)
    vals = {b: ((i+1)*(seed+3)+i*i) % 17-8 for i, b in enumerate(bases)}
    mu = {1: 1}
    for d in range(2, t+1):
        mu[d] = -sum(mu[l] for l in range(1, d) if d % l == 0)
        assert abs(mu[d]) <= 1
    # Independent sweep of the squared piecewise constant functions.
    total = old = new = rim = 0
    for l in mu:
        events = {}
        for b in bases:
            for r in range(l, t+1, l):
                for col, delta in enumerate((0, shift)):
                    radius = k//2+r*height+delta
                    for sign in (-1, 1):
                        events.setdefault(r*b+sign*radius, [0, 0])[col] -= sign*vals[b]
        a = z = prev = 0
        for y, (da, dz) in sorted(events.items()):
            length = y-prev
            total += mu[l]*(z*z-a*a)*length
            old += length*a*a
            new += length*z*z
            rim += length*(z-a)**2
            a, z, prev = a+da, z+dz, y
        assert a == z == 0
    assert total**2 <= 2*rim*(old+new)
    target = contacts = partial = ratios = repeats = 0
    for b, c in product(bases, repeat=2):
        primitive = []
        for r, s in product(range(1, t+1), repeat=2):
            gap = abs(r*b-s*c)-k-(r+s)*height
            if gap > 2*shift:
                continue
            if gcd(r, s) == 1:
                primitive.append(gap)
            else:
                repeats += 1
            # Actual internal steps vary within the bins. Verify that
            # different ratios never survive the chosen low frequency cut.
            for u in range(1, t//4+1):
                for v in range(1, t//4+1):
                    h = u*b+u*(u+1)//2
                    w = v*c+v*(v+1)//2
                    if abs(h-w) < t*k//16:
                        assert u*s == v*r
                        ratios += 1
        assert len(primitive) <= 1
        gap = primitive[0] if primitive else 2*shift
        assert (gap <= 0) == bool(slope_witness(b, c, t, k, height))
        contacts += gap == 0
        partial += 0 < gap < 2*shift
        target += vals[b]*vals[c]*(2*shift-max(0, gap))
    assert total == target and contacts and partial and ratios and repeats
    return contacts, partial, ratios, repeats


def box_comparison(t, k, height):
    # §46: evaluate all modulation factors on the two ends independently.
    w = k+2*t*height
    q = 8*w
    h = np.arange(q)
    c = np.fft.fft((h < q//2).astype(float))/q
    assert sum(abs(c)) <= 2+log(q)
    bases = [5000, 5000+k+2*height, 5001+k+2*height, 6000, 7500, 9000]
    indices = list(product(bases, range(1, t+1)))
    values = np.array([((17*i+3) % 23)-11 for i in range(len(bases))])
    b = np.array([i for i, r in indices])
    r = np.array([r for i, r in indices])
    x = b*r
    cell = x//w
    nearby = abs(cell[:, None]-cell[None, :]) <= 1
    exact = abs(x[:, None]-x[None, :]) <= k+(r[:, None]+r[None, :])*height
    assert not np.any(exact & ~nearby)
    answer = -np.ones_like(exact, dtype=complex)
    for sign in (-1, 1):
        left = (k+r*height+sign*x) % q
        right = (r*height-sign*x) % q
        f = np.exp(2j*np.pi*((left[:, None]*h) % q)/q)
        g = np.exp(2j*np.pi*((right[:, None]*h) % q)/q)
        answer += np.einsum('ih,jh->ij', f*c, g)
    assert np.max(abs(nearby*answer-exact)) < 1e-10
    primitive = np.gcd(r[:, None], r[None, :]) == 1
    counts = (exact & primitive).reshape(len(bases), t, len(bases), t).sum(axis=(1, 3))
    assert np.max(counts) == 1
    direct = np.array([[slope_witness(i, j, t, k, height) is not None
                        for j in bases] for i in bases])
    assert np.array_equal(direct, counts)
    z = np.repeat(values, t)
    assert abs(np.sum(answer*nearby*primitive*z[:, None]*z) -
               np.sum(direct*values[:, None]*values)) < 1e-8
    return int(nearby.sum()), int((exact & primitive).sum())


def block_sampling(a, size, width):
    # §44: compute the maximum interval separately for every length, then
    # recover the sums as Fourier coefficients in the rank variable.
    p = np.array(list(accumulate(a, initial=0)))
    groups = [np.arange(j, min(j+width, len(p))) for j in range(0, len(p), width)
              if min(width, len(p)-j) > size]
    q = 4*width+1
    theta = np.arange(97)/97
    beta = np.arange(q)/q
    phases = np.exp(2j*np.pi*theta[:, None]*p)
    losses = np.zeros_like(theta)
    pairs = 0
    for group in groups:
        blocks = [group[i:i+size] for i in range(0, len(group), size)]
        z = [np.einsum('ji,ik->jk', phases[:, b], np.exp(2j*np.pi*b[:, None]*beta))
             for b in blocks]
        for i, left in enumerate(z):
            for j, right in enumerate(z[i:i+3], i):
                coeff = np.fft.fft(left.conj()*right, axis=1)/q
                direct = np.zeros_like(coeff)
                for a0, b0 in product(blocks[i], blocks[j]):
                    direct[:, (b0-a0) % q] += phases[:, b0]*phases[:, a0].conj()
                assert np.max(abs(direct-coeff)) < 1e-9
                losses += np.sum(abs(coeff[:, size:2*size])**2, axis=1)
                assert np.all(np.sum(abs(coeff)**2, axis=1) <=
                              size*np.max(abs(left)**2, axis=1)+1e-8)
                pairs += 1
    d = np.zeros_like(theta)
    modulated = np.zeros_like(theta)
    for u in range(size, 2*size):
        sums = np.array([np.sum(phases[:, g[u:]]*phases[:, g[:-u]].conj(), axis=1)
                         for g in groups])
        d += np.max([abs(sums[i:j].sum(axis=0))**2
                     for i, j in combinations(range(len(groups)+1), 2)], axis=0)
        tau = sum(u % l == 0 for l in range(1, u+1))
        mass = 0
        for r in range(4, 8):
            weight = gcd(r, u)/(8*tau)
            mass += weight
            twisted = sums*np.exp(2j*np.pi*r*np.arange(len(groups))[:, None]/17)
            modulated += weight*np.max([abs(twisted[i:j].sum(axis=0))**2
                                        for i, j in combinations(range(len(groups)+1), 2)], axis=0)
        assert mass <= 1+1e-12
    assert np.all(d <= pairs*losses+1e-7)
    assert np.all(modulated <= pairs*losses+1e-7)
    classes = [d[theta*size**2 // 1 == c] for c in range(size**2)]
    assert sum(d**4) <= sum(max(col, default=0)**3*sum(col) for col in classes)*(1+1e-11)
    weights = (1+np.arange(len(d)) % 11).astype(float)
    weights /= weights.sum()
    assert sum(weights*d)**4 <= weights.max()*sum(d**4)*(1+1e-11)
    return pairs, len(d)


def slope_boundary(t):
    n, q, height = 4*t**6, 3*t**6, 2*t*t
    a = [b+j for b in (q, q+q//t+t*t) for j in range(t+1)]
    p = list(accumulate(a, initial=0))
    assert n//2 <= min(a) and max(a) <= n and sorted(set(a)) == a
    assert len({v-u for u, v in combinations(p, 2)}) == len(p)*(len(p)-1)//2
    assert q % height == (q//t) % height == 0
    assert (t+1)*q == t*(q+q//t)
    h, w = p[t+1]-p[1], p[2*t+1]-p[t+2]
    assert max(h, w) < n*t and t*t != (t-1)*(t+1)
    assert h-w == 3*t**5-(t-1)*t*t+t
    assert 2*t*t**4 < h-w < 4*t*t**4


def prime_budget():
    # Integer moments with a common denominator for the prime reciprocals.
    from fractions import Fraction
    primes = [2, 3, 5, 7, 11, 13, 17, 19]
    tests = 0
    for n in (19, 29, 64, 125, 512):
        for mask in range(1 << len(primes)):
            ps = [p for i, p in enumerate(primes) if mask & (1 << i)]
            mean = sum((Fraction(1, p) for p in ps), Fraction(0))
            v = [sum(j % p == 0 for p in ps) for j in range(1, n+1)]
            assert sum(v) >= n*mean-19
            second = sum(x*x for x in v)
            assert second <= n*(mean+mean**2)
            assert second-2*mean*sum(v)+n*mean**2 <= n*mean+38*mean
            tests += 1
    return tests


def legal_band(t):
    # Two short blocks offset from the exact slope ratio 3:2. Check both
    # the whole prefix difference set and the signed low-frequency budgets.
    n, height, z = 8*t**5, 2*t, t//16
    x, k = n*t//2, n//t**2
    bases = (n//2, 3*n//4)
    count = t//4+1
    a = [b+i*(k//4)+j for i, b in enumerate(bases) for j in range(count)]
    # Use the actual bin containing each short run.
    s = list(accumulate(a, initial=0))
    assert len({v-u for u, v in combinations(s, 2)}) == len(a)*(len(a)+1)//2
    windows = []
    for i in range(1, len(s)):
        for j in range(i+1, len(s)):
            b = a[i-1]//height*height
            if a[j-1] >= b+height or s[j]-s[i] >= x:
                continue
            windows.append((b, j-i, s[j]-s[i]))
    groups = set(b for b, _, _ in windows)
    rel = {(b, c): slope_witness(b, c, t, k, height) for b, c in product(groups, repeat=2)}
    bands, exceptional = Counter(), Counter()
    from fractions import Fraction
    def f(r):
        weight = Fraction(1)
        for p in (2, 3, 5, 7):
            while r % p == 0:
                r //= p
                weight *= Fraction(9, 11)
        return weight
    weights = {r: f(r) for r in range(1, count+1)}
    plus, minus = Counter(), Counter()
    for (b, r, h), (c, u, w) in product(windows, repeat=2):
        if abs(h-w) >= z*k or not rel[b, c]:
            continue
        assert abs(h-w) <= gcd(r, u)*(k+2*t*height)+2*t*height
        g = gcd(r, u)
        multiplier = weights[r]*weights[u]
        assert multiplier == weights[g]**2*weights[r//g]*weights[u//g]
        for shift in (h-w, w-h):
            weight = (x-h)*(x-w)
            bands[shift] += weight
            plus[shift] += weight*multiplier
            minus[shift] += weight/multiplier
            if sum(r % p == 0 for p in (2, 3, 5, 7)) >= 2:
                exceptional[shift] += weight
    cap = 2*x*x*sum(sum(r % p == 0 for p in (2, 3, 5, 7)) >= 2 for _, r, _ in windows)
    assert max(bands.values()) <= x**3 and max(exceptional.values(), default=0) <= cap
    assert all(v*v <= plus[h]*minus[h] for h, v in bands.items())
    assert max(minus.values()) <= 2*x*x*sum(1/weights[r]**2 for _, r, _ in windows)
    assert sum(b*b for b in bands.values()) <= (cap*sum(bands.values()) +
                                                x**3*(sum(bands.values())-sum(exceptional.values())))
    outer = sum(abs(h) >= k for h in bands)
    assert outer > 0
    return len(bands), outer


def relaxed_colors(t, y):
    edges = [(r, s) for r, s in combinations(range(t//8, t//4+1), 2)
             if 4*y <= gcd(r, s) < 8*y]
    deg = Counter(r for e in edges for r in e)
    used = {r: set() for r in deg}
    colors = Counter()
    for r, s in edges:
        color = next(i for i in range(2*max(deg.values())) if i not in used[r] | used[s])
        used[r].add(color)
        used[s].add(color)
        colors[color] += 1
    assert max(colors) < t and all(len(used[r]) == deg[r] for r in deg)
    assert len(edges)**2 <= len(colors)*sum(v*v for v in colors.values())
    return len(edges)


def endpoint_hits(t, a, stride, v):
    # §35 needs only increasing steps. Use both common and mixed progressions.
    p = list(accumulate(a, initial=0))
    edges = list(combinations(range(t//8, t//4+1), 2))
    span, slots = 24*t, 24
    close, isolated, deltas = [], 0, set()
    for r, s in edges:
        step = t if stride == 0 else t+(r+s) % stride
        shifts = {span+(r*s % t)+i*step for i in range(slots)}
        shifts = {k for k in shifts if k < 2*span}
        deltas.update(h-k for k, h in combinations(sorted(shifts), 2) if h-k <= v*t)
        for i in range(len(p)-r):
            hits = [j for j in range(len(p)-s) if p[j+s]-p[j]-p[i+r]+p[i] in shifts]
            far = int(bool(hits))
            for j, l in zip(hits, hits[1:]):
                u = l-j
                delta = p[l+s]-p[l]-p[j+s]+p[j]
                assert delta == p[j+s+u]-p[j+s]-p[j+u]+p[j] >= u*s
                if delta > v*t:
                    far += 1
                else:
                    assert u <= 8*v and delta in deltas
                    close.append((j, u, delta, s, r, i))
            assert far <= 1+span/(v*t)
            isolated += far
    triples = {(j, u, d) for j, u, d, *_ in close}
    assert len(triples) == len({row[:4] for row in close})
    assert len(triples) <= len(a)*8*v*len(deltas)
    assert len(close) <= len(triples)*(t//8)*slots
    return len(close), isolated


def key_collisions(start):
    p = list(accumulate(range(start, start+16), initial=0))
    diffs = [v-u for u, v in combinations(p, 2)]
    keys = Counter()
    for s in range(2, 9):
        for r in range(1, 10):
            for i in range(len(p)-r):
                for j in range(len(p)-s):
                    for u in range(1, min(4, len(p)-s-j)):
                        k = p[j+s]-p[j]-p[i+r]+p[i]
                        l = p[j+u+s]-p[j+u]-p[i+r]+p[i]
                        keys[j, u, k, l] += 1
    return len(diffs)-len(set(diffs)), sum(keys.values()), len(keys), max(keys.values())


def mixed_rows(a, R, V, mode):
    # Exact (58), independently indexing a pair first by its row and then by
    # the two actual shifts. Use m in place of the weaker upper bound n.
    m = len(a)
    p = list(accumulate(a, initial=0))
    assert sorted(set(a)) == list(a)
    inverse = {p[j]-p[i]: (i, j-i) for i, j in combinations(range(m+1), 2)}
    assert len(inverse) == m*(m+1)//2
    edges = [(r, s) for s in range(R, min(2*R, m+1)) for r in range(1, m+1)
             if not mode or gcd(r, s) >= mode]
    width = R*V
    bins = {}
    for r, s in edges:
        for i in range(m+1-r):
            for j in range(m+1-s):
                k = p[j+s]-p[j]-p[i+r]+p[i]
                if mode and (k+r*s) % 5 == 0:
                    continue
                # Fractional position within bins, negative shifts and mixed colors.
                row = (r, s, i)
                bucket = bins.setdefault((2*k+1)//(2*width), {})
                bucket.setdefault(row, []).append((j, k, 1+(i+2*j+3*r+s) % 7))
    pairs = 0
    for rows in bins.values():
        shifts, keys = set(), {}
        n = diag = norm = weighted = 0
        for (r, s, i), hits in rows.items():
            n += len(hits)
            shifts.update(k for _, k, _ in hits)
            norm += len(hits)**2
            diag += sum(w*w for _, _, w in hits)
            weighted += sum(w for _, _, w in hits)**2
            for (j, k, w), (l, h, z) in combinations(hits, 2):
                u = l-j
                assert 0 < u <= V and k < h
                key = (j, u, k, h)
                assert key not in keys
                keys[key] = w*z
                choices = [b for b in range(R, min(2*R, m+1-l))
                           if p[l+b]-p[l]-p[j+b]+p[j] == h-k]
                assert choices == [s] and inverse[p[j+s]-p[j]-k] == (i, r)
        pairs += len(keys)
        assert weighted == diag+2*sum(keys.values())
        assert norm == n+2*len(keys) <= n+m*V*len(shifts)*(len(shifts)-1)
        assert n*n <= m*len(edges)*norm
        assert max(0, n-m*len(edges))**2 <= m*m*len(edges)*V*len(shifts)**2
    return len(bins), pairs


def paths(f, b):
    # Track actual ordered paths, including differing losses on permutations.
    n = len(f)
    r = np.linalg.norm(np.maximum(conv(f, f)-conv(b, f), 0))
    h = np.where(f < .65, f, 0.)
    p = q = h
    out = np.arange(n)
    g, cap = h, f
    changed = False
    for k in range(2, 6):
        cap = conv(cap, b)
        raw = conv(g, h)
        g = np.minimum(raw, cap)
        factor = np.divide(g, raw, out=np.zeros_like(g), where=raw>0)
        out = (out[:, None]+np.arange(n)) % n
        out = out.ravel()
        p = np.outer(p, h).ravel()
        q = np.outer(q, h).ravel()*factor[out]
        assert np.max(abs(np.bincount(out, weights=q)-g)) < 1e-9
        loss = np.linalg.norm(p-q)
        assert loss <= (k-1)*2**(k-2)*r+1e-9
        tuples = np.indices((n,)*k).reshape(k, -1)
        distinct = (np.diff(np.sort(tuples, axis=0), axis=0)>0).all(axis=0)
        assert np.linalg.norm(g)+1e-9 >= factorial(k)**.5*(np.linalg.norm(p[distinct])-loss)
        changed |= bool(np.any(abs(q.reshape((n,)*k)-q.reshape((n,)*k).T)>1e-8))
    return changed


if __name__ == '__main__':
    results = [check(a, x) for a in combinations(range(1, 13), 4)
               for x in (2, 5, 8, 11, 16, 24, 32)]
    good = [v for v in results if v is not None]
    print('legal scales', len(good), 'cross-zero ordered pairs (positive shift)', sum(good),
          'Fejer checks', 3*len(good))
    print('moment bounds', sum(moments(a, x) for a in combinations(range(1, 13), 4)
                               if len({sum(a[i:j]) for i, j in combinations(range(5), 2)}) == 10
                               for x in (8, 13, 24)))
    counts = [near(a, x, k, h) for a in combinations(range(12, 24), 6)
              for x in (36, 70, 115) for k in (2, 4, 5) for h in (1, 3, 6)]
    print('near tests (including nonunique)', len(counts), 'pairs', sum(counts))
    for q, points in [(2, [0, 1, 3]), (3, [0, 1, 3, 9]), (5, [0, 1, 3, 8, 12, 18]),
                      (7, [0, 1, 3, 13, 32, 36, 43, 52])]:
        singer(q, points)
    print('Singer periods checked: 7, 13, 31, 57')
    small = [a for a in combinations(range(5, 13), 4)
             if len({sum(a[i:j]) for i, j in combinations(range(5), 2)}) == 10]
    for a in small:
        for x in (11, 25, 40):
            projection(a, x)
            for k in (3, 8, 15):
                for r in (2, 3, 5):
                    residue_hist(a, x, k, r)
    print('residue histograms', len(small)*27, 'shifted projections', len(small)*9)
    rng = np.random.default_rng(357)
    trials = []
    for n in range(4, 8):
        for _ in range(12):
            f, b = rng.random((2, n))
            trials.append(paths(f/max(1, np.linalg.norm(f)/1.4), 2*b/sum(b)))
    print('residual budgets', len(small)*27, 'path tests', len(trials),
          'asymmetric weights', sum(trials))
    cuts = sum(exterior(a, x) for a in small for x in (11, 25, 40))
    print('orthogonal cuts', cuts, 'two-sided threshold tests', 6*cuts)
    grams = sum(prefix_gram(a, x, q) for a in small for x in (48, 96) for q in (2, 3, 4))
    grams += sum(prefix_gram(tuple(range(80, 92)), 1800, q) for q in (3, 4, 6))
    print('prefix Gram comparisons', grams)
    samples = [a for a in small if 2*min(a) >= max(a)] + [tuple(range(80, 92))]
    phase_tests = [phase_blocks(a, q, r) for a in samples[::5]+[tuple(range(90, 102)),
                   tuple(range(180, 204, 2))] for q in (2, 3, 4) for r in (1, 2, 3)]
    print('phase tests', len(phase_tests), 'shift matrices, band centers',
          tuple(map(sum, zip(*phase_tests))))
    triples = [extension_tests(greedy_steps(n), n, 4*n*q)
               for n in (64, 128, 256, 512) for q in (3, 4, 6, 8)]
    print('extension tests', len(triples), 'extensions, generators, far, equal length, deletions',
          tuple(map(sum, zip(*triples))))
    jump = (7, 8, 9, 11, 12, 13, 14)
    p = list(accumulate(jump, initial=0))
    assert len({y-x for x, y in combinations(p, 2)}) == 28
    assert [p[6+t]-p[4+t]-p[3+t]+p[t] for t in (0, 1)] == [1, -1]
    examples = [constant_examples(h) for h in (*range(2, 33), 47, 64, 96, 128)]
    print('constant examples', len(examples), 'windows, times', tuple(map(sum, zip(*examples))))
    tracks = [trajectory_tests(a, length, 8) for a in (jump, (7, 8, 9, 10, 11, 12, 14),
              greedy_steps(64), greedy_steps(128), greedy_steps(256), tuple(range(30, 61)))
              for length in (1, 4, 6)]
    print('trajectory tests', len(tracks), 'unequal lengths, skips, flat, curvature',
          tuple(map(sum, zip(*tracks))))
    slides = [slide_tests(a) for a in (greedy_steps(512), tuple(range(96, 160)),
              tuple(3000+3*i+i*i//12 for i in range(80)))]
    print('slide tests, identities, center growth', tuple(map(sum, zip(*slides))))
    drifts = [exp_drift_tests(10**k, 10**(k-3)) for k in (9, 11, 13)]
    print('exponential window pairs, sampled times', tuple(map(sum, zip(*drifts))))
    runs = [greedy_steps(512), greedy_steps(2048),
            tuple(100000+i+max(0, i-60) for i in range(144)),
            tuple(200000+2*i+i//3 for i in range(144))]
    periods = [periodic_rows(a, length) for a in runs for length in (12, 24, 36)]
    print('period tests, matches, twins, tiles, block runs', len(periods),
          tuple(map(sum, zip(*periods))))
    quotients = [quotient_tests(tuple(range(500000, 500480)), r, size, True)
                 for r in (1, 2, 3) for size in (3, 5, 8)]
    control = quotient_tests(tuple(range(480, 960)), 1, 8, False)
    assert control[-1] > 0
    print('odd quotients, runs, records, composite, collisions', len(quotients),
          tuple(map(sum, zip(*quotients))), 'nonunique control', control)
    arcs = [folded_arcs(n, s, width, alpha) for n in (128, 256, 512)
            for s in (4, 6) for width in (2, 4) for alpha in (0., 1/3, .173)]
    print('folded arcs, windows, far matches, cell bounds', len(arcs),
          tuple(map(sum, zip(*arcs))))
    print('short operator Parseval tests', sum(short_operators(n, s, k)
          for n in (128, 256, 512) for s in (3, 5) for k in (7, 16, 29)))
    print('six hits: ratios, projections, paths', six_hits(), 'sumset tests', sumset_tests())
    multi = [multi_arc_blocks(n, q) for n in (32, 64, 128) for q in (4, 7, 10)]
    print('multi-arc trace, directions, far pairs', tuple(map(sum, zip(*multi))))
    sparse = [sparse_shifts(n, q) for n in (32, 64, 128, 256) for q in (4, 7, 10, 16)]
    print('sample caps, irregular shifts, equally spaced sums', tuple(map(sum, zip(*sparse))),
          'orthogonal controls', sum(orthogonal_control(q) for q in (8, 16, 32, 64)))
    local = [local_phase_tests(n, q, r) for n in (32, 64) for q in (4, 6, 9)
             for r in (1, 3, 5)]
    print('autocorrelations, starts, projected kernels', tuple(map(sum, zip(*local))),
          'shifted series', shifted_series())
    adjacent = [adjacent_grams(n, q, m) for n in (32, 64, 128) for q in (3, 4, 5)
                for m in (2, 3, 4) if q*m <= len(greedy_steps(n))+1]
    print('adjacent starts, rectangles, Fejer integrals', tuple(map(sum, zip(*adjacent))),
          'folding', folding_examples())
    print('clipped cycles, constant lower bound', clipped_correlations(),
          'pulse errors', [artificial_pulses(q, sep) for sep in (False, True) for q in (4, 8)])
    folded = [folded_moments(r, x, Y) for r in (1, 2, 3, 5) for x in (256, 512)
              for Y in (8, 13, 19, x//r)]
    print('integer filters', integer_filters(), 'folded triples, residuals',
          tuple(map(sum, zip(*folded))), 'balanced sextuples',
          [signed_sixth(k) for k in (4, 8, 16, 32)])
    gaps = [gap_weights(n, q, r, m) for n in (96, 128, 256) for q in (4, 7)
            for r in (1, 2, 3) for m in (1, 2, 4) if n >= 16*r*m]
    regrouped = [regrouped_tests(n, l) for n in (32, 64, 96, 128) for l in (2, 3, 5)]
    print('gap bands, moments', tuple(map(sum, zip(*gaps))),
          'regroupings, singular tests, phase sums', tuple(map(sum, zip(*regrouped))),
          'diagonal control', diagonal_control())
    print('corner witness: unique windows, separation, row tests', distant_corners())
    reuse = [reuse_tests(n, width) for n in (64, 128, 256, 512) for width in (1, 3, 10)]
    print('inserted steps, differences', inserted_witness(), 'reuse groups, records, conflicts',
          tuple(map(sum, zip(*reuse))))
    print('shared roots: records, steps, unique sums, distance',
          [shared_witness(s, t) for s, t in ((2, 2), (3, 4))])
    outward = [outward_counts(n, L) for n in (32, 64, 128) for L in (5, 8)]
    print('outward tests, max side and outer multiplicities', sum(x[0] for x in outward),
          max(x[1] for x in outward), max(x[2] for x in outward))
    checks = [completion_tests(n, b) for n in (64, 128, 256, 512) for b in (2, 3)]
    print('completion matrices, anchors, records', tuple(map(sum, zip(*checks))))
    print('rank kernels, boundary cases, layer keys, nonzero rank shifts', rank_examples())
    nested = [nested_energy(n, L) for n in (32, 64, 128) for L in (5, 8)]
    print('nested records, occupied rectangles, adaptive zones', tuple(map(sum, zip(*nested))))
    print('two roots, layers, side matches', [side_matching(n, 8) for n in (32,64,128)])
    print('double root witness: records, steps, windows, distance', double_root_witness(10,(41,43),100))
    print('translated witness: roots, inputs, shifts, records, steps, windows, distance', translated_witness())
    print('signed records, keys, disjoint witnesses', [signed_layers(n,8) for n in (32,64,128)])
    print('difference keys and joint energies', [difference_projection(n,8) for n in (32,64,128)])
    print('relaxed ratios, labels, edges, different lengths at one sum', relaxed_graph())
    print('center records, maximal multiplicity, neighbor tests, hits', [center_tables(n,8) for n in (32,64,128)])
    print('angle counts, groups, pairs, equal shifts, max size', angle_tables())
    print('matching bands, disjoint triangles, triangles, asymmetric bands',ordered_recombination())
    print('opposite shifts, bands, positive, negative, separated, weighted',
          [opposite_shifts(n,q) for n,q in ((256,6),(2048,31),(4096,35))])
    print('opposite shift witness',opposite_witness())
    print('tilted witness, kernel lifts',tilted_witness(),kernel_lifts())
    print('translated grids, distant, diagonal', [translated_grids(n,q) for n,q in
          ((128,6),(512,9),(2048,16))])
    print('dual shifts', [transfer_check(n,q) for n,q in ((32,3),(64,4),(128,5))])
    print('endpoint smoothing', [endpoint_smoothing(n,12*n,Y) for n in (32,64,128)
          for Y in (n+1,2*n-1)])
    print('slope law, atoms, width tests, duplicate sums',slope_law())
    print('motion: pairs, inversions, centers', [motion_checks(n,q) for n,q in
          ((64,5),(128,8),(256,11))])
    print('log multipliers, equal-value splits',sum(shifted_multipliers(q) for q in (12,33,96)),
          [value_pieces(n) for n in (128,256,512)])
    print('grouped phases, sampling harmonics',sum(block_phases(q) for q in (13,32,63)),
          sampled_harmonics())
    print('common frequency: Parseval, lags, shifts',
          [common_frequency(n,q) for n,q in ((64,5),(128,7),(256,9))])
    print('switching phases (nonunique)',[switching_phases(q) for q in (16,64,256)])
    shifts = [translated_rows(n, L, 8) for n in (32,64,128,256) for L in (4,8,12)]
    print('rows, tags, repeated shifts, comparisons', tuple(map(sum, zip(*shifts))),
          'affine collision', packet_control())
    print('convex group tests', sum(convex_groups(a, x, h) for a in samples
                                    for x in (2*max(a), 5*max(a)) for h in (2, 3, 4, 7)))
    a = [b+j for b in (512, 608, 768, 976) for j in range(6)]
    grids = [slope_grid(1024, a, x, k, h) for x in (1024, 1536, 2048, 3072)
             for k in (3, 13, 37) for h in (6, 8)]
    assert sum(grids) > 0
    print('slope grids', len(grids), 'nonzero far sums', sum(grids))
    covers = [slope_cover(t) for t in (32, 48, 64, 96, 128)]
    print('slope ratios, covered pairs, repeated pairs', tuple(map(sum, zip(*covers))))
    for t in range(6, 66, 2):
        slope_boundary(t)
    print('legal determinant boundary cases', 30)
    print('prime subset moments', prime_budget(), 'legal shift coefficients (all, outer)',
          tuple(map(sum, zip(*(legal_band(t) for t in (32, 48, 64, 96))))))
    print('colored edges', sum(relaxed_colors(t, y) for t in (512, 1024, 2048)
                               for y in (2, 4, 8)))
    tests = [endpoint_hits(t, [720+gap*j for j in range(96)], stride, v)
             for t in (32, 48, 64) for gap in (1, 2, 4, 5) for stride in (0, 5)
             for v in (1, 2, 4)]
    print('endpoint tests', len(tests), 'close, isolated', tuple(map(sum, zip(*tests))))
    controls = [key_collisions(start) for start in (180, 30)]
    assert controls == [(0, 22680, 22680, 1), (6, 22680, 21630, 2)]
    print('key controls (duplicate differences, pairs, keys, max multiplicity)', controls)
    columns = [mixed_rows(seq, r, v, mode)
               for seq in small + [tuple(range(180, 196)), tuple(range(300, 317, 2))]
               for r in (1, 2, 4) for v in (1, 3, 12, 48) for mode in (0, 1, 2)]
    print('mixed row tests', len(columns), 'bins, weighted pairs', tuple(map(sum, zip(*columns))))
    sweeps = [overlap_squares(t, t**2*j, seed) for t in (16, 24, 32, 48)
              for j in (2, 4, 8) for seed in range(5)]
    print('interval sweeps', len(sweeps), 'contact, ramp, ratios, repeats',
          tuple(map(sum, zip(*sweeps))))
    blocks = [block_sampling(seq, size, width)
              for seq in [tuple(range(2000, 2064)), tuple(3000+3*i+i*i//11 for i in range(64))]
              for size in (1, 2, 3, 4, 6, 8) for width in (10, 15, 22)]
    print('block sampling', len(blocks), 'block pairs, centers', tuple(map(sum, zip(*blocks))))
    boxes = [box_comparison(t, k, height) for t in (4, 6, 8, 10)
             for k in (3, 8, 17) for height in (1, 3)]
    print('modulated boxes', len(boxes), 'nearby, primitive', tuple(map(sum, zip(*boxes))))
