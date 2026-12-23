#!/usr/bin/env python3
# Fable referee-4 independent exact verifier for typed Bachoc-Vallentin 3-point pair-cap certificates (format paircap-bv3t-v1).
# Written from the derivation, not from exact_bv3t*.py / bv3_indep.py. Python ints and Fractions only (numpy is used only as a container
# for Python ints). No grids, no floats in any decision, no Sturm: every sign condition is closed by exact Bernstein subdivision.
#
# Claim checked: no kissing configuration in R^5 (unit vectors, pairwise inner products <= 1/2) has N = 2k + m points and >= k antipodal pairs.
# Setting: P = the 2k points of k chosen pairs (P = -P), U = the other m points (U may contain more antipodal pairs).
# Positivity used (all exact facts):
#   (a) for every pole e and j = 0..d the matrix  sum_{y,z in X} E_{type(y),type(z)} (x) Y_j(e.y, e.z, y.z)  is PSD   (Bachoc-Vallentin),
#       Y_j(u,v,t)_{il} = u^i v^l ((1-u^2)(1-v^2))^{j/2} P4_j((t-uv)/sqrt((1-u^2)(1-v^2))),  P4_j = Gegenbauer for S^3 (= U_j/(j+1));
#       summed over poles of type a and paired with F_{a,j} PSD of size 2(d-j+1);
#   (b) for even j >= 2 the 2x2 matrix [sum_{y in A, z in B} P5_j(y.z)] is PSD (paired with E_j PSD); for odd j its UU entry is >= 0 (c_j >= 0);
#   (c) equalities with free-sign multipliers: sum over (y,z) of F0_{type,type} = nu' F0 nu; sum over (e,y,z) of (G_a)_{type,type} = n_a nu' G_a nu.
# Sorting all ordered pairs / triples by coincidence pattern gives
#   0 <= D + sum_{unordered pairs} H_{types}(s) + sum_{unordered triples} Phi_{types}(s12,s13,s23).
# If H < 0 on all admissible pair values except the k chosen pairs (PP at -1), Phi < 0 on all admissible triples, and D + k H_PP(-1) < 0: contradiction.
# usage: ref4_verify.py CERT.json [--m M] [--tamper psd|gshift|f0] [--only CLASS]
import sys, json, itertools, time
from fractions import Fraction as Fr
from math import comb, lcm
import numpy as np
t00 = time.time()
cert = json.load(open(sys.argv[1])); arg = lambda f, dflt=None: sys.argv[sys.argv.index(f) + 1] if f in sys.argv else dflt
k, m, d = int(cert['k']), int(arg('--m', cert['m'])), int(cert['d']); TAM = arg('--tamper'); ONLY = arg('--only')
nP, nU = 2 * k, m; N = nP + nU; n_of = {'P': nP, 'U': nU}; TI = {'P': 0, 'U': 1}
M = lambda A: [[Fr(x) for x in r] for r in A]
F = {key: M(v) for key, v in cert['F'].items()}; G = {a: M(cert['G'][a]) for a in 'PU'}; F0 = M(cert['F0'])
E = {int(j): M(v) for j, v in cert['E'].items()}; cj = {int(j): Fr(v) for j, v in cert['c'].items()}
LAM = {key: [Fr(x) for x in v] for key, v in cert.get('L', {}).items()}     # marginal multipliers lam_abc(u), monomial coefficients, key = pole type, y type, z type
if TAM == 'noL': LAM = {}
if TAM == 'Lsign': LAM = {key: [-x for x in v] for key, v in LAM.items()}
if TAM == 'Lswap': LAM = {key[0] + key[2] + key[1]: v for key, v in LAM.items()}
if TAM == 'psd': F['U3'][0][0] = -F['U3'][0][0] - 1
if TAM == 'gshift':
    for i in range(2):
        for j in range(2): G['U'][i][j] += Fr(1, 1000)          # raises every Phi with a U pole; count gets MORE negative: only the sign checks can catch it
if TAM == 'gshift2':
    for i in range(2):
        for j in range(2): G['U'][i][j] += Fr(1, 50)
if TAM == 'f0up': F0[0][0] += Fr(1, 10)
if TAM == 'f0big': F0[0][0] -= Fr(5)
if TAM == 'f0': F0[0][0] -= Fr(1, 50)                             # count goes up by nP^2/50
print('ref4_verify', sys.argv[1], 'k', k, 'm', m, 'N', N, 'd', d, 'tamper', TAM, flush=True)
# ---------- 1. structure + exact PSD ----------
def psd_strict(A):   # positive definite via fraction Gaussian elimination (all pivots > 0)
    A = [r[:] for r in A]; n = len(A)
    for p in range(n):
        if A[p][p] <= 0: return False
        for i in range(p + 1, n):
            f = A[i][p] / A[p][p]
            if f:
                for j in range(p, n): A[i][j] -= f * A[p][j]
    return True
def symmetric(A, n): return len(A) == n and all(len(r) == n for r in A) and all(A[i][j] == A[j][i] for i in range(n) for j in range(n))
ok_struct = set(F) == {a + str(j) for a in 'PU' for j in range(d + 1)} and set(E) == set(range(2, d + 1, 2)) and set(cj) <= set(range(1, d + 1, 2))
ok_struct = ok_struct and all(symmetric(F[a + str(j)], 2 * (d - j + 1)) for a in 'PU' for j in range(d + 1)) and all(symmetric(E[j], 2) for j in E)
ok_struct = ok_struct and set(LAM) <= {a + b + c for a in 'PU' for b in 'PU' for c in 'PU'} and cert.get('format') in ('paircap-bv3t-v1', 'paircap-bv3t-m1')
ok_struct = ok_struct and symmetric(F0, 2) and symmetric(G['P'], 2) and symmetric(G['U'], 2)
ok_psd = ok_struct and all(psd_strict(A) for A in F.values()) and all(psd_strict(A) for A in E.values()) and all(x >= 0 for x in cj.values())
print('[1] structure %s; F, E positive definite (exact pivots), c >= 0: %s' % (ok_struct, ok_psd), flush=True)
# ---------- 2. polynomials ----------
def padd(A, B, c=1):
    for e, v in B.items():
        w = A.get(e, 0) + c * v
        if w: A[e] = w
        else: A.pop(e, None)
    return A
def pmul(A, B):
    out = {}
    for ea, va in A.items():
        for eb, vb in B.items():
            e = tuple(x + y for x, y in zip(ea, eb)); out[e] = out.get(e, 0) + va * vb
    return {e: v for e, v in out.items() if v}
def ppow(A, n, nv):
    out = {(0,) * nv: Fr(1)}
    for _ in range(n): out = pmul(out, A)
    return out
def cheb_u(j):       # coefficients of U_j(x)/(j+1)  (Gegenbauer lambda = 1, value 1 at x = 1)
    a, b = [Fr(1)], [Fr(0), Fr(2)]
    if j == 0: return a
    for n in range(1, j): a, b = b, [(2 * (b[i - 1] if i >= 1 else 0)) - (a[i] if i < len(a) else 0) for i in range(n + 2)]
    return [x / (j + 1) for x in b]
def geg32(j):        # Gegenbauer lambda = 3/2, normalised to 1 at x = 1:  (n+1) C_{n+1} = (2n+3) x C_n - (n+2) C_{n-1}
    a, b = [Fr(1)], [Fr(0), Fr(3)]
    if j == 0: return a
    for n in range(1, j): a, b = b, [((2 * n + 3) * (b[i - 1] if i >= 1 else 0) - (n + 2) * (a[i] if i < len(a) else 0)) / (n + 1) for i in range(n + 2)]
    s = sum(b); return [x / s for x in b]
assert sum(cheb_u(5)) == 1 and geg32(2) == [Fr(-1, 4), 0, Fr(5, 4)]      # P5_2 = (5x^2 - 1)/4
# H_j(u,v,t) = sum_e cf_e (t - uv)^e ((1-u^2)(1-v^2))^((j-e)/2)
TUV = {(0, 0, 1): Fr(1), (1, 1, 0): Fr(-1)}; W = pmul({(0, 0, 0): Fr(1), (2, 0, 0): Fr(-1)}, {(0, 0, 0): Fr(1), (0, 2, 0): Fr(-1)})
Hpoly = []
for j in range(d + 1):
    cf = cheb_u(j); h = {}
    for e, c_ in enumerate(cf):
        if c_ == 0: continue
        assert (j - e) % 2 == 0
        padd(h, pmul(ppow(TUV, e, 3), ppow(W, (j - e) // 2, 3)), c_)
    Hpoly.append(h)
Kc = {}
def K(a, b, c):      # polynomial in (u, v, t): pole type a, y type b, z type c
    if (a, b, c) in Kc: return Kc[(a, b, c)]
    ib, ic = TI[b], TI[c]; out = {}
    if G[a][ib][ic]: out[(0, 0, 0)] = G[a][ib][ic]
    # marginal identity (referee-4 derivation): sum_{e in a, y in b, z in c} lam_abc(e.y) = n_c sum_{e in a, y in b} lam_abc(e.y), all points, coincidences included.
    # Left side: lam_abc(u) is one more term of the pole kernel, so every coincidence pattern of K below carries it automatically.
    # Right side: a sum over ordered (e, y): e != y goes to Hord(a, b) as -n_c lam_abc(s); e = y (needs a = b) goes to D as -n_a n_c lam_aac(1).
    padd(out, {(i, 0, 0): x for i, x in enumerate(LAM.get(a + b + c, [])) if x})
    for j in range(d + 1):
        nj = d - j + 1; A = F[a + str(j)]; q = {(i, l, 0): A[ib * nj + i][ic * nj + l] for i in range(nj) for l in range(nj) if A[ib * nj + i][ic * nj + l]}
        padd(out, pmul(q, Hpoly[j]))
    Kc[(a, b, c)] = out; return out
def f2(a, b):        # univariate dict {(e,): coeff}
    ia, ib = TI[a], TI[b]; out = {(0,): F0[ia][ib]} if F0[ia][ib] else {}
    for j, A in E.items(): padd(out, {(e,): c_ for e, c_ in enumerate(geg32(j)) if c_}, A[ia][ib])
    if a == b == 'U':
        for j, c_ in cj.items(): padd(out, {(e,): x for e, x in enumerate(geg32(j)) if x}, c_)
    return out
def sub1(Kp, pat):   # pat: for each of (u,v,t) either 's' or 1  -> univariate
    out = {}
    for e, v in Kp.items():
        deg = sum(x for x, p in zip(e, pat) if p == 's'); out[(deg,)] = out.get((deg,), 0) + v
    return {e: v for e, v in out.items() if v}
def Hord(a, b):      # ordered pair x of type a, y of type b, x != y, s = x.y : all coincidence patterns that involve exactly these two points
    out = dict(f2(a, b))
    padd(out, sub1(K(a, b, b), ('s', 's', 1)))      # e = x, y' = z' = y
    padd(out, sub1(K(a, a, b), (1, 's', 's')))      # e = x, y' = x, z' = y
    padd(out, sub1(K(a, b, a), ('s', 1, 's')))      # e = x, y' = y, z' = x
    for c in 'PU': padd(out, {(i,): x for i, x in enumerate(LAM.get(a + b + c, [])) if x}, -n_of[c])      # right side of the marginal identity, e = x, y' = y
    return out
def Hun(a, b): out = dict(Hord(a, b)); padd(out, Hord(b, a)); return out
VAR = {(0, 1): 0, (1, 0): 0, (0, 2): 1, (2, 0): 1, (1, 2): 2, (2, 1): 2}
def Phi(T):          # T = types of points 1,2,3; variables (s12, s13, s23)
    out = {}
    for e, y, z in itertools.permutations(range(3)):
        iu, iv, it = VAR[(e, y)], VAR[(e, z)], VAR[(y, z)]
        for ex, v in K(T[e], T[y], T[z]).items():
            g = [0, 0, 0]; g[iu] += ex[0]; g[iv] += ex[1]; g[it] += ex[2]; g = tuple(g); out[g] = out.get(g, 0) + v
    return {e_: v for e_, v in out.items() if v}
def ev1(p, x): return sum(v * Fr(x) ** e[0] for e, v in p.items())
def evK(Kp, u, v, t): return sum(c_ * Fr(u) ** e[0] * Fr(v) ** e[1] * Fr(t) ** e[2] for e, c_ in Kp.items())
# ---------- 3. count ----------
nu = [nP, nU]
D = sum(n_of[a] * (ev1(f2(a, a), 1) + evK(K(a, a, a), 1, 1, 1)) for a in 'PU')
D -= sum(nu[i] * nu[j] * F0[i][j] for i in range(2) for j in range(2))
D -= sum(n_of[a] * sum(nu[i] * nu[j] * G[a][i][j] for i in range(2) for j in range(2)) for a in 'PU')
D -= sum(n_of[a] * n_of[c] * sum(LAM.get(a + a + c, [])) for a in 'PU' for c in 'PU')      # marginal identity, right side, e = y: lam_aac(1)
HPPm1 = ev1(Hun('P', 'P'), -1); count = D + k * HPPm1; ok_count = count < 0
print('[2] D = %.6f  H_PP(-1) = %.6f  count D + k H_PP(-1) = %.10f  < 0: %s   (polys built %.0fs)' % (float(D), float(HPPm1), float(count), ok_count, time.time() - t00), flush=True)
# ---------- 4. exact Bernstein subdivision ----------
def to_bern(p, box, nv):          # integer Bernstein tensor of p on the box (scaled by a positive integer)
    deg = [max([e[a] for e in p] + [0]) for a in range(nv)]; cur = dict(p)
    for a in range(nv):           # x_a = lo + w y
        lo, hi = box[a]; w = hi - lo; new = {}
        for e, v in cur.items():
            for r in range(e[a] + 1):
                g = list(e); g[a] = r; g = tuple(g); new[g] = new.get(g, 0) + v * comb(e[a], r) * lo ** (e[a] - r) * w ** r
        cur = new
    return cur, deg
def bern_tensor(cur, deg, nv):
    for a in range(nv):           # monomial -> Bernstein along axis a:  b_i = sum_{e <= i} C(i,e)/C(n,e) a_e
        n = deg[a]; new = {}
        for e, v in cur.items():
            for i in range(e[a], n + 1):
                g = list(e); g[a] = i; g = tuple(g); new[g] = new.get(g, 0) + v * Fr(comb(i, e[a]), comb(n, e[a]))
        cur = new
    L = 1
    for v in cur.values(): L = lcm(L, Fr(v).denominator)
    B = np.empty(tuple(x + 1 for x in deg), dtype=object); B[...] = 0
    for e, v in cur.items(): B[e] = int(v * L)
    return B, L
def elevate(p, deg, nv):          # nothing to do in monomial form; degree elevation happens in bern_tensor through 'deg'
    return p
def split(B, ax):                 # de Casteljau at the midpoint, integer: both halves are multiplied by 2^n
    c = np.moveaxis(B, ax, 0); n = c.shape[0] - 1; Lh = np.empty_like(c); Rh = np.empty_like(c)
    Lh[0] = c[0] * (1 << n); Rh[n] = c[n] * (1 << n); cur = c
    for r in range(1, n + 1):
        cur = cur[:-1] + cur[1:]; Lh[r] = cur[0] * (1 << (n - r)); Rh[n - r] = cur[-1] * (1 << (n - r))
    return np.moveaxis(Lh, 0, ax), np.moveaxis(Rh, 0, ax)
def corners(B): return [B[idx] for idx in itertools.product((0, -1), repeat=B.ndim)]
def cover(negp, box, detp=None, name='', maxnodes=2000000, maxdepth=90):
    """Prove negp > 0 on box (intersected with det >= 0 if detp is given). Returns (ok, stats)."""
    nv = len(box); cur, deg = to_bern(negp, box, nv)
    if detp is not None:
        dcur, ddeg = to_bern(detp, box, nv); deg = [max(a, b) for a, b in zip(deg, ddeg)]; Dm, Ld = bern_tensor(dcur, deg, nv)
    Q, Lq = bern_tensor(cur, deg, nv); scale0 = Fr(1, Lq); nsum = sum(deg)
    stack = [(Q, Dm if detp is not None else None, 0, [list(b) for b in box])]; st = {'nodes': 0, 'pos': 0, 'out': 0, 'det': 0, 'maxdepth': 0}; margin = None; fails = []
    while stack:
        q, dm, depth, bx = stack.pop(); st['nodes'] += 1; st['maxdepth'] = max(st['maxdepth'], depth)
        if st['nodes'] > maxnodes: fails.append(('node cap', bx, depth)); break
        fq = q.ravel().tolist(); mn = min(fq)
        sc = scale0 / (1 << (0))   # true value = int * scale0 / 2^(sum of n over the splits made); tracked in bx-independent way below
        if dm is not None:
            fd = dm.ravel().tolist()
            if max(fd) < 0: st['out'] += 1; continue                       # det < 0 on the whole box: no such triple exists
        if mn > 0:
            st['pos'] += 1; mg = Fr(mn) * scale0 / (1 << q_shift(depth, deg)); margin = mg if margin is None else min(margin, mg); continue
        if dm is not None:
            lo = Fr(0); hi = None; feas = True
            for a, b in zip(fq, fd):
                if b > 0:
                    if a <= 0: feas = False; break
                    r = Fr(a, b); hi = r if hi is None else min(hi, r)
                elif b < 0:
                    if a <= 0: lo = max(lo, Fr(-a, -b))
                elif a <= 0: feas = False; break
            if feas and (hi is None or lo < hi):
                lam = lo + 1 if hi is None else (lo + hi) / 2
                if lam >= 0:
                    num, den = lam.numerator, lam.denominator; vals = [a * den - num * b for a, b in zip(fq, fd)]   # (negp - lam det) * den, exact
                    if min(vals) > 0:
                        st['det'] += 1; mg = Fr(min(vals), den) * scale0 / (1 << q_shift(depth, deg)); margin = mg if margin is None else min(margin, mg); continue
            # genuine violation at a corner of the box?
            for a, b in zip(corners(q), corners(dm)):
                if b >= 0 and a <= 0: fails.append(('exact corner violation', bx, depth)); break
            else:
                if depth >= maxdepth: fails.append(('depth cap', bx, depth))
                else: push(stack, q, dm, depth, bx, nv)
            if fails and fails[-1][0] == 'exact corner violation' and len(fails) >= 3: break
            continue
        if any(a <= 0 for a in corners(q)): fails.append(('exact corner violation', bx, depth)); break
        if depth >= maxdepth: fails.append(('depth cap', bx, depth)); break
        push(stack, q, None, depth, bx, nv)
    return (not fails), st, margin, fails
def q_shift(depth, deg):          # total power of two accumulated after 'depth' splits with axis = depth % nv
    nv = len(deg); return sum(deg[i % nv] for i in range(depth))
def push(stack, q, dm, depth, bx, nv):
    ax = depth % nv; ql, qr = split(q, ax); dl, dr = split(dm, ax) if dm is not None else (None, None)
    mid = (Fr(bx[ax][0]) + Fr(bx[ax][1])) / 2; bl = [list(b) for b in bx]; br = [list(b) for b in bx]; bl[ax][1] = mid; br[ax][0] = mid
    stack.append((qr, dr, depth + 1, br)); stack.append((ql, dl, depth + 1, bl))
neg = lambda p: {e: -v for e, v in p.items()}
h = Fr(1, 2); Hb = (-h, h); Ob = (Fr(-1), h)
DET = {(0, 0, 0): Fr(1), (1, 1, 1): Fr(2), (2, 0, 0): Fr(-1), (0, 2, 0): Fr(-1), (0, 0, 2): Fr(-1)}
def fmt(res): ok, st, mg, fails = res; return '%s  %s  worst margin %s%s' % (ok, st, ('%.4e' % float(mg)) if mg is not None else None, ('  FAILS ' + str([(f[0], [[float(x) for x in b] for b in f[1]], f[2]) for f in fails[:3]])) if fails else '')
def job(spec):
    kind, nm = spec; t0 = time.time()
    if kind == 'pair':
        a, b = nm; res = cover(neg(Hun(a, b)), [Ob if nm == 'UU' else Hb])
    elif kind == 'slice':     # triples containing an antipodal pair: values (-1, w, -w), |w| <= 1/2
        T, pos = nm; p = Phi(T); out = {}
        for e, v in p.items():   # pos = index of the variable that is -1; the two others are w and -w
            others = [i for i in range(3) if i != pos]; sgn = (-1) ** e[pos] * (-1) ** e[others[1]]; g = (e[others[0]] + e[others[1]],); out[g] = out.get(g, 0) + sgn * v
        res = cover(neg({e: v for e, v in out.items() if v}), [Hb])
    else:
        box = {'PPP': [Hb, Hb, Hb], 'PPU': [Hb, Hb, Hb], 'PUU': [Hb, Hb, Ob], 'UUU': [Ob, Ob, Ob]}[nm]; res = cover(neg(Phi(nm)), box, DET)
    return kind, nm, res[0], fmt(res), time.time() - t0, (float(res[2]) if res[2] is not None else None)
if __name__ == '__main__':
    jobs = [('pair', 'PP'), ('pair', 'PU'), ('pair', 'UU'),
            ('slice', ('PPP', 0)), ('slice', ('PPU', 0)), ('slice', ('PUU', 2)), ('slice', ('UUU', 0)), ('slice', ('UUU', 1)), ('slice', ('UUU', 2)),
            ('triple', 'PPP'), ('triple', 'PPU'), ('triple', 'PUU'), ('triple', 'UUU')]
    if ONLY: jobs = [j for j in jobs if j[1] == ONLY or j[0] == ONLY]
    from multiprocessing import Pool
    allok = ok_psd and ok_count; worst = {}
    with Pool(4) as pool:
        for kind, nm, ok, txt, dt, mg in pool.imap_unordered(job, jobs[::-1]):
            print('[3] %-6s %-12s negative on its whole domain: %s  (%.0fs)' % (kind, nm, txt, dt), flush=True); allok = allok and ok
            if mg is not None: worst[kind] = min(worst.get(kind, 1e99), mg)
    print('worst margins by kind:', worst, flush=True)
    print('VERDICT', 'ACCEPT: no kissing configuration in R^5 with %d points has >= %d antipodal pairs' % (N, k) if allok else 'REJECT', '(psd %s, count %s) total %.0fs' % (ok_psd, ok_count, time.time() - t00), flush=True)
