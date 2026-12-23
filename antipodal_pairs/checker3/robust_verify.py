#!/usr/bin/env python3
# robust_verify.py -- exact verifier for typed Bachoc-Vallentin 3-point pair-cap certificates with NEAR-antipodal pairs
# (thread "Make the pair cap work for near-antipodal pairs", 12 Nov 2026). Built on Fable referee-4's ref4_verify.py
# (sections 1-2, structure/PSD and polynomial construction, are copied verbatim from it); domains, count and the
# Bernstein cover are new. Python ints and Fractions only in every decision; numpy is only an object container.
#
# Claim checked (window parameter c, rational, 1/2 < c <= 1; theta = arccos c):
#   no kissing configuration in R^5 (unit vectors, pairwise inner products <= 1/2) with N = 2k + m points contains
#   k pairwise disjoint pairs {x_i, x_i'} with x_i . x_i' <= -c.
#   (For theta < 30 deg disjointness is automatic: two points within theta of -x are within 2 theta < 60 deg of each other.)
# c = 1 is exactly the claim of paircap-bv3t-v1 (k antipodal pairs).
#
# Why the old identity still holds: the inequality
#   0 <= D + sum_{unordered pairs} H_types(s) + sum_{unordered triples} Phi_types(s12,s13,s23)
# uses only the PSD facts (a)-(c) of ref4_verify.py and the type counts nP = 2k, nU = m; it never uses P = -P.
# P = -P was used only to fix the DOMAINS. With near pairs the domains become (all exact facts):
#   partner pair  x.x'           in [-1, -c]                         (exactly k unordered pairs)
#   any other pair involving P   in [lP, 1/2],  lP <= cos(120deg + theta)
#       proof: angle(y,x) <= angle(y,-x') + angle(-x',x) <= 120deg + theta, since y.x' <= 1/2 and x.x' <= -c.
#       lP is a rational; the check  -lP - c/2 >= 0  and  (-lP - c/2)^2 >= (3/4)(1 - c^2)  is exact.
#   U-U pairs                    in [-1, 1/2]
#   triples: no partner pair inside: PPP [lP,1/2]^3, PPU [lP,1/2]^3, PUU [lP,1/2]^2 x [-1,1/2], UUU [-1,1/2]^3, all with det >= 0;
#            one partner pair inside (at most one, pairs are disjoint): PPP* and PPU* = [-1,-c] x [lP,1/2] x [lP,1/2], det >= 0
#            (s12 = the partner value; for PPP this uses that Phi_PPP is symmetric, which is CHECKED exactly below).
# Certificate passes if: F, E PD, c_j >= 0; H < 0 on the three pair ranges; Phi < 0 on all six triple domains;
#   and  H_PP(s) + D/k < 0  for all s in [-1, -c]   (so D + sum over the k partner pairs of H_PP < 0).
#
# F125 rule: the cover NEVER stops at the first failure: every undecided box is subdivided; boxes with an exact violation are
# refined to depth vdepth (budget vbudget nodes per class; once a class has a violation, all its boxes stop at vdepth and leftovers count as open) to find the WORST value. Reports: number of exact violations, the
# and the number of undecided boxes left at the depth/node cap. ACCEPT needs zero of both everywhere.
#
# usage: robust_verify.py CERT.json [--cwin C] [--lP L] [--m M] [--tamper psd|gshift2|f0|f0big] [--only NAME] [--procs 4]
#   C, L rationals like 999/1000. If the cert has fields 'cwin' / 'lP' they are used unless overridden. Default C = 1.
#   If L is not given it is derived: largest p/10^6 <= cos(120deg+theta), checked exactly.
import sys, json, itertools, time, math
from fractions import Fraction as Fr
from math import comb, lcm
import numpy as np
t00 = time.time()
cert = json.load(open(sys.argv[1])); arg = lambda f, dflt=None: sys.argv[sys.argv.index(f) + 1] if f in sys.argv else dflt
k, m, d = int(cert['k']), int(arg('--m', cert['m'])), int(cert['d']); TAM = arg('--tamper'); ONLY = arg('--only'); PROCS = int(arg('--procs', 4))
nP, nU = 2 * k, m; N = nP + nU; n_of = {'P': nP, 'U': nU}; TI = {'P': 0, 'U': 1}
CW = Fr(arg('--cwin', cert.get('cwin', '1')))
assert Fr(1, 2) < CW <= 1, 'window c must be in (1/2, 1]'
def lP_ok(L, c): a = -L - c / 2; return a >= 0 and a * a >= Fr(3, 4) * (1 - c * c)
if arg('--lP') or 'lP' in cert: LP = Fr(arg('--lP', cert.get('lP')))
else:
    th = math.acos(float(CW)); LP = Fr(-1, 2) if CW == 1 else Fr(math.floor(math.cos(2 * math.pi / 3 + th) * 10 ** 6), 10 ** 6)
    while not lP_ok(LP, CW): LP -= Fr(1, 10 ** 6)
assert lP_ok(LP, CW) and LP > -1, 'lP is not a valid lower bound for P inner products'
M = lambda A: [[Fr(x) for x in r] for r in A]
F = {key: M(v) for key, v in cert['F'].items()}; G = {a: M(cert['G'][a]) for a in 'PU'}; F0 = M(cert['F0'])
E = {int(j): M(v) for j, v in cert['E'].items()}; cj = {int(j): Fr(v) for j, v in cert['c'].items()}
if TAM == 'psd': F['U3'][0][0] = -F['U3'][0][0] - 1
if TAM == 'gshift2':
    for i in range(2):
        for j in range(2): G['U'][i][j] += Fr(1, 50)
if TAM == 'f0big': F0[0][0] -= Fr(5)
if TAM == 'f0': F0[0][0] -= Fr(1, 50)
print('robust_verify', sys.argv[1], 'k', k, 'm', m, 'N', N, 'd', d, 'window c', CW, '(%.8f, theta %.4f deg)' % (float(CW), math.degrees(math.acos(float(CW)))),
      'lP', LP, '(%.6f)' % float(LP), 'tamper', TAM, flush=True)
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
# ---------- 3. symmetry check used by the PPP* domain ----------
def perm_poly(p, perm): return {tuple(e[perm[i]] for i in range(3)): v for e, v in p.items()}
_PPP = Phi('PPP'); SYM_PPP = all(perm_poly(_PPP, pr) == _PPP for pr in itertools.permutations(range(3)))
_PPU = Phi('PPU'); SYM_PPU = perm_poly(_PPU, (0, 2, 1)) == _PPU    # info only (not used)
print('[3] Phi_PPP symmetric under all 6 permutations of (s12,s13,s23): %s   (Phi_PPU s13<->s23: %s, not needed)' % (SYM_PPP, SYM_PPU), flush=True)
# ---------- 4. count ----------
nu = [nP, nU]
D = sum(n_of[a] * (ev1(f2(a, a), 1) + evK(K(a, a, a), 1, 1, 1)) for a in 'PU')
D -= sum(nu[i] * nu[j] * F0[i][j] for i in range(2) for j in range(2))
D -= sum(n_of[a] * sum(nu[i] * nu[j] * G[a][i][j] for i in range(2) for j in range(2)) for a in 'PU')
HPP = Hun('P', 'P'); HPPm1 = ev1(HPP, -1)
CNT = dict(HPP); padd(CNT, {(0,): D / k})        # H_PP(s) + D/k ; need < 0 on [-1, -c]
print('[4] D = %.6f  H_PP(-1) = %.6f  D + k H_PP(-1) = %.10f  D + k H_PP(-c) = %.10f   (polys %.0fs)' % (float(D), float(HPPm1), float(D + k * HPPm1), float(D + k * ev1(HPP, -CW)), time.time() - t00), flush=True)
# ---------- 5. exact Bernstein cover, F125-safe (never stops at the first failure) ----------
def to_bern(p, box, nv):
    deg = [max([e[a] for e in p] + [0]) for a in range(nv)]; cur = dict(p)
    for a in range(nv):
        lo, hi = box[a]; w = hi - lo; new = {}
        for e, v in cur.items():
            for r in range(e[a] + 1):
                g = list(e); g[a] = r; g = tuple(g); new[g] = new.get(g, 0) + v * comb(e[a], r) * lo ** (e[a] - r) * w ** r
        cur = new
    return cur, deg
def bern_tensor(cur, deg, nv):
    for a in range(nv):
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
def split(B, ax):   # de Casteljau at the midpoint; both halves multiplied by 2^n (n = degree on that axis)
    c = np.moveaxis(B, ax, 0); n = c.shape[0] - 1; Lh = np.empty_like(c); Rh = np.empty_like(c)
    Lh[0] = c[0] * (1 << n); Rh[n] = c[n] * (1 << n); cur = c
    for r in range(1, n + 1):
        cur = cur[:-1] + cur[1:]; Lh[r] = cur[0] * (1 << (n - r)); Rh[n - r] = cur[-1] * (1 << (n - r))
    return np.moveaxis(Lh, 0, ax), np.moveaxis(Rh, 0, ax)
def corner_list(B, bx):   # (coef, point) for the 2^nv corners: a corner Bernstein coefficient IS the value at that corner
    out = []
    for idx in itertools.product((0, -1), repeat=B.ndim):
        out.append((B[idx], tuple(bx[a][0] if i == 0 else bx[a][1] for a, i in enumerate(idx))))
    return out
def cover(negp, box, detp=None, maxnodes=400000, maxdepth=90, vdepth=24, vbudget=20000):
    """Prove negp > 0 on box (intersected with det >= 0 if detp given). Never stops at a failure.
    Returns dict: ok, stats, margin (exact lower bound on min negp over closed parts), viol (dict point -> exact Phi value >= 0), open (# undecided boxes)."""
    nv = len(box); box = [(Fr(a), Fr(b)) for a, b in box]; cur, deg = to_bern(negp, box, nv)
    if detp is not None:
        dcur, ddeg = to_bern(detp, box, nv); deg = [max(a, b) for a, b in zip(deg, ddeg)]; Dm, _ = bern_tensor(dcur, deg, nv)
    Q, Lq = bern_tensor(cur, deg, nv); scale0 = Fr(1, Lq)
    stack = [(Q, Dm if detp is not None else None, 0, 0, box)]
    st = {'nodes': 0, 'pos': 0, 'out': 0, 'det': 0, 'maxdepth': 0}; margin = None; viol = {}; nopen = 0; openbox = []
    while stack:
        q, dm, depth, sh, bx = stack.pop(); st['nodes'] += 1; st['maxdepth'] = max(st['maxdepth'], depth)
        if st['nodes'] > maxnodes: nopen += 1 + len(stack); openbox.append(bx); break
        fq = q.ravel().tolist(); mn = min(fq); fd = dm.ravel().tolist() if dm is not None else None
        if fd is not None and max(fd) < 0: st['out'] += 1; continue
        if mn > 0:
            st['pos'] += 1; mg = Fr(mn) * scale0 / (1 << sh); margin = mg if margin is None else min(margin, mg); continue
        if fd is not None:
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
                num, den = lam.numerator, lam.denominator; vals = [a * den - num * b for a, b in zip(fq, fd)]
                if min(vals) > 0:
                    st['det'] += 1; mg = Fr(min(vals), den) * scale0 / (1 << sh); margin = mg if margin is None else min(margin, mg); continue
        # undecided box: record every exact violation at its corners, then keep subdividing (F125)
        cq = corner_list(q, bx); cdl = corner_list(dm, bx) if dm is not None else [(0, None)] * len(cq)
        bad = False
        for (a, pt), (b, _) in zip(cq, cdl):
            if a <= 0 and b >= 0: viol[pt] = -Fr(a) * scale0 / (1 << sh); bad = True
        if bad: st['vnodes'] = st.get('vnodes', 0) + 1
        if depth >= (vdepth if (bad or viol) else maxdepth) or (bad and st['vnodes'] > vbudget): 
            if not bad: nopen += 1; openbox.append(bx)
            continue
        widths = [bx[a][1] - bx[a][0] for a in range(nv)]; ax = max(range(nv), key=lambda a: (widths[a], -a))
        ql, qr = split(q, ax); dl, dr = split(dm, ax) if dm is not None else (None, None)
        mid = (bx[ax][0] + bx[ax][1]) / 2; bl = list(bx); br = list(bx); bl[ax] = (bx[ax][0], mid); br[ax] = (mid, bx[ax][1])
        stack.append((qr, dr, depth + 1, sh + deg[ax], br)); stack.append((ql, dl, depth + 1, sh + deg[ax], bl))
    return dict(ok=(not viol and nopen == 0), st=st, margin=margin, viol=viol, nopen=nopen, openbox=openbox[:3])
neg = lambda p: {e: -v for e, v in p.items()}
h = Fr(1, 2); PB = (LP, h); UB_ = (Fr(-1), h); WB = (Fr(-1), -CW)
DET = {(0, 0, 0): Fr(1), (1, 1, 1): Fr(2), (2, 0, 0): Fr(-1), (0, 2, 0): Fr(-1), (0, 0, 2): Fr(-1)}
DOM = {'PPP': [PB, PB, PB], 'PPU': [PB, PB, PB], 'PUU': [PB, PB, UB_], 'UUU': [UB_, UB_, UB_], 'PPP*': [WB, PB, PB], 'PPU*': [WB, PB, PB]}
def fmt(r):
    w = sorted(r['viol'].items(), key=lambda t: -t[1])[:5]
    s = '%s  %s  margin %s  violations %d  open %d' % (r['ok'], r['st'], ('%.4e' % float(r['margin'])) if r['margin'] is not None else None, len(r['viol']), r['nopen'])
    if w: s += '\n        WORST exact values (Phi >= 0 at a feasible point): ' + '; '.join('%+.6e at %s' % (float(v), tuple(round(float(x), 6) for x in p)) for p, v in w)
    if w: s += '\n        worst exact point %s, value %.15e' % (tuple(str(x) for x in w[0][0]), float(w[0][1]))
    if r['openbox']: s += '\n        open boxes e.g. ' + str([[(float(a), float(b)) for a, b in bx] for bx in r['openbox']])
    return s
def job(spec):
    kind, nm = spec; t0 = time.time()
    if kind == 'pair':
        res = cover(neg(Hun(nm[0], nm[1])), [UB_ if nm == 'UU' else PB])
    elif kind == 'count':
        if CW == 1:
            v = ev1(CNT, -1); res = dict(ok=v < 0, st={'exact point eval': True}, margin=-v, viol=({(Fr(-1),): v} if v >= 0 else {}), nopen=0, openbox=[])
        else: res = cover(neg(CNT), [WB])
    else:
        res = cover(neg(Phi(nm.rstrip('*'))), DOM[nm], DET)
    return kind, nm, res['ok'], fmt(res), time.time() - t0, (float(res['margin']) if res['margin'] is not None else None), len(res['viol']), res['nopen']
if __name__ == '__main__':
    jobs = [('count', 'H_PP+D/k on [-1,-c]'), ('pair', 'PP'), ('pair', 'PU'), ('pair', 'UU')] + [('triple', t) for t in ('PPP*', 'PPU*', 'PPP', 'PPU', 'PUU', 'UUU')]
    if ONLY: jobs = [j for j in jobs if j[1] == ONLY or j[0] == ONLY]
    if not (ok_psd and SYM_PPP): jobs = []; print('[5] skipped: PSD/structure/symmetry check failed, nothing else can rescue the certificate', flush=True)
    from multiprocessing import Pool
    allok = ok_psd and SYM_PPP; worst = {}; nv_tot = 0; no_tot = 0
    with Pool(PROCS) as pool:
        for kind, nm, ok, txt, dt, mg, nv_, no_ in pool.imap_unordered(job, jobs[::-1]):
            print('[5] %-6s %-20s negative on its whole domain: %s  (%.0fs)' % (kind, nm, txt, dt), flush=True); allok = allok and ok; nv_tot += nv_; no_tot += no_
            if mg is not None: worst[kind + ' ' + nm] = mg
    print('closing slack (lower bound on -Phi resp. -(H) over closed boxes, lambda-test boxes report negp - lam det):', {a: '%.3e' % b for a, b in worst.items()}, flush=True)
    print('totals: exact violations %d, undecided boxes %d' % (nv_tot, no_tot), flush=True)
    claim = 'no kissing configuration in R^5 with %d points has %d disjoint pairs with inner product <= -%s (theta %.4f deg)' % (N, k, CW, math.degrees(math.acos(float(CW))))
    print('VERDICT', ('ACCEPT: ' + claim) if allok else 'REJECT', '(psd %s, PPP symmetric %s) total %.0fs' % (ok_psd, SYM_PPP, time.time() - t00), flush=True)
