# CHECKER own verifier for the Astra 6.3 piecewise-radial 3-point angle certificates (41/42/43.json). Written 11 Dec 2026.
# Independent of the supplied verify.py/audit.py: own derivation of the criterion (see ASTRA63_CHECK2.md), exact rational
# polynomial construction, exact PSD checks, exact univariate pair test, and a 3D Bernstein branch-and-bound in float64 with a
# RIGOROUS error budget: exact rational Bernstein coefficients on each tagged box, rounded once (err <= u*max|b|), midpoint
# de Casteljau splits are convex combinations, each level adds <= u*max|parent| per coefficient, so E_child = E + d u M * 1.001.
# A box is closed when (det of the Gram matrix) < 0 on it, or g3 < 0 on it, both with the error bound. A corner with g3 > E and
# det >= 0 is a counterexample (FAIL). Any box at max depth = INCONCLUSIVE.
# usage: python3 -I ck_angle.py CERT.json [maxdepth]
import sys, json, time, itertools, numpy as np
from fractions import Fraction as Fr
from math import comb
t0 = time.time()
def log(*a): print('[%6.0fs]' % (time.time() - t0), *a, flush=True)
J = json.load(open(sys.argv[1])); MAXD = int(sys.argv[2]) if len(sys.argv) > 2 else 40
n = J['n']; d = J['d']; N = J['N']; c = Fr(J['s']); s = Fr(J['upper']); assert n == 5 and 0 < c < s < Fr(1, 2) + Fr(1, 100)
a = [Fr(x) for x in J['a']]; B = [[Fr(x) for x in r] for r in J['B']]; Fm = [[[Fr(x) for x in r] for r in M] for M in J['F']]
dl = [[Fr(x) for x in v] for v in J['delta']]
assert len(a) == d and len(Fm) == d + 1 and len(dl) == d + 1
log('N %d d %d  c %s = %.7f  s %s = %.7f' % (N, d, c, float(c), s, float(s)))
# ---------- exact PSD ----------
def pd(M):
    A = [r[:] for r in M]; m = len(A)
    assert all(A[i][j] == A[j][i] for i in range(m) for j in range(m))
    for k in range(m):
        if A[k][k] <= 0: return False
        for i in range(k + 1, m):
            f = A[i][k] / A[k][k]
            for j in range(k + 1, m): A[i][j] -= f * A[k][j]
    return True
ok_a = all(x >= 0 for x in a); ok_B = pd(B); ok_F = all(len(Fm[k]) == d - k + 1 and len(dl[k]) == d - k + 1 and pd(Fm[k]) for k in range(d + 1))
log('a >= 0: %s   B PD: %s   all F_k PD (exact): %s' % (ok_a, ok_B, ok_F))
# ---------- exact polynomials (numpy object arrays, index = exponent) ----------
def cheb(dm):
    T = [[Fr(1)], [Fr(0), Fr(1)]]
    for k in range(2, dm + 1):
        p = [Fr(0)] + [2 * x for x in T[k - 1]]
        for i, x in enumerate(T[k - 2]): p[i] -= x
        T.append(p)
    return T
TC = cheb(d)
def Qpolys(dm):     # Q_k(u,v,t) = H_k/(k+1), H_0=1, H_1=2w, H_k=2wH_{k-1}-R H_{k-2}, w=t-uv, R=(1-u^2)(1-v^2)
    Wp = np.zeros((2, 2, 2), object); Wp[:] = Fr(0); Wp[0, 0, 1] = Fr(1); Wp[1, 1, 0] = Fr(-1)
    Rp = np.zeros((3, 3, 1), object); Rp[:] = Fr(0); Rp[0, 0, 0] = 1; Rp[2, 0, 0] = -1; Rp[0, 2, 0] = -1; Rp[2, 2, 0] = 1
    H = [np.full((1, 1, 1), Fr(1), object), 2 * Wp]
    for k in range(2, dm + 1): H.append(padd(pmul(2 * Wp, H[k - 1]), pmul(-1 * Rp, H[k - 2])))
    return [H[k] * Fr(1, k + 1) for k in range(dm + 1)]
def pmul(A, Bq):
    out = np.zeros(tuple(x + y - 1 for x, y in zip(A.shape, Bq.shape)), object); out[:] = Fr(0)
    if np.count_nonzero(A != 0) > np.count_nonzero(Bq != 0): A, Bq = Bq, A
    for idx in zip(*np.nonzero(A != 0)):
        out[idx[0]:idx[0] + Bq.shape[0], idx[1]:idx[1] + Bq.shape[1], idx[2]:idx[2] + Bq.shape[2]] += A[idx] * Bq
    return out
def padd(A, Bq):
    sh = tuple(max(x, y) for x, y in zip(A.shape, Bq.shape)); out = np.zeros(sh, object); out[:] = Fr(0)
    out[tuple(slice(0, x) for x in A.shape)] += A; out[tuple(slice(0, x) for x in Bq.shape)] += Bq; return out
Q = Qpolys(d)
def hvec(k, tag):   # radial feature polys: list of coefficient lists (in x), h_i(x) = T_i(x) + tag*delta_k[i]
    out = []
    for i in range(d - k + 1):
        p = list(TC[i]) + [Fr(0)] * (d + 1 - len(TC[i]))
        if tag: p[0] += dl[k][i]
        out.append(p)
    return out
def Ypoly(ta, tb):  # Y(x,y,z) = sum_k h_k(x)^T F_k h_k(y) Q_k(x,y,z), as (d+1)^3 array in (x,y,z)
    Y = np.zeros((d + 1,) * 3, object); Y[:] = Fr(0)
    for k in range(d + 1):
        hx = np.array(hvec(k, ta), object); hy = np.array(hvec(k, tb), object); Fk = np.array(Fm[k], object)
        Rk = hx.T.dot(Fk).dot(hy)                     # (d+1, d+1) radial poly in (x, y)
        Rk3 = Rk[:, :, None]
        P = pmul(Rk3[:d - k + 1, :d - k + 1, :], Q[k])
        Y[:P.shape[0], :P.shape[1], :P.shape[2]] += P
    return Y
Ys = {(p, q): Ypoly(p, q) for p in (0, 1) for q in (0, 1)}
log('Y polynomials built')
def Spoly(tu, tv, tt):   # S(u,v,t) = [Y(u,v,t) + Y(v,t,u) + Y(t,u,v)]/3
    A1 = Ys[(tu, tv)]                                   # axes (u,v,t)
    A2 = np.transpose(Ys[(tv, tt)], (2, 0, 1))          # Y(v,t,u): its axes (v,t,u) -> (u,v,t)
    A3 = np.transpose(Ys[(tt, tu)], (1, 2, 0))          # Y(t,u,v): axes (t,u,v) -> (u,v,t)
    return (A1 + A2 + A3) * Fr(1, 3)
# symmetry check (exact) on the all-lower tag
S0 = Spoly(0, 0, 0); assert (S0 == np.transpose(S0, (1, 0, 2))).all() and (S0 == np.transpose(S0, (0, 2, 1))).all()
log('S symmetric (exact) on tag 000')
# ---------- pair test (exact univariate) ----------
def gegen5(K):      # normalized P_k^(5), P(1)=1 : Gegenbauer alpha=3/2 recurrence for C_k, then divide by C_k(1)
    C = [[Fr(1)], [Fr(0), Fr(3)]]
    for k in range(2, K + 1):
        p = [Fr(0)] + [Fr(2 * (k + Fr(1, 2)), k) * x for x in C[k - 1]]
        for i, x in enumerate(C[k - 2]): p[i] -= Fr(k + 1, k) * x
        C.append(p)
    out = []
    for p in C:
        v1 = sum(p); out.append([x / v1 for x in p])
    return out
G5 = gegen5(d)
O = 1 + sum(a) + B[0][0] + sum(sum(r) for r in Fm[0])          # S(1,1,1) = 1^T F_0 1
rhs = Fr(N) - O; rhs = rhs / (N - 1) - 1                       # need g1(u) < rhs
log('O = %.10f ; need g1(u) < %.10f on [-1, s]' % (float(O), float(rhs)))
def univ_S_uu1(tu):
    Sx = Spoly(tu, tu, 0); p = [Fr(0)] * (2 * d + 1)
    for (i, j, k) in zip(*np.nonzero(Sx != 0)): p[i + j] += Sx[i, j, k]     # v = u, t = 1
    return p
def peval(p, x): r = Fr(0); [r := r * x + cf for cf in reversed(p)]; return r
def bern1(p, lo, hi):   # exact Bernstein coefficients of p on [lo,hi]
    m = len(p) - 1; q = [Fr(0)] * (m + 1)                   # p(lo + (hi-lo) y)
    for j, cf in enumerate(p):
        for i in range(j + 1): q[i] += cf * comb(j, i) * lo ** (j - i) * (hi - lo) ** i
    return [sum(Fr(comb(i, j), comb(m, j)) * q[j] for j in range(i + 1)) for i in range(m + 1)]
def max_univ(p, lo, hi, tol_boxes=4000):
    stack = [(lo, hi)]; best_lb = None; cnt = 0
    while stack:
        l, h = stack.pop(); cnt += 1; b = bern1(p, l, h)
        if max(b) < rhs: continue
        if b[0] >= rhs or b[-1] >= rhs: return False, cnt, (l, h)
        if cnt > tol_boxes: return None, cnt, (l, h)
        mid = (l + h) / 2; stack += [(l, mid), (mid, h)]
    return True, cnt, None
pair_ok = True
for tu, (lo, hi) in ((0, (Fr(-1), c)), (1, (c, s))):
    p = univ_S_uu1(tu); g = [3 * x for x in p]; g[0] += 2 * B[0][1] + B[1][1]
    for k in range(1, d + 1):
        for i, x in enumerate(G5[k]): g[i] += a[k - 1] * x
    r, cnt, bad = max_univ(g, lo, hi)
    xs = [lo + (hi - lo) * Fr(i, 400) for i in range(401)]; mx = max(float(peval(g, x)) for x in xs)
    log('pair test tag %d on [%.4f, %.4f]: %s (%d boxes); sampled max g1 %.6e vs bound %.6e' % (tu, float(lo), float(hi), r, cnt, mx, float(rhs)))
    pair_ok = pair_ok and (r is True)
# ---------- triple test: 3D Bernstein branch and bound ----------
u = 2.0 ** -53
def bern3_exact(P, box):
    A = P.copy()
    for ax in range(3):
        lo, hi = box[ax]; A = np.moveaxis(A, ax, 0); m = A.shape[0] - 1; Bn = np.zeros_like(A); Bn[:] = Fr(0)
        # substitution x = lo + (hi-lo) y : q_i = sum_j a_j C(j,i) lo^(j-i) (hi-lo)^i
        Sm = [[Fr(comb(j, i)) * lo ** (j - i) * (hi - lo) ** i if i <= j else Fr(0) for j in range(m + 1)] for i in range(m + 1)]
        Bm = [[Fr(comb(i, j), comb(m, j)) if j <= i else Fr(0) for j in range(m + 1)] for i in range(m + 1)]
        Mt = np.array(Bm, object).dot(np.array(Sm, object))
        Bn = np.tensordot(Mt, A, axes=(1, 0)); A = np.moveaxis(Bn, 0, ax)
    return A
def split(Bc, ax):
    A = np.moveaxis(Bc, ax, 0); m = A.shape[0] - 1; L = np.empty_like(A); R = np.empty_like(A); W = A.copy()
    L[0] = W[0]; R[m] = W[m]
    for r in range(1, m + 1):
        W = (W[:-1] + W[1:]) * 0.5; L[r] = W[0]; R[m - r] = W[-1]
    return np.moveaxis(L, 0, ax), np.moveaxis(R, 0, ax)
DET = np.zeros((3, 3, 3), object); DET[:] = Fr(0)
DET[0, 0, 0] = 1; DET[1, 1, 1] = 2; DET[2, 0, 0] = -1; DET[0, 2, 0] = -1; DET[0, 0, 2] = -1
def run_tag(tag):
    ivs = [(Fr(-1), c) if t == 0 else (c, s) for t in tag]
    P = Spoly(*tag).copy(); P[0, 0, 0] += B[1][1]                      # g3 = B22 + S
    gb = bern3_exact(P, ivs); db = bern3_exact(DET, ivs)
    G = np.array(gb, float); D_ = np.array(db, float)
    EG = u * float(np.abs(G).max()) * 1.001; ED = u * float(np.abs(D_).max()) * 1.001
    # ordering reduction inside equal tags: u <= v if tag[0]==tag[1], v <= t if tag[1]==tag[2] (valid: g3, det, box symmetric)
    stack = [(G, EG, D_, ED, ((0.0, 1.0),) * 3, 0)]; boxes = 0; maxdep = 0; inconcl = 0; fail = None
    lo = [float(x[0]) for x in ivs]; ln = [float(x[1] - x[0]) for x in ivs]
    while stack:
        G, EG, D_, ED, bx, dep = stack.pop(); boxes += 1; maxdep = max(maxdep, dep)
        real = [(lo[i] + ln[i] * bx[i][0], lo[i] + ln[i] * bx[i][1]) for i in range(3)]
        if tag[0] == tag[1] and real[0][0] > real[1][1] and ivs[0] == ivs[1]: continue
        if tag[1] == tag[2] and real[1][0] > real[2][1] and ivs[1] == ivs[2]: continue
        if D_.max() + ED < 0: continue
        if G.max() + EG < 0: continue
        for cr in itertools.product((0, -1), repeat=3):
            if G[cr] - EG > 0 and D_[cr] - ED >= 0: fail = (tag, real, float(G[cr])); break
        if fail: break
        if dep >= MAXD:
            inconcl += 1; log('  INCONCLUSIVE box %s  maxG %.3e  EG %.3e  maxD %.3e  ED %.3e' % ([(round(x, 12), round(y, 12)) for x, y in real], G.max(), EG, D_.max(), ED)); continue
        ax = dep % 3; Gl, Gr = split(G, ax); Dl_, Dr_ = split(D_, ax)
        EGc = EG + d * u * float(np.abs(G).max()) * 1.001; EDc = ED + 2 * u * float(np.abs(D_).max()) * 1.001
        mid = (bx[ax][0] + bx[ax][1]) / 2
        b1 = list(bx); b1[ax] = (bx[ax][0], mid); b2 = list(bx); b2[ax] = (mid, bx[ax][1])
        stack.append((Gl, EGc, Dl_, EDc, tuple(b1), dep + 1)); stack.append((Gr, EGc, Dr_, EDc, tuple(b2), dep + 1))
    return boxes, maxdep, inconcl, fail
tri_ok = True
for tag in ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)):
    boxes, maxdep, inc, fail = run_tag(tag)
    log('triple tag %s: boxes %d, max depth %d, inconclusive %d, %s' % (tag, boxes, maxdep, inc, 'FAIL %s' % (fail,) if fail else 'ok'))
    tri_ok = tri_ok and inc == 0 and fail is None
allok = ok_a and ok_B and ok_F and pair_ok and tri_ok
log('RESULT %s: N=%d, max inner product bound s = %s = %.7f' % ('VERIFIED' if allok else 'NOT VERIFIED', N, s, float(s)))
