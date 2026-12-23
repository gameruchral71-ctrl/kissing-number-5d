# exact_bv3tm.py = Checker's exact_bv3t_v3.py + MARGINAL MULTIPLIERS (format paircap-bv3t-m1). Fork made in thread
# "Prove the 7-pair degree-8 kill exactly" (11 Nov 2026). Only additions: the polynomials lam_abc (cert key "L") in Phi, H and D.
# Identity used (trivial: z is a free sum):  for every ordered type triple (a,b,c) and every polynomial lam_abc,
#     sum_{e in a} sum_{y in b} sum_{z in c} lam_abc(e.y)  -  n_c * sum_{e in a} sum_{y in b} lam_abc(e.y)  =  0      (all points, degenerate terms included)
#   distinct triples  -> Phi gets  sum over the 6 orderings (e,y,z) of lam_{t_e t_y t_z}(s_ey)
#   y = z != e        -> H(a,b,x) gets lam_abb(x);   e = y != z -> H(a,b,x) gets lam_aab(1);   e = z != y -> H(a,b,x) gets lam_aba(x)
#   pair side e != y  -> H(a,b,x) gets - sum_c n_c lam_abc(x);   e = y = z and e = y on the pair side -> D gets n_a (lam_aaa(1) - sum_c n_c lam_aac(1))
# With L = 0 this file is exactly Checker's v3 check.
# Checker exact check of a typed BV3 PAIRCAP certificate (format paircap-bv3t-v1). Standard: sympy for polynomial algebra,
# Fractions for every decision. Checks: PSD (exact LDL), pair functions Hh_bc < 0 on ranges (Sturm via sympy count_roots),
# antipodal slices < 0, triple classes Phi < 0 on Gram-feasible boxes (exact Bernstein B&B with Gram exclusion / det multiplier),
# final count D + k*Hh_PP(-1) < 0.
# v3 (11 Nov): never stops at the first open box; reports all open boxes and the worst 5 (F125).
# v2 (11 Nov): depth cap 60, applied after the closing tests (soundness unchanged: a box is only ever closed by an exact test).
# usage: python3 -I exact_bv3t.py CERT.json [--tamper psd|count|dropbox]
import sys, json, itertools
from fractions import Fraction as Fr
import sympy as sp
c = json.load(open(sys.argv[1])); tamper = sys.argv[sys.argv.index('--tamper') + 1] if '--tamper' in sys.argv else None
k, m, d = c['k'], c['m'], c['d']; n = {'P': 2 * k, 'U': m}; N = 2 * k + m
R = lambda x: sp.Rational(x)
Fm = {key: [[R(x) for x in r] for r in M] for key, M in c['F'].items()}; Gm = {a: [[R(x) for x in r] for r in c['G'][a]] for a in 'PU'}
Lm = {key: [R(x) for x in v] for key, v in c.get('L', {}).items()}
F0 = [[R(x) for x in r] for r in c['F0']]; Em = {int(j): [[R(x) for x in r] for r in M] for j, M in c['E'].items()}; cj = {int(j): R(x) for j, x in c['c'].items()}
if tamper == 'psd': Fm['P2'][0][0] = -abs(Fm['P2'][0][0]) - 1
if tamper == 'count': N += 1; n['U'] += 1; m += 1
if tamper == 'count40': N -= 3; n['U'] -= 3; m -= 3
print('cert', sys.argv[1], 'k', k, 'm', m, 'N', N, 'd', d, 'tamper', tamper, flush=True)
def ldl(M):
    A = [[Fr(int(x.p), int(x.q)) for x in r] for r in M]; nn = len(A)
    for p in range(nn):
        if A[p][p] <= 0: return False
        for i in range(p + 1, nn):
            f = A[i][p] / A[p][p]
            for j in range(p + 1, nn): A[i][j] -= f * A[p][j]
    return True
sym = lambda M: all(M[i][j] == M[j][i] for i in range(len(M)) for j in range(len(M)))
okP = all(sym(M) and ldl(M) for M in Fm.values()) and all(sym(M) and ldl(M) for M in Em.values()) and all(x >= 0 for x in cj.values()) and sym(F0) and all(sym(M) for M in Gm.values())
okP = okP and set(Fm) == {f'{a}{j}' for a in 'PU' for j in range(d + 1)} and all(len(Fm[f'{a}{j}']) == 2 * (d - j + 1) for a in 'PU' for j in range(d + 1))
okP = okP and set(Em) == set(range(2, d + 1, 2)) and set(cj) <= set(range(1, d + 1, 2))
okP = okP and set(Lm) <= {a_ + b_ + c_ for a_ in 'PU' for b_ in 'PU' for c_ in 'PU'} and c['format'] in ('paircap-bv3t-v1', 'paircap-bv3t-m1')
print('[P] multipliers PSD (exact LDL), c>=0:', okP, flush=True)
u, v, t, x = sp.symbols('u v t x')
def geg(nn, j):
    g = sp.gegenbauer(j, sp.Rational(nn - 2, 2), x) if nn > 2 else sp.chebyshevt(j, x); return sp.Poly(sp.expand(g / g.subs(x, 1)), x)
P5 = [geg(5, j) for j in range(d + 1)]; P4 = [geg(4, j) for j in range(d + 1)]
def Hj(j, A_, B_): return sum(cf * A_ ** e * B_ ** ((j - e) // 2) for (e,), cf in P4[j].terms())
Kcache = {}
def K(a, b, cc):
    if (a, b, cc) in Kcache: return Kcache[(a, b, cc)]
    ib, ic = 'PU'.index(b), 'PU'.index(cc); e = Gm[a][ib][ic]
    for j in range(d + 1):
        nj = d - j + 1; M = Fm[f'{a}{j}']; H = Hj(j, t - u * v, (1 - u * u) * (1 - v * v))
        Q = sum(M[ib * nj + i][ic * nj + l] * u ** i * v ** l for i in range(nj) for l in range(nj))
        e = e + sp.expand(Q * H)
    Kcache[(a, b, cc)] = sp.Poly(sp.expand(e), u, v, t); return Kcache[(a, b, cc)]
def Kat(a, b, cc, U_, V_, T_): return K(a, b, cc).as_expr().subs({u: U_, v: V_, t: T_}, simultaneous=True)
def f2(a, b, X_):
    ia, ib = 'PU'.index(a), 'PU'.index(b); e = F0[ia][ib] + sum(Em[j][ia][ib] * P5[j].as_expr().subs(x, X_) for j in Em)
    if a == b == 'U': e += sum(cj[j] * P5[j].as_expr().subs(x, X_) for j in cj)
    return e
def lam(a, b, cc, X_): return sum((cf * X_ ** i for i, cf in enumerate(Lm.get(a + b + cc, []))), sp.Integer(0))
def H(a, b, X_): return f2(a, b, X_) + Kat(a, b, b, X_, X_, 1) + 2 * Kat(a, a, b, 1, X_, X_) + lam(a, b, b, X_) + lam(a, a, b, 1) + lam(a, b, a, X_) - sum(n[cc] * lam(a, b, cc, X_) for cc in 'PU')
def Hh(bc, X_): b, cc = bc; return 2 * H(b, b, X_) if b == cc else H(b, cc, X_) + H(cc, b, X_)
s12, s13, s23 = sp.symbols('s12 s13 s23')
def Phi(types):
    S = {(0, 1): s12, (1, 0): s12, (0, 2): s13, (2, 0): s13, (1, 2): s23, (2, 1): s23}
    return sp.Poly(sp.expand(sum(Kat(types[e], types[y], types[z], S[(e, y)], S[(e, z)], S[(y, z)]) + lam(types[e], types[y], types[z], S[(e, y)]) for e, y, z in itertools.permutations(range(3)))), s12, s13, s23)
h = sp.Rational(1, 2)
def neg_on(p, lo, hi):
    p = sp.Poly(sp.expand(p), x)
    if p.is_zero: return False
    return p.eval(lo) < 0 and p.eval(hi) < 0 and p.count_roots(lo, hi) == 0
D = sum(n[a] * (f2(a, a, 1) + Kat(a, a, a, 1, 1, 1)) for a in 'PU')
vv = [n['P'], n['U']]; D -= sum(vv[i] * vv[j] * F0[i][j] for i in range(2) for j in range(2))
D -= sum(n[a] * sum(vv[i] * vv[j] * Gm[a][i][j] for i in range(2) for j in range(2)) for a in 'PU')
D += sum(n[a] * (lam(a, a, a, 1) - sum(n[cc] * lam(a, a, cc, 1) for cc in 'PU')) for a in 'PU')
final = sp.nsimplify(D + k * Hh('PP', -1))
print('[count] D + k*Hh_PP(-1) =', float(final), '< 0:', final < 0, flush=True)
okH = {bc: neg_on(Hh(bc, x), lo, hi) for bc, lo, hi in (('PP', -h, h), ('PU', -h, h), ('UU', -1, h))}
print('[pairs] Hh < 0:', okH, flush=True)
PH = {ty: Phi(ty) for ty in ('PPP', 'PPU', 'PUU', 'UUU')}
w = x
slices = {'PPP-1': PH['PPP'].as_expr().subs({s12: -1, s13: w, s23: -w}), 'PPU-1': PH['PPU'].as_expr().subs({s12: -1, s13: w, s23: -w}),
          'PUU-1': PH['PUU'].as_expr().subs({s12: w, s13: -w, s23: -1}), 'UUU-1': PH['UUU'].as_expr().subs({s12: -1, s13: w, s23: -w})}
okS = {kk: neg_on(e, -h, h) for kk, e in slices.items()}
print('[slices] Phi < 0 on antipodal slices:', okS, flush=True)
if '--eval' in sys.argv:   # print exact values at given rational points and stop (cross-check against the float model)
    for ty_, pt in (('PPP', (h / 3, -h / 5, h / 7)), ('PPU', (h / 2, -h, h / 3)), ('PUU', (h / 9, h / 4, -h * 3 / 2)), ('UUU', (-h * 3 / 2, h / 7, h / 5))):
        print('EVAL', ty_, [str(q_) for q_ in pt], float(PH[ty_].eval({s12: pt[0], s13: pt[1], s23: pt[2]})))
    for bc_ in ('PP', 'PU', 'UU'): print('EVAL Hh', bc_, float(Hh(bc_, h / 3)))
    sys.exit()
# ---- Bernstein B&B
def to_dict(P): return {e: Fr(int(cf.p), int(cf.q)) for e, cf in P.terms()}
from math import comb
def bern_box(Pd, nd, box):
    coeffs = dict(Pd)
    for ax in range(3):
        lo, hi = box[ax]; new = {}
        for e, cf in coeffs.items():
            mm = e[ax]
            for r in range(mm + 1):
                ee = list(e); ee[ax] = r; ee = tuple(ee); new[ee] = new.get(ee, 0) + cf * comb(mm, r) * lo ** (mm - r) * (hi - lo) ** r
        coeffs = new
    out = {}
    for e, cf in coeffs.items():
        if cf == 0: continue
        f = cf / (comb(nd, e[0]) * comb(nd, e[1]) * comb(nd, e[2]))
        for i in range(e[0], nd + 1):
            for j in range(e[1], nd + 1):
                for l in range(e[2], nd + 1):
                    out[(i, j, l)] = out.get((i, j, l), 0) + f * comb(i, e[0]) * comb(j, e[1]) * comb(l, e[2])
    return [[[Fr(out.get((i, j, l), 0)) for l in range(nd + 1)] for j in range(nd + 1)] for i in range(nd + 1)]
def split(Bc, ax, nd):
    import copy
    L = copy.deepcopy(Bc); Rr = copy.deepcopy(Bc)
    def get(i, j): return [(Bc[q][i][j] if ax == 0 else Bc[i][q][j] if ax == 1 else Bc[i][j][q]) for q in range(nd + 1)]
    def put(M, i, j, vals):
        for q, x_ in enumerate(vals):
            if ax == 0: M[q][i][j] = x_
            elif ax == 1: M[i][q][j] = x_
            else: M[i][j][q] = x_
    for i in range(nd + 1):
        for j in range(nd + 1):
            cur = get(i, j); lv = [cur[0]]; rv = [cur[-1]]
            for _ in range(nd): cur = [(p + q) / 2 for p, q in zip(cur, cur[1:])]; lv.append(cur[0]); rv.append(cur[-1])
            put(L, i, j, lv); put(Rr, i, j, rv[::-1])
    return L, Rr
flat = lambda B: [x_ for a_ in B for b_ in a_ for x_ in b_]
detP = sp.Poly(1 + 2 * s12 * s13 * s23 - s12 ** 2 - s13 ** 2 - s23 ** 2, s12, s13, s23)
def cover(P, box, maxnodes=400000, drop=None):
    nd = max(P.degree(s12), P.degree(s13), P.degree(s23), 2)
    q = bern_box(to_dict(P), nd, box); dd = bern_box(to_dict(detP), nd, box)
    stack = [(q, dd, 0, [list(b) for b in box])]; nodes = 0; bad = []; kinds = {'outside': 0, 'positive': 0, 'det': 0}; margin = None
    while stack:
        q, dd, depth, bx = stack.pop(); nodes += 1
        if drop is not None and nodes == drop: continue   # tamper: skip one box
        if nodes > maxnodes: return False, nodes, kinds, None
        fq = flat(q); fd = flat(dd)
        if max(fd) < 0: kinds['outside'] += 1; continue
        if min(fq) > 0: kinds['positive'] += 1; margin = min(fq) if margin is None else min(margin, min(fq)); continue
        lo_l = Fr(0); hi_l = None; ok = True
        for p_, d_ in zip(fq, fd):
            if d_ > 0:
                if p_ <= 0: ok = False; break
                hi_l = p_ / d_ if hi_l is None else min(hi_l, p_ / d_)
            elif d_ < 0:
                if p_ <= 0: lo_l = max(lo_l, -p_ / (-d_))
            elif p_ <= 0: ok = False; break
        if ok and (hi_l is None or lo_l < hi_l):
            lam = lo_l + 1 if hi_l is None else (lo_l + hi_l) / 2
            vals = [p_ - lam * d_ for p_, d_ in zip(fq, fd)]
            if min(vals) > 0: kinds['det'] += 1; margin = min(vals) if margin is None else min(margin, min(vals)); continue
        cv = [(q[i][j][l], dd[i][j][l]) for i in (0, -1) for j in (0, -1) for l in (0, -1)]   # corner values (exact) of -Phi and det
        viol = [p_ for p_, d_ in cv if d_ >= 0 and p_ <= 0]
        if depth > 60 or (viol and depth >= 9):   # v3: record an open box (genuine violation at a feasible corner, or depth cap) and keep going
            bad.append((min(viol) if viol else min(fq), [[float(a), float(b)] for a, b in bx], depth, 'exact corner value' if viol else 'Bernstein lower bound (depth cap)')); continue
        ax = depth % 3; ql, qr = split(q, ax, nd); dl_, dr = split(dd, ax, nd)
        mid = (bx[ax][0] + bx[ax][1]) / 2; bl = [list(b) for b in bx]; br = [list(b) for b in bx]; bl[ax][1] = mid; br[ax][0] = mid
        stack.append((qr, dr, depth + 1, br)); stack.append((ql, dl_, depth + 1, bl))
    if bad:
        bad.sort(key=lambda r: r[0]); print('   OPEN boxes', len(bad), '; worst 5 (value of -Phi, box, depth, kind):', flush=True)
        for r in bad[:5]: print('     ', float(r[0]), r[1], r[2], r[3], flush=True)
    return (drop is None) and not bad, nodes, kinds, margin
H_, O_ = (Fr(-1, 2), Fr(1, 2)), (Fr(-1), Fr(1, 2))
boxes = {'PPP': [H_, H_, H_], 'PPU': [H_, H_, H_], 'PUU': [H_, H_, O_], 'UUU': [O_, O_, O_]}
okT = {}
for ty, box in boxes.items():
    res = cover(sp.Poly(-PH[ty].as_expr(), s12, s13, s23), box, drop=(5 if (tamper == 'dropbox' and ty == 'PPP') else None))
    okT[ty] = res[0]; print(f'[triple {ty}] -Phi > 0 on Gram-feasible box: {res[0]} nodes {res[1]} {res[2]} margin {float(res[3]) if res[3] else None}', flush=True)
ok = okP and final < 0 and all(okH.values()) and all(okS.values()) and all(okT.values())
print('VERDICT', 'ACCEPT' if ok else 'REJECT', '(no kissing configuration in R^5 with', N, 'points and >=', k, 'antipodal pairs)' if ok else '')
