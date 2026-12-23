#!/usr/bin/env python3
# Referee-4 end-to-end bookkeeping test of ref4_verify_m.py on a real configuration (D5 roots, 40 points, 7 antipodal pairs taken as P).
# S_split  = D + sum_{unordered pairs} H + sum_{unordered triples} Phi          (how the verifier uses the certificate)
# S_direct = sum_{e,y,z} K0 + sum_{x,y} f2_0   with the free-sign terms (G, F0, lam) REMOVED  (they must cancel exactly) ; must be >= 0 (PSD).
# usage: python3 -I ref4_realcfg.py CERT.json
import sys, itertools
from fractions import Fraction as Fr
src = open(__file__.replace('ref4_realcfg.py', 'ref4_verify_m.py')).read().split('# ---------- 4.')[0]
import json; KK = int(json.load(open(sys.argv[1]))['k']); sys.argv = [sys.argv[0], sys.argv[1], '--m', str(40 - 2 * KK)]
g = {}; exec(src, g)
K, f2, Hun, Phi, D, TI = g['K'], g['f2'], g['Hun'], g['Phi'], g['D'], g['TI']
pts = []
for i, j in itertools.combinations(range(5), 2):
    for si in (1, -1):
        for sj in (1, -1):
            v = [0] * 5; v[i] = si; v[j] = sj; pts.append(tuple(v))
ip = lambda a, b: Fr(sum(x * y for x, y in zip(a, b)), 2)
neg = lambda a: tuple(-x for x in a)
P = []
for p in pts:
    if len(P) < 2 * KK and p not in P: P += [p, neg(p)]
X = P + [p for p in pts if p not in P]; ty = ['P'] * (2 * KK) + ['U'] * (40 - 2 * KK); n = 40
assert len(set(X)) == 40
S = [[ip(a, b) for b in X] for a in X]
def cached(fn):
    c = {}
    def w(key, poly, *xs):
        kk = (key,) + xs
        if kk not in c: c[kk] = sum(v * __import__('math').prod(Fr(x) ** e for x, e in zip(xs, ex)) for ex, v in poly.items())
        return c[kk]
    return w
ev = cached(None)
split = D
for i, j in itertools.combinations(range(n), 2):
    a, b = sorted([ty[i], ty[j]]); split += ev(('H', a, b), Hun(a, b), S[i][j])
for i, j, l in itertools.combinations(range(n), 3):
    T = ty[i] + ty[j] + ty[l]; split += ev(('Phi', T), Phi(T), S[i][j], S[i][l], S[j][l])
# direct, free-sign terms removed
g['LAM'].clear(); g['Kc'].clear()
for a in 'PU':
    for r in g['G'][a]: r[:] = [Fr(0)] * 2
for r in g['F0']: r[:] = [Fr(0)] * 2
direct = Fr(0)
for e in range(n):
    for y in range(n):
        direct += ev(('f', ty[e], ty[y]), f2(ty[e], ty[y]), S[e][y])
        for z in range(n): direct += ev(('K', ty[e], ty[y], ty[z]), K(ty[e], ty[y], ty[z]), S[e][y], S[e][z], S[y][z])
print('S_split  = %.9e' % float(split)); print('S_direct = %.9e' % float(direct))
print('equal exactly:', split == direct, ' S >= 0:', direct >= 0)
