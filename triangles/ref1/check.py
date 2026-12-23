import numpy as np, itertools
rng = np.random.default_rng(1)
P = np.polynomial.Polynomial
lhs = P([2,-9,11,0,-4]); rhs = P([1,-1])*P([-1,2])**2*P([2,1])
print("poly coeff diff:", (lhs-rhs).coef)
phs = np.linspace(0,7,1001); tt=np.cos(phs)
print("fourier max err:", np.abs(2+11*tt**2-4*tt**4-(6+3.5*np.cos(2*phs)-0.5*np.cos(4*phs))).max())

# Section 1: numeric search for 6 lines in R^4 with max |cos| <= 1/3 ; check they are equiangular
def search():
    best = None
    for trial in range(60):
        X = rng.normal(size=(6,4))
        for it in range(4000):
            X /= np.linalg.norm(X, axis=1, keepdims=True)
            G = X @ X.T
            np.fill_diagonal(G, 0)
            p = 30
            W = np.sign(G) * np.abs(G)**(p-1)
            grad = W @ X
            X -= 0.02 * grad / (np.abs(grad).max() + 1e-12) * 0.2
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        G = X @ X.T; np.fill_diagonal(G, 0)
        m = np.abs(G).max()
        if best is None or m < best[0]:
            best = (m, np.sort(np.abs(G[np.triu_indices(6,1)])))
    return best
b = search()
print("six lines: best max|cos| =", b[0], " min|cos| among pairs =", b[1][0])

# basis
a,bb,c,d,e = np.eye(5)
def Yfull(A,B,vs):
    return [-A+sg*v for v in vs for sg in (1,-1)] + [-B+sg*v for v in vs for sg in (1,-1)]
x = a+bb
Yx = Yfull(a,bb,[c,d,e])
# check (1): each point in Y_x has partner forming zero-sum triangle
cnt = sum(1 for p in Yx for q in Yx if np.allclose(x+p+q,0))
print("triangles through x (ordered pairs):", cnt)

# Section 3 decomposition
y = -a+c; z = -bb-c
f = (a-bb+c)/np.sqrt(3)
Pf = [f] + [-f/2 + sg*np.sqrt(3)/2*v for v in (d,e) for sg in (1,-1)]
g1 = [(y-x)/3 + 2/np.sqrt(3)*u for u in Pf]
g2 = [(z-x)/3 - 2/np.sqrt(3)*u for u in Pf]
rest = [p for p in Yx if not (np.allclose(p,y) or np.allclose(p,z))]
def same(S,T):
    return all(any(np.allclose(p,q) for q in T) for p in S) and len(S)==len(T)
print("Sec3 decomposition ok:", same(g1+g2, rest))
print("centre ip:", ((z-x)/3) @ ((z-y)/3))

# Section 6 closure with random rotation of (d,e)
th = rng.uniform(0, 2*np.pi)
D = np.cos(th)*d + np.sin(th)*e; E = -np.sin(th)*d + np.cos(th)*e
Yy = [-c+sg*v for v in (bb,D,E) for sg in (1,-1)] + [a+sg*v for v in (bb,D,E) for sg in (1,-1)]
# verify Yy is neighbourhood of y in form (1): y = A'+B' with A'=-a,B'=c
Yy2 = Yfull(-a, c, [bb, D, E])
print("Yy matches (1)-form:", same(Yy, Yy2))
S = [x, -x, y, -y, z] + Yx + Yy
def addpt(S, p):
    if not any(np.allclose(p,q) for q in S):
        S.append(p); return True
    return False
uniq = []
for p in S: addpt(uniq, p)
S = uniq
fulls = [x, -x, y, -y]
changed = True
while changed:
    changed = False
    for t_ in fulls:
        for w in list(S):
            if abs(t_@w - 1) < 1e-9:
                if addpt(S, t_ - w): changed = True
print("closure size:", len(S))
roots = [sg1*u+sg2*v for u,v in [(a,bb),(a,c),(bb,c)] for sg1 in (1,-1) for sg2 in (1,-1)]
mixed = [u+sg*v for u in (-a,-bb,c) for v in (d,e) for sg in (1,-1)] + [u+sg*v for u in (a,bb,-c) for v in (D,E) for sg in (1,-1)]
print("closure == 36 listed:", same(S, roots+mixed))
M = np.array(S); G = M@M.T; np.fill_diagonal(G,-9)
print("36-pt config valid kissing (max ip):", G.max())

# Section 5/6 norm bound: maximise A^2+B^2+C^2+2(1-m)^2 over constraints, with m>0
best = 0
for _ in range(200000):
    v = rng.uniform(-1,1,3)
    if abs(v[0])+abs(v[1])<=1 and abs(v[0])+abs(v[2])<=1 and abs(v[1])+abs(v[2])<=1:
        m = np.abs(v).max()
        if m > 1e-3:
            best = max(best, (v@v + 2*(1-m)**2))
print("max norm^2 with m>0 (sampled):", best)

# D5 triangle count
D5 = [sg1*np.eye(5)[i]+sg2*np.eye(5)[j] for i in range(5) for j in range(i+1,5) for sg1 in (1,-1) for sg2 in (1,-1)]
D5 = np.array(D5)
T = 0
for i in range(40):
    for j in range(i+1,40):
        for k in range(j+1,40):
            if np.allclose(D5[i]+D5[j]+D5[k],0): T += 1
print("D5 triangles:", T)

# Section 2: random check that w.x<=-1 forces w in Y_x or -x (sample on sphere of radius sqrt2)
viol = 0
Yxa = np.array(Yx)
for _ in range(200000):
    w = rng.normal(size=5); w *= np.sqrt(2)/np.linalg.norm(w)
    if w@x <= -1 and (Yxa@w).max() <= 1: viol += 1
print("Sec2 random violations:", viol)
