# Checks: Seidel matrices of rank 4, the 60 frame choices and their normal forms S and D; float sanity part
import itertools, numpy as np, sympy as sp
print("== Part 1: 6x6 Seidel matrices S with I+S/3 PSD of rank 4")
pairs=list(itertools.combinations(range(6),2))
cands=[]
for mask in range(1<<15):
    S=np.zeros((6,6),int)
    for k,(i,j) in enumerate(pairs):
        s=1 if mask>>k&1 else -1; S[i,j]=S[j,i]=s
    ev=np.linalg.eigvalsh(S)
    if ev[0]>-3-1e-9 and abs(ev[0]+3)<1e-9 and abs(ev[1]+3)<1e-9: cands.append(S)
print("numeric candidates:",len(cands))
x=sp.symbols('x')
# D5 lines: (-e1+e2) +- 2 e_j, j=3,4,5 in R^5 ; Gram/6
L=[]
for j in (2,3,4):
    for s in (1,-1):
        v=[-1,1,0,0,0]; v[j]=2*s; L.append(sp.Matrix(v))
SD=sp.Matrix(6,6,lambda i,j: 0 if i==j else sp.sign(L[i].dot(L[j])))
print("D5 line Gram entries |cos|:",set(abs(L[i].dot(L[j]))/6 for i in range(6) for j in range(6) if i!=j))
print("D5 Seidel charpoly:",sp.factor((x*sp.eye(6)-SD).charpoly(x).as_expr()))
def norm(S):
    S=np.array(S,int); D=np.diag([1]+[S[0,j] for j in range(1,6)]); return D@S@D
SDn=np.array(SD.tolist(),int)
reps=[]
bad=0
for S in cands:
    cp=sp.factor(sp.Matrix(S.tolist()).charpoly(x).as_expr())
    ok=False
    for P in itertools.permutations(range(6)):
        Sp=S[np.ix_(P,P)]
        if (norm(Sp)==norm(SDn)).all(): ok=True;break
    if not ok: bad+=1; print("NOT D5-equivalent:",cp)
print("candidates exactly checked (charpoly):", sp.factor(sp.Matrix(cands[0].tolist()).charpoly(x).as_expr()), "; not switching/permutation-equivalent to D5:",bad)
print("== Part 2: D5 frame, cases for 2 single lines with b1.b2=1 (scaled)")
e=np.array([-1,-1,0,0,0])
Lines=[]
for j in (2,3,4):
    for s in (1,-1):
        p1=np.zeros(5,int);p1[0]=-1;p1[j]=s
        p2=np.zeros(5,int);p2[1]=-1;p2[j]=-s
        assert (p1+p2==e).all(); Lines.append((p1,p2))
# isometries fixing e: swap coords 0,1 ; permute 2,3,4 ; sign flips on 2,3,4
isos=[]
for sw in (False,True):
    for P in itertools.permutations((2,3,4)):
        for sg in itertools.product((1,-1),repeat=3):
            def f(v,sw=sw,P=P,sg=sg):
                w=np.zeros(5,int); w[0],w[1]=(v[1],v[0]) if sw else (v[0],v[1])
                for k,j in enumerate((2,3,4)): w[P[k]]=sg[k]*v[j]
                return w
            isos.append(f)
def key(Z): return frozenset(tuple(z) for z in Z)
canS=key([z for l in (2,3,4,5) for z in Lines[l]]+[np.array([-1,0,1,0,0]),np.array([0,-1,1,0,0])])
canD=key([z for l in (1,3,4,5) for z in Lines[l]]+[np.array([-1,0,1,0,0]),np.array([-1,0,0,1,0])])
cnt={'S':0,'D':0,'none':0,'b.b=0':0}
for l1,l2 in itertools.combinations(range(6),2):
    pl=[l for l in range(6) if l not in (l1,l2)]
    for a in (0,1):
        for b in (0,1):
            b1=Lines[l1][a]; b2=Lines[l2][b]
            if b1@b2!=1: cnt['b.b=0']+=1; assert b1@b2==0; continue
            Z=[z for l in pl for z in Lines[l]]+[b1,b2]; kz=key(Z)
            imgs={key([f(z) for z in Z]) for f in isos}
            assert all((f(e)==e).all() for f in isos)
            if canS in imgs: cnt['S']+=1
            elif canD in imgs: cnt['D']+=1
            else: cnt['none']+=1
print(cnt)
print("== Part 3: numeric sanity of regions (max c of a point with 0<=T.z<=1 for z in Z, |T|^2=2)")
from scipy.optimize import minimize
rng=np.random.default_rng(0)
for name,K in (("S",canS),("D",canD)):
    Z=np.array(sorted(K))
    def pen(T):
        T=T*np.sqrt(2)/np.linalg.norm(T); g=Z@T
        return np.sum(np.maximum(0,-g)**2+np.maximum(0,g-1)**2)
    best=-9
    for t in range(300):
        r=minimize(lambda T: pen(T)*1e3 - (-(T*np.sqrt(2)/np.linalg.norm(T))@np.array([1,1,0,0,0]))*0 ,rng.normal(size=5))
    # sample feasible points: maximize/minimize c among feasible with c<0.999
    pts=[]
    for t in range(3000):
        r=minimize(pen,rng.normal(size=5),method='BFGS')
        if r.fun<1e-12:
            T=r.x*np.sqrt(2)/np.linalg.norm(r.x); c=(T@e)/2
            if c>0.5+1e-6: pts.append(T)
    pts=np.array(pts)
    if len(pts):
        c=pts@e/2; M=np.max(-pts[:,:2],axis=1); mu=np.min(-pts[:,:2],axis=1)
        G=pts@pts.T; np.fill_diagonal(G,9)
        print(name,"interior feasible samples",len(pts),"c range",c.min(),c.max(),"M min",M.min(),"mu min",mu.min(),"T3 max",pts[:,2].max(),"min pairwise scaled product",G.min())
    else: print(name,"no interior feasible sample")
