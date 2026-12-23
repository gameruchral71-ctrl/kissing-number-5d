# Exact checks for the bound 40: certificate, Lemma on acute sets (Petersen), Lemma on a full T (sympy)
import sympy as sp, itertools, networkx as nx
t=sp.symbols('t')
R=sp.Rational
print("== Part 1: cert13 re-derived independently ==")
def geg(k):
    C=sp.gegenbauer(k,R(3,2),t); return sp.expand(C/C.subs(t,1))
P=[geg(k) for k in range(5)]
f=sp.expand(t*(t-R(1,2))*(t**2+R(77,40)*t+R(103,100)))
a=sp.symbols('a0:5')
sol=sp.solve(sp.Poly(sp.expand(f-sum(a[k]*P[k] for k in range(5))),t).all_coeffs(),a)
co=[sol[a[k]] for k in range(5)]
print("coeffs",co,"all>0:",all(c>0 for c in co))
# second method: orthogonality integrals with weight (1-t^2)^(3/2)
w=(1-t**2)  # S^4 Gegenbauer weight (1-t^2)^((n-3)/2), n=5
co2=[sp.simplify(sp.integrate(f*P[k]*w,(t,-1,1))/sp.integrate(P[k]**2*w,(t,-1,1))) for k in range(5)]
print("coeffs (integrals)",co2, co==co2)
f1=f.subs(t,1); lam=R(31767,200000)
print("f(1)",f1,"f(-1)",f.subs(t,-1),"f(-1/2)",f.subs(t,-R(1,2)))
print("disc quadratic",R(77,40)**2-4*R(103,100))
print("roots of lam-f in [-1,-1/2]:",sp.Poly(lam-f,t).count_roots(-1,-R(1,2)),"value at -3/4:",(lam-f).subs(t,-R(3,4)))
print("roots of f in (0,1/2):",sp.Poly(f,t).count_roots(R(1,1000000),R(1,2)-R(1,1000000)),"f(1/4)=",f.subs(t,R(1,4)))
B=(f1+13*lam)/co[0]; print("N bound with m_x<=13:",B,float(B))
# N=41: required sum m_x
need=(41*co[0]-f1)*41/lam; print("N=41 needs sum m_x >=",need,float(need),"; with m_x<=13 sum<=",13*41)
need40=(40*co[0]-f1)*40/lam; print("N=40 needs sum m_x >=",need40,float(need40))
print("== Part 2: Lemma T (products in [0,1/2] in R^5 => n<=10) ==")
n,L=sp.symbols('n L',positive=True)
q=sp.expand(R(5,4)*L**2-n*L+n**2/4-n/2)
disc=sp.discriminant(q,L); print("disc in L:",sp.factor(disc))
print("at n=10 the double root L =",sp.solve(q.subs(n,10),L))
# T(5) config
pts=[]
for i,j in itertools.combinations(range(5),2):
    v=[0]*5; v[i]=1; v[j]=1; pts.append(sp.Matrix(v)/sp.sqrt(2))
G=sp.Matrix(10,10,lambda r,c: (pts[r].T*pts[c])[0])
print("T(5) Gram entries:",sorted(set(G)),"eigen:",G.eigenvals())
A=2*(G-sp.eye(10)); print("adjacency eigen:",A.eigenvals())
Gr=nx.from_numpy_array(sp.matrix2numpy(sp.ones(10,10)-sp.eye(10)-A,dtype=int))
print("complement is Petersen:",nx.is_isomorphic(Gr,nx.petersen_graph()))
S=sum(pts,sp.zeros(5,1)); print("|sum|^2 =",(S.T*S)[0])
print("== Part 3: T(5) with two boundary pair-reps is impossible ==")
# scaled e' = sqrt2*eps; boundary of pair {i,j}: e'_i+e'_j = 1; others >= 1; |e'|^2 = 2
E=sp.symbols('E0:5')
pairs=list(itertools.combinations(range(5),2))
bad=0
for y,y2 in itertools.permutations(pairs,2):
    eqs=[]
    for r in (y,y2):
        eqs.append(E[r[0]]+E[r[1]]-1)
        comp=[k for k in range(5) if k not in r]
        for u,v in itertools.combinations(comp,2): eqs.append(E[u]+E[v]-1)
    s=sp.solve(eqs,E,dict=True)
    ok=[]
    for so in s:
        norm=sp.simplify(sum(so.get(E[k],E[k])**2 for k in range(5)))
        ok.append(norm)
    if not (len(s)==1 and len(s[0])==5 and ok[0]!=2): bad+=1; print("FAIL",y,y2,s)
print("pairs of distinct reps checked:",len(pairs)*(len(pairs)-1),"failures:",bad,"; forced |e'|^2 =",ok[0],"(needs 2)")
print("== Part 4: one rep alone: what it forces (for the record) ==")
y=(0,1); eqs=[E[0]+E[1]-1]+[E[u]+E[v]-1 for u,v in itertools.combinations([2,3,4],2)]
print(sp.solve(eqs,E,dict=True))
