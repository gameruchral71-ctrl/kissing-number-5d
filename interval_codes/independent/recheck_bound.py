import itertools, numpy as np, sympy as sp
from fractions import Fraction as Fr
t=sp.symbols('t')
def geg(n,k):
    # normalized Gegenbauer for S^{n-1}, P_k(1)=1
    lam=sp.Rational(n-2,2); C=sp.gegenbauer(k,lam,t); return sp.expand(C/C.subs(t,1))
def expand(p,n,deg):
    p=sp.Poly(sp.expand(p),t); co=[]
    r=p
    for k in range(deg,-1,-1):
        Pk=sp.Poly(geg(n,k),t); c=r.coeff_monomial(t**k)/Pk.coeff_monomial(t**k); co.append(c); r=r-c*Pk
    assert r.is_zero; return co[::-1]
f=t*(t+1)*(t-sp.Rational(1,2))*(t+3)
print("f dim5",expand(f,5,4),"f(1)",f.subs(t,1),"f(-1/2)",f.subs(t,-sp.Rational(1,2)),"f(-1)",f.subs(t,-1))
F=t*(t+1)*(t+sp.Rational(1,2))*(t-sp.Rational(1,2)); cF=expand(F,5,4)
print("F dim5",cF,"ratio F(1)/F0",F.subs(t,1)/cF[0])
s=t; h=(s+1)*(s**2-sp.Rational(1,9)); ch=expand(h,4,3); print("h dim4",ch,"bound",h.subs(t,1)/ch[0])
g=t*(t-sp.Rational(1,2))*(t**2+sp.Rational(77,40)*t+sp.Rational(103,100)); cg=expand(g,5,4)
lam=sp.Rational(31767,200000)
print("cert13 dim5",cg,"g(1)",g.subs(t,1),"g(-1)",g.subs(t,-1),"g(-1/2)",g.subs(t,-sp.Rational(1,2)))
print("disc",sp.Rational(77,40)**2-4*sp.Rational(103,100))
q=sp.Poly(lam-g,t); print("roots of lam-g in [-1,-1/2]:",q.count_roots(-1,-sp.Rational(1,2)),"val -3/4",(lam-g).subs(t,-sp.Rational(3,4)))
print("max g on [-1,-1/2] approx",max(float(g.subs(t,-1+i/2000)) for i in range(1001)),"lam",float(lam))
f0=cg[0]; print("N bound m<=13",(g.subs(t,1)+13*lam)/f0, "need sum m at 41", (41*f0-g.subs(t,1))*41/lam)
q2=sp.Poly(sp.Rational(16,25)-f,t); print("16/25-f roots in [-1,-1/2]",q2.count_roots(-1,-sp.Rational(1,2)))
N=sp.symbols('N'); print("A* nh>=", sp.Rational(3200,7)-160, (sp.Rational(3200,7)-160)*sp.Rational(8,5))
# Seidel 6x6
best={}; allok=True
for bits in itertools.product([1,-1],repeat=10):
    T=np.ones((6,6),dtype=int); np.fill_diagonal(T,0)
    idx=[(i,j) for i in range(1,6) for j in range(i+1,6)]
    for (i,j),b in zip(idx,bits): T[i,j]=T[j,i]=b
    cp=tuple(sp.Matrix(T).charpoly().all_coeffs()); ev=np.sort(np.linalg.eigvalsh(T))[::-1]
    best[cp]=ev[0]+ev[1]
    if abs(ev[0]+ev[1]-6)<1e-6:
        w,V=np.linalg.eigh(T); P=V[:,w>2.5]@V[:,w>2.5].T
        if not (np.allclose(np.abs(P[np.abs(P)>1e-9]).size,36) and min(abs(P.ravel()))>0.1): allok=False
        assert abs(ev[1]-3)<1e-9 and abs(ev[2]+1)<1e-9
x=sp.symbols('x')
for cp,v in sorted(best.items(),key=lambda a:-a[1]):
    print(sp.factor(sum(c*x**(6-i) for i,c in enumerate(cp))), round(v,6))
print("eq-case projections all nonzero:",allok, "max mu1+mu2",max(best.values()))
# D5* half coset norms
print("half-coset norms",sorted(set(sum(Fr(2*k+1,2)**2 for k in ks) for ks in itertools.product(range(-2,2),repeat=5)))[:4])
# Mantel arithmetic
for c in range(1,12): print(c, c*c/2>=3*c+7, (3*c+7)/2)
