# Exact checks for the weighted frame potential certificate + float sanity on exact local configurations
import sympy as sp
from fractions import Fraction as Fr
c,t=sp.symbols('c t'); R=sp.Rational
f=sp.expand(t*(t+1)*(t-R(1,2))*(t+3))
print("Part 1: f =",f,"; f'' =",sp.diff(f,t,2),"(all coefficients >= 0, f''(0)=2>0)")
print("  f on [0,1/2] <= 0: roots of f in (0,1/2):",sp.Poly(f,t).count_roots(R(1,10**9),R(1,2)-R(1,10**9)),"; f(1/4) =",f.subs(t,R(1,4)))
h=sp.expand(R(5,8)-f.subs(t,-c)-R(3,4)*f.subs(t,c-R(1,2)))
print("Part 2: h =",h,"; h(1/2) =",h.subs(c,R(1,2)))
lam=R(5,4); S0=R(19,5); mu=R(457,100); M=R(-97,50); H=R(10,21)
C=R(17,12)*lam**2+R(10,3)
om=(1-c**2)/(3*c**2)
psi=om**2+2*lam*(1-c)**2/(3*c**2)-(R(3,2)*lam+S0/2)*om
P=sp.Poly(sp.cancel(sp.expand(9*c**4*(psi-mu*h-M))),c)
print("Part 3: lam, S0, mu, M =",lam,S0,mu,M)
print("  P(c) = 9c^4 (psi - mu h - M) =",P.as_expr())
print("  real roots of P in [1/2,1]:",P.count_roots(R(1,2),1),"; P(1/2) =",P.eval(R(1,2)),"; P(1) =",P.eval(1))
fin=C+S0**2/4+6*M+mu*H
print("  C =",C,"; C + S0^2/4 + 6M + (10/21)mu =",fin,"=",float(fin))
print("  identity check (17/12)lam^2: 3lam^2 + 2lam^2/3 - 9lam^2/4 =",sp.simplify(3*lam**2+2*lam**2/3-R(9,4)*lam**2-R(17,12)*lam**2))
# Part 4: sanity of the weighted frame-potential chain on exact local configurations (a (3,7) cap and the (4,7) example)
import numpy as np
def chain(Ylist,Olist,lamv=1.25):
    e=-np.array([1.,1,0,0,0])/np.sqrt(2)
    P=np.eye(5)-np.outer(e,e)
    U=[P@y/np.linalg.norm(P@y) for y in Ylist]
    W=[];cs=[]
    for o in Olist:
        cc=o@e; W.append(P@o/np.linalg.norm(P@o)); cs.append(cc)
    om=[(1-x*x)/(3*x*x) for x in cs]; kap=[x*x/(1-x*x) for x in cs]; qq=[len(Ylist)/3*(1-x)/(1+x) for x in cs]  # p*beta^2
    V=U+W; wt=[lamv]*len(U)+om
    F=sum(w*np.outer(v,v) for w,v in zip(wt,V))
    actual=np.trace(F@F); low=np.trace(F)**2/4
    p=len(U); r=len(W)
    ub=p*lamv**2+sum(x*x for x in om)+2*(lamv**2*(p*(p-1)/2)/9+lamv*sum(o*q for o,q in zip(om,qq))+sum(om[i]*om[j]*kap[i]*kap[j] for i in range(r) for j in range(i+1,r)))
    # check each individual bound
    ok=all(abs(U[i]@U[j])<=1/3+1e-12 for i in range(p) for j in range(i+1,p))
    ok&=all(sum((W[k]@u)**2 for u in U)<=qq[k]+1e-12 for k in range(r))
    ok&=all((W[i]@W[j])**2<=kap[i]*kap[j]+1e-12 for i in range(r) for j in range(i+1,r))
    print("   c =",np.round(cs,4),"; (trF)^2/4 = %.4f <= trF^2 = %.4f <= upper bound %.4f ; termwise bounds ok: %s"%(low,actual,ub,ok))
s2=np.sqrt(2)
def v(*a): return np.array(a,float)/s2
print("Part 4 (float sanity, not used in proofs):")
Y=[v(-1,0,1,0,0),v(-1,0,-1,0,0),v(-1,0,0,1,0)]
O=[v(-1,0,0,-1,0),v(-1,0,0,0,1),v(0,-1,0,0,1),v(-1,-0.8,0,0,-0.6)]   # a local (3,7) cap with an interior other
chain(Y,O)
Y=[v(-1,0,0,1,0),v(-1,0,0,-1,0),v(-1,0,0,0,1),v(-1,0,0,0,-1)]
O=[v(-1,0,1,0,0),v(0,-1,1,0,0),v(-1,-1/np.sqrt(2),-1/np.sqrt(2),0,0)]  # the local example of Section 5
chain(Y,O)
