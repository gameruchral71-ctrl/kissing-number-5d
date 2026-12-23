# Exact checks: Gegenbauer expansions and the counting arithmetic (sympy, rational arithmetic only)
import sympy as sp
t=sp.symbols('t')
def geg(n,k):  # normalized Gegenbauer polynomial for S^{n-1}, P_k(1)=1
    lam=sp.Rational(n-2,2); g=sp.gegenbauer(k,lam,t); return sp.expand(g/g.subs(t,1))
def expand_in(n,f,deg):
    f=sp.Poly(sp.expand(f),t); c={}
    rem=sp.expand(f.as_expr())
    for k in range(deg,-1,-1):
        Pk=geg(n,k); lead=sp.Poly(Pk,t).coeff_monomial(t**k)
        ck=sp.Poly(rem,t).coeff_monomial(t**k)/lead; c[k]=sp.nsimplify(ck); rem=sp.expand(rem-ck*Pk)
    assert rem==0; return c
print('== (1) 5D certificate for Theorem A: f(t)=t(t+1)(t-1/2)(t+3)')
f=t*(t+1)*(t-sp.Rational(1,2))*(t+3)
c=expand_in(5,f,4); print(' Gegenbauer coeffs (dim 5):',c); assert all(v>=0 for v in c.values())
print(' f(1)=',f.subs(t,1),' f(-1/2)=',f.subs(t,-sp.Rational(1,2)),' f(-1)=',f.subs(t,-1),' f_0=',c[0])
B=(f.subs(t,1)+12*f.subs(t,-sp.Rational(1,2)))/c[0]; print(' bound N <= (f(1)+12 f(-1/2))/f_0 =',B,'=',float(B))
# sign on [0,1/2]: factors t>=0, t+1>0, t-1/2<=0, t+3>0 (by hand); numeric spot check
assert all(f.subs(t,sp.Rational(i,200))<=0 for i in range(0,101))
# max of f on [-1,-1/2]
df=sp.diff(f,t); crit=[r for r in sp.Poly(df,t).real_roots() if -1<=r<=-sp.Rational(1,2)]
vals=[f.subs(t,r) for r in crit]+[f.subs(t,-1),f.subs(t,-sp.Rational(1,2))]
gmax=max(vals,key=lambda v:float(v)); print(' critical pts in [-1,-1/2]:',[float(r) for r in crit],' max f there ~',float(gmax))
# exact: 16/25 - f > 0 on [-1,-1/2]
q=sp.Poly(sp.Rational(16,25)-f,t); print(' real roots of 16/25-f in [-1,-1/2]:',[r for r in q.real_roots() if -1<=r<=-sp.Rational(1,2)],' value at -0.565:',(sp.Rational(16,25)-f).subs(t,sp.Rational(-565,1000)))
for N in [40,41]:
    lhs=N*N*c[0]; rhs=N*f.subs(t,1)+12*N*f.subs(t,-sp.Rational(1,2))
    print(' N=%d: N^2 f0 = %s, N f(1)+12N f(-1/2) = %s, slack = %s, interior ordered pairs needed (with 16/25) >= %s'%(N,lhs,rhs,rhs-lhs,(lhs-rhs)/sp.Rational(16,25)))
print('== (2) 4D certificate for Lemma 1: h(s)=(s+1)(s^2-1/9)')
h=(t+1)*(t**2-sp.Rational(1,9)); ch=expand_in(4,h,3); print(' Gegenbauer coeffs (dim 4):',ch); assert all(v>=0 for v in ch.values())
print(' h(1)=',h.subs(t,1),' h(-1)=',h.subs(t,-1),' bound m <= h(1)/h_0 =',h.subs(t,1)/ch[0])
assert all(h.subs(t,sp.Rational(i,300))<=0 for i in range(-100,101))
print('== (3) unconditional <=42 certificate and integrality at 42: F(t)=t(t+1)(t+1/2)(t-1/2)')
F=t*(t+1)*(t+sp.Rational(1,2))*(t-sp.Rational(1,2)); cF=expand_in(5,F,4); print(' coeffs:',cF,' F(1)/F0 =',F.subs(t,1)/cF[0])
a,b,cc,d=sp.symbols('a b c d'); N=42
mom={1:0,2:sp.Rational(1,5),3:0,4:sp.Rational(3,35)}
vals={a:-1,b:-sp.Rational(1,2),cc:0,d:sp.Rational(1,2)}
eqs=[sp.Eq(a+b+cc+d,N-1)]+[sp.Eq(sum(v*vals[v]**k for v in (a,b,cc,d)),N*mom[k]-1) for k in (1,2,3,4)]
print(' 4-design per-point counts at N=42:',sp.solve(eqs,[a,b,cc,d]))
print('== (4) Step 0 recheck for D5: per point counts of -1,-1/2,0,1/2')
import itertools
R=[]
for i,j in itertools.combinations(range(5),2):
    for si in (1,-1):
        for sj in (1,-1):
            v=[0]*5; v[i]=si; v[j]=sj; R.append(v)
from collections import Counter
cnts=set()
for x in R:
    cnts.add(tuple(sorted(Counter(sp.Rational(sum(p*q for p,q in zip(x,y)),2) for y in R if y!=x).items())))
print(' D5 n=',len(R),' per-point distributions:',cnts)
