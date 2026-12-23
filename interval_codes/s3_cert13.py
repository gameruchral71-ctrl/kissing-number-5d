import sympy as sp
t=sp.symbols('t')
def geg(k): 
    C=sp.gegenbauer(k,sp.Rational(3,2),t); return sp.expand(C/C.subs(t,1))
Pk=[geg(k) for k in range(5)]
def coeffs(f):
    # solve f = sum a_k P_k
    a=sp.symbols('a0:5'); eqs=sp.Poly(sp.expand(f-sum(a[k]*Pk[k] for k in range(5))),t).all_coeffs()
    s=sp.solve(eqs,a); return [s[a[k]] for k in range(5)]
best=None
for b in [sp.Rational(77,40),sp.Rational(193,100),sp.Rational(48,25)]:
  for d in [sp.Rational(31,30),sp.Rational(103,100),sp.Rational(26,25)]:
    f=sp.expand(t*(t-sp.Rational(1,2))*(t**2+b*t+d))
    a=coeffs(f)
    if min(a)<0: print(b,d,'neg coeff',a); continue
    # exact max on [-1,-1/2]
    crit=[r for r in sp.Poly(sp.diff(f,t),t).real_roots() if -1<=sp.N(r,30)<=-sp.Rational(1,2)]
    cand=[f.subs(t,-1),f.subs(t,-sp.Rational(1,2))]+[sp.N(f.subs(t,r),40) for r in crit]
    M=max(sp.N(c,40) for c in cand)
    lam=sp.Rational(sp.ceiling(M*10**6)+1,10**6)
    # certify lam>=f on [-1,-1/2]: lam-f has no root there and positive at -3/4
    assert sp.Poly(lam-f,t).count_roots(-1,-sp.Rational(1,2))==0 and (lam-f).subs(t,-sp.Rational(3,4))>0
    bound=(f.subs(t,1)+13*lam)/a[0]
    print('b',b,'d',d,'coeffs',a,'f(1)',f.subs(t,1),'lam',lam,'bound',bound,sp.N(bound,8))
    if best is None or bound<best[0]: best=(bound,b,d,a,lam)
print('BEST',best,sp.N(best[0],10))
# also check: f<=0 on [0,1/2] exactly: quadratic discriminant
b,d=best[1],best[2]; print('disc',b**2-4*d,'(<0 => quadratic factor >0)')
