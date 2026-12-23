import sympy as sp
R=sp.Rational; t,c=sp.symbols('t c')
G=[sp.Integer(1),t]
for k in range(1,5): G.append(sp.expand(((2*k+3)*t*G[k]-k*G[k-1])/(k+3)))
f=sp.expand(t*(t+1)*(t-R(1,2))*(t+3))
print('f expansion ok', sp.expand(R(2,7)+R(4,3)*G[2]+2*G[3]+R(8,21)*G[4]-f)==0, 'f(1)=',f.subs(t,1),'f(-1/2)=',f.subs(t,-R(1,2)))
fp=sp.Poly(f,t); print('f<0 on (0,1/2): roots in [0,1/2]',fp.count_roots(0,R(1,2)),'f(1/4)=',fp.eval(R(1,4)),' f\'\'=',sp.diff(f,t,2))
h=sp.expand(R(5,8)-f.subs(t,-c)-R(3,4)*f.subs(t,c-R(1,2)))
print('h =',h,' h(1/2)=',h.subs(c,R(1,2)),' h(1)=',h.subs(c,1))
lam=R(5,4); S0=R(19,5); mu=R(457,100); M=R(-97,50)
om=(1-c**2)/(3*c**2); q=(1-c)/(1+c); kap=c**2/(1-c**2)
print('omega*kappa=1/3', sp.simplify(om*kap)==R(1,3), ' omega*q', sp.factor(sp.simplify(om*q)))
psi=om**2+2*lam*om*q-(R(3,2)*lam+S0/2)*om
P=sp.Poly(sp.expand(sp.cancel(9*c**4*(psi-mu*h-M))),c)
print('P =',P.as_expr()); print('roots in [1/2,1]:',P.count_roots(R(1,2),1),'P(1/2)=',P.eval(R(1,2)),'P(1)=',P.eval(1))
C=R(17,12)*lam**2+R(10,3); print('C=',C,' 17/12 check', 3+R(2,3)-R(9,4))
print('final constant', C+S0**2/4+6*M+mu*R(10,21))
M1b=R(295,462); print('15/2-11*295/462 =',R(15,2)-11*M1b, ' 6*10/21=',6*R(10,21),' 20/7=',R(20,7))
print('kappa(1/2)=',kap.subs(c,R(1,2)))
