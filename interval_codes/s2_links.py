import sympy as sp, itertools
R=sp.Rational
# relative bound arithmetic in R^4 and R^3 with alpha=1/3
for d in (3,4):
    a2=R(1,9); print('relative bound d=%d:'%d, d*(1-a2)/(1-d*a2))
# D5 sanity: every point full, Y_x = 6 A2-pairs, link lines equiangular 1/3
roots=[]
for i,j in itertools.combinations(range(5),2):
    for si in (1,-1):
        for sj in (1,-1):
            v=[0]*5; v[i]=si; v[j]=sj; roots.append(sp.Matrix(v))
ip=lambda a,b: (a.T*b)[0]/2
ok=True
for x in roots:
    Y=[y for y in roots if ip(x,y)==R(-1,2)]
    if len(Y)!=12: ok=False
    for y in Y:
        z=-x-y
        if z not in Y: ok=False
    for y in Y:
        for z in Y:
            if y!=z and ip(y,z) not in (R(-1,2),0,R(1,2)): ok=False
print('D5: 40 points, all full, A2-pairs, link products in {-1/2,0,1/2}:',ok,len(roots))
# GAP-2 reduction numbers with certificate f=t(t-1/2)(t^2+77/40 t+103/100)
t=sp.symbols('t'); f=sp.expand(t*(t-R(1,2))*(t**2+R(77,40)*t+R(103,100)))
f0=R(1389,14000); f1=f.subs(t,1); lam=R(31767,200000)
print('f(1)=',f1,' f(-1)=',f.subs(t,-1),' f(-1/2)=',f.subs(t,-R(1,2)))
print('N<= (f(1)+13 lam)/f0 =',(f1+13*lam)/f0, float((f1+13*lam)/f0))
need=(41*f0-f1)*41/lam; print('N=41 needs sum_x m_x >=',need,float(need),' vs 13*41=',13*41)
# norm-2 vectors of D5*: half-integer coset norms
print('half coset min norms:',[R(5,4)+2*k for k in range(3)])
