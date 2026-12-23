import itertools, numpy as np, sympy as sp
E=np.eye(5); D5=[s*E[i]+t*E[j] for i,j in itertools.combinations(range(5),2) for s in (1,-1) for t in (1,-1)]
def T(P):
    P=np.array(P); n=len(P); c=0
    for i,j,k in itertools.combinations(range(n),3):
        if np.allclose(P[i]+P[j]+P[k],0): c+=1
    return c
print('D5 T',T(D5))
a,b,c,d,e=E; rng=np.random.default_rng(1); worst=-9
for _ in range(200):
    th=rng.uniform(0,2*np.pi); Dd=np.cos(th)*d+np.sin(th)*e; Ee=-np.sin(th)*d+np.cos(th)*e
    pts=[s*x+t*y for x,y in ((a,b),(a,c),(b,c)) for s in (1,-1) for t in (1,-1)]
    pts+=[-a+s*v for v in (d,e) for s in (1,-1)]+[-b+s*v for v in (d,e) for s in (1,-1)]+[c+s*v for v in (d,e) for s in (1,-1)]
    pts+=[a+s*v for v in (Dd,Ee) for s in (1,-1)]+[b+s*v for v in (Dd,Ee) for s in (1,-1)]+[-c+s*v for v in (Dd,Ee) for s in (1,-1)]
    P=np.array(pts); G=P@P.T; np.fill_diagonal(G,-9); worst=max(worst,G.max())
print('36 pts',len(pts),'max offdiag product over 200 rotations',worst)
m=sp.symbols('m'); print('norm ineqs',sp.solve(3*m**2+2*(1-m)**2-2,m),sp.solve(m**2+4*(1-m)**2-2,m),'tdich',sp.factor(5*m**2-4*m-1))
