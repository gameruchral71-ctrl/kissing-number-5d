# Lemma E certificate: for every 6x6 Seidel matrix T (0 diag, +-1 off), mu1+mu2 <= 6 (exact);
# equality cases: list them, check mu2>mu3 and that the top-2 eigenprojection has no zero entry.
import itertools, sympy as sp
x=sp.symbols('x')
pairs=[(i,j) for i in range(1,6) for j in range(i+1,6)]
polys={}
mats=[]
for bits in itertools.product([1,-1],repeat=10):
    T=sp.zeros(6,6)
    for j in range(1,6): T[0,j]=T[j,0]=1
    for (i,j),b in zip(pairs,bits): T[i,j]=T[j,i]=b
    p=T.charpoly(x).as_expr()
    polys.setdefault(sp.expand(p),[]).append(T)
print('distinct charpolys:',len(polys))
eq=[]
for p,Ts in polys.items():
    rts=sp.Poly(p,x).real_roots()   # exact, with multiplicity
    rts=sorted(rts,key=lambda r: -sp.N(r,60))
    s=rts[0]+rts[1]
    if all(r.is_Rational for r in rts[:2]):
        d=6-s; exact=True
    else:
        d=sp.N(6-s,60); exact=False
    print(sp.factor(p),' top2=',[sp.N(r,8) for r in rts[:3]],' 6-(mu1+mu2)=',d, 'exact' if exact else 'num(60 digits)', ' #mats',len(Ts))
    assert d>=0
    if d==0: eq.append((p,Ts,rts))
for p,Ts,rts in eq:
    assert sp.N(rts[1]-rts[2],60)>0, 'mu2=mu3'
    bad=0
    for T in Ts:
        if rts[0]==rts[1]:
            V=(T-rts[0]*sp.eye(6)).nullspace(); assert len(V)==2
        else:
            V=(T-rts[0]*sp.eye(6)).nullspace()+(T-rts[1]*sp.eye(6)).nullspace()
        B=sp.Matrix.hstack(*V); P=sp.simplify(B*(B.T*B).inv()*B.T)
        if any(P[i,j]==0 for i in range(6) for j in range(6)): bad+=1
        vals=sorted(set(abs(P[i,j]) for i in range(6) for j in range(6)))
    print('equality poly',sp.factor(p),'mats',len(Ts),'with a zero entry in Q:',bad,' |Q| values (last):',vals)
