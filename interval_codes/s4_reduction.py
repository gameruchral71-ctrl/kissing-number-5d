# Exact checks for the equality reduction (counting constants, root systems, D5* norms, cap types)
import sympy as sp, itertools
t=sp.symbols('t'); R=sp.Rational
def geg(k):
    C=sp.gegenbauer(k,R(3,2),t); return sp.expand(C/C.subs(t,1))
P=[geg(k) for k in range(5)]
f1=sp.expand(t*(t+1)*(t-R(1,2))*(t+3))
a=sp.symbols('a0:5')
sol=sp.solve(sp.Poly(sp.expand(f1-sum(a[k]*P[k] for k in range(5))),t).all_coeffs(),a)
print("Part1 f1 Gegenbauer coeffs:",[sol[a[k]] for k in range(5)])
print(" f1(1),f1(-1),f1(-1/2):",f1.subs(t,1),f1.subs(t,-1),f1.subs(t,-R(1,2)))
print(" roots of f1 in (0,1/2):",sp.Poly(f1,t).count_roots(R(1,10**6),R(1,2)-R(1,10**6)),"f1(1/4)=",f1.subs(t,R(1,4)))
B=R(295,462)
print("Part2 threshold B=295/462 =",float(B),"; roots of B-f1 in [-1,-1/2]:",sp.Poly(B-f1,t).count_roots(-1,-R(1,2)),"; B-f1(-3/4)=",(B-f1).subs(t,-R(3,4)))
crit=[r for r in sp.Poly(sp.diff(f1,t),t).nroots(n=30) if r.is_real and -1<=r<=-0.5]
M1=max([f1.subs(t,c) for c in crit]+[f1.subs(t,-1),f1.subs(t,-R(1,2))])
print(" M1=max f1 on [-1,-1/2] ~",sp.N(M1,15),"at",crit,"; B-M1 ~",sp.N(B-M1,6))
Bq=R(6374,10000); print(" also f1 < 0.6374 on [-1,-1/2]: roots",sp.Poly(Bq-f1,t).count_roots(-1,-R(1,2)),(Bq-f1).subs(t,-R(3,4))>0)
print("Part3 arithmetic at N=40: 2/7*1600-4*40 =",R(2,7)*1600-160,"; 40*15/2 - that =",300-(R(2,7)*1600-160))
print(" per-point deficit bound 15/2-11*B =",R(15,2)-11*B,"; 6x =",6*(R(15,2)-11*B),"(=20/7 exactly; M1<B makes it strict)")
print(" non-full deficit 5/8, poor non-deep 5/4; 10*(10/21)=",10*R(10,21))
print("Part4 Lemma G': u-product (4t-1)/3 for t in (0,1/2): endpoints",[(4*s-1)/R(3) for s in (0,R(1,2))])
print("Part5 root counts of ADE root systems of rank<=5:")
comps={('A',n):n*(n+1) for n in range(1,6)}
comps.update({('D',n):2*n*(n-1) for n in range(4,6)})
res=set()
def rec(rank,start,cur,keys):
    if cur: res.add((tuple(cur),sum(comps[k] for k in cur)))
    for i in range(start,len(keys)):
        k=keys[i]
        if rank+k[1]<=5: rec(rank+k[1],i,cur+[k],keys)
keys=sorted(comps); rec(0,0,[],keys)
big=sorted([r for r in res if r[1]>=31],key=lambda r:-r[1]); print(" systems with >=31 roots:",big)
print(" max over others:",max(r[1] for r in res if r[1]<40))
print("Part6 D5* half coset norms 5/4+sum k(k+1): k(k+1) even ->",sorted(set((sum((k+R(1,2))**2 for k in v)) for v in itertools.product(range(-2,2),repeat=5)))[:6])
print("Part7 D5 sanity: per-point f1 charge and S_4")
D5=[]
for i,j in itertools.combinations(range(5),2):
    for si in (1,-1):
        for sj in (1,-1):
            v=[0]*5; v[i]=si; v[j]=sj; D5.append(v)
ip=lambda x,y: R(sum(a*b for a,b in zip(x,y)),2)
x0=D5[0]; ch=sum((f1.subs(t,ip(x0,y)) for y in D5 if y!=x0 and ip(x0,y)<0))
print(" charge of a D5 point (negative products) =",ch)
S4=sum(P[4].subs(t,ip(x,y)) for x in D5 for y in D5); print(" S_4(D5)=",S4,"; check 460 = 3200/7 + 8/21*S4:",R(3200,7)+R(8,21)*S4)
print("Part8 cap types: deep x has m=|T|+p, |T|<=10, |T|=10=>p=0, p<=4; m>=12 cases:")
print(" ",[(p,T,p+T) for p in range(5) for T in range(1,11) if not(T==10 and p>0) and p+T>=12])
