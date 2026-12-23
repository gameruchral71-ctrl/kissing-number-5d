# Exact checks: six equiangular lines in R^4 (all 2^15 Seidel matrices), arithmetic, local example
import itertools, numpy as np, sympy as sp
from fractions import Fraction as Fr
def rank(M):
    M=[[Fr(x) for x in r] for r in M]; n=len(M); r=0
    for c in range(n):
        piv=next((i for i in range(r,n) if M[i][c]!=0),None)
        if piv is None: continue
        M[r],M[piv]=M[piv],M[r]
        for i in range(n):
            if i!=r and M[i][c]!=0:
                f=M[i][c]/M[r][c]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        r+=1
    return r
x=sp.symbols('x')
pairs=list(itertools.combinations(range(6),2))
def seidel(mask):
    S=np.zeros((6,6),int)
    for k,(i,j) in enumerate(pairs):
        s=1 if mask>>k&1 else -1; S[i,j]=S[j,i]=s
    return S
def normsw(S):
    D=np.diag([1]+[S[0,j] for j in range(1,6)]); return D@S@D
L=[]
for j in (2,3,4):
    for s in (1,-1):
        v=[-1,1,0,0,0]; v[j]=2*s; L.append(np.array(v))
SD=np.array([[0 if i==j else int(np.sign(L[i]@L[j])) for j in range(6)] for i in range(6)])
assert all(abs(L[i]@L[j])*3==L[i]@L[i] for i in range(6) for j in range(6) if i!=j)
targets={tuple(normsw(SD[np.ix_(P,P)]).flatten()) for P in itertools.permutations(range(6))}
nr4=0; npsd=0; bad=0
for mask in range(1<<15):
    S=seidel(mask); M=S+3*np.eye(6,dtype=int)
    if rank(M.tolist())>4: continue
    nr4+=1
    cp=sp.Poly(sp.Matrix(M.tolist()).charpoly(x).as_expr(),x).all_coeffs()  # det(xI-M)
    psd=all((c*(-1)**k)>=0 for k,c in enumerate(cp))
    if not psd: continue
    npsd+=1
    if tuple(normsw(S).flatten()) not in targets: bad+=1
print("Part1 exact: Seidel S (2^15) with rank(S+3I)<=4:",nr4,"; of these PSD:",npsd,"; not equivalent to D5 lines:",bad)
print("D5 lines rank of Gram:",sp.Matrix([[sp.Rational(int(L[i]@L[j]),6) for j in range(6)] for i in range(6)]).rank())
# Part 4: arithmetic in the proofs
r2=sp.sqrt(2)
print("Part4: 4*sqrt2/5 - 27/25 =",sp.nsimplify(4*r2/5-sp.Rational(27,25)),"=",float(4*r2/5-sp.Rational(27,25)),">0")
M=sp.symbols('M')
print("  5M^2-4M>=0 roots",sp.solve(5*M**2-4*M,M),"; 4M-3M^2-1 =",sp.factor(4*M-3*M**2-1),"; 5M^2-6M+1 =",sp.factor(5*M**2-6*M+1),"; 4a^2-6a+2 =",sp.factor(4*M**2-6*M+2))
d=sp.symbols('d')
expr=sp.simplify(2*sp.cos(d)+sp.cos(2*sp.pi/3-d)-sp.sqrt(3)*sp.cos(d-sp.pi/6))
print("  2cos d + cos(2pi/3-d) - sqrt3 cos(d-pi/6) =",expr)
c=sp.symbols('c',positive=True)
beta2=(1-c)/(3*(1+c)); print("  beta^2 at c=1/2:",beta2.subs(c,sp.Rational(1,2)),"; d beta^2/dc =",sp.simplify(sp.diff(beta2,c)))
print("  sum bound 4 vectors pairwise < -1/3: 4+2*6*(-1/3) =",4+2*6*sp.Rational(-1,3),"; |B|=2 with b.b=-1/3: 4+2*(-1/3)+2*5*(-1/3) =",4+2*sp.Rational(-1,3)+10*sp.Rational(-1,3))
# Part 5: exact local (4,7) example (sharpness of |T|<=7 at p=4), scaled by sqrt2
s2=sp.sqrt(2)
E=sp.Matrix([-1,-1,0,0,0])
def v(*a): return sp.Matrix(a)
pairs_=[(v(-1,0,0,1,0),v(0,-1,0,-1,0)),(v(-1,0,0,-1,0),v(0,-1,0,1,0)),(v(-1,0,0,0,1),v(0,-1,0,0,-1)),(v(-1,0,0,0,-1),v(0,-1,0,0,1))]
others=[v(-1,0,1,0,0),v(0,-1,1,0,0),v(-1,-1/s2,-1/s2,0,0)]
pts=[p for pr in pairs_ for p in pr]+others
ok=all(sp.simplify(p.dot(p)-2)==0 for p in pts) and all(sp.simplify(p.dot(E)/2-sp.Rational(1,2))>=0 for p in pts)
ok=ok and all(sp.simplify(a+b-E)==sp.zeros(5,1) for a,b in pairs_)
bad=[]
for i in range(len(pts)):
    for j in range(i+1,len(pts)):
        g=sp.nsimplify(pts[i].dot(pts[j]))
        ispair=any((pts[i] is a and pts[j] is b) for a,b in pairs_)
        if ispair: 
            if g!=-1: bad.append((i,j,g))
        elif not (g>=0 and g<=1): bad.append((i,j,g))
print("Part5: local (4,7) example: norms/cap/pairs ok:",ok,"; product violations:",bad,"; c of interior point =",sp.nsimplify(others[2].dot(E)/2))
