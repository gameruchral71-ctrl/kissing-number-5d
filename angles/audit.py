"""Second exact check. No imports from verify.py.
Evaluate on equidistant rational grids and invert the evaluation maps.
Nonnegativity by binomial subdivision. All fixed point rounding is down.
"""
import json
import sys
from math import comb, lcm
from fractions import Fraction as R
from pathlib import Path
from functools import lru_cache
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

def make_integer(mat):
    L=lcm(*(x.denominator for row in mat for x in row))
    return [[int(x*L) for x in row] for row in mat],L

def positive(mat):
    m,_=make_integer(mat)
    assert len(m)>0 and all(len(row)==len(m) for row in m)
    assert m==[list(x) for x in zip(*m)]
    p=1
    while m:
        r=m[0][0]
        assert r>0
        m=[[(r*b-a[0]*c)//p for b,c in zip(a[1:],m[0][1:])] for a in m[1:]]
        p=r

@lru_cache(None)
def inv(d):
    # Inverse of uniform evaluation on Bernstein degree d.
    mat=[[R(comb(d,k)*j**k*(d-j)**(d-k),d**d) for k in range(d+1)]
       +[R(k==j) for k in range(d+1)] for j in range(d+1)]
    for h in range(d+1):
        mat[h]=[v/mat[h][h] for v in mat[h]]
        for j in range(d+1):
            if h!=j:
                mat[j]=[x-mat[j][h]*y for x,y in zip(mat[j],mat[h])]
    M,D=make_integer([row[d+1:] for row in mat])
    return np.array(M,dtype=object),D

def recover(values,den):
    # Input is a signed integer numerator array divided by den.
    d=values.shape[0]-1
    M,L=inv(d)
    z=values
    for _ in range(z.ndim):
        z=np.moveaxis(z@M.T,-1,0)
        den*=L
    z=z*(1<<44)//den
    while max(abs(int(z.max())),abs(int(z.min())))>=2**60:
        z=z//2
    return z.astype(np.int64)

@lru_cache(None)
def binomial(d):
    return np.array([[comb(i,j)<<(d-i) for j in range(d+1)] for i in range(d+1)],np.int64)

def halves(x,j):
    a=np.moveaxis(x,j,-1)
    d=a.shape[-1]-1
    assert d<=32
    # Every row of each matrix sums to 2^d. Avoid overflow by
    # computing the most significant and least significant portions separately.
    w=binomial(d)
    def first(v):
        if d<=16 and max(abs(int(v.min())),abs(int(v.max()))) < 1<<(62-d):
            return (v@w.T)>>d
        # For degree 32 use arbitrary precision since the product of
        # the bottom 32 bits and a 32-bit weight may not fit in int64.
        if d>=30:
            return ((v.astype(object)@w.astype(object).T)//(1<<d)).astype(np.int64)
        return (v>>d)@w.T + (((v&((1<<d)-1))@w.T)>>d)
    return [np.moveaxis(first(a),-1,j),np.moveaxis(first(a[...,::-1])[...,::-1],-1,j)]

def prove(table,disc,flags):
    # The sign tests are strict for -det and weak/strict for the code polynomial.
    dim=table.ndim
    stack=[(table,disc,((0,1),)*dim,0)]
    count=0
    while stack:
        a,b,I,h=stack.pop()
        count+=1
        if a.min()>0 or (b is not None and b.min()>0):continue
        if any(flags[j]==flags[j+1] and (I[j][0]+1)*I[j+1][1]<I[j+1][0]*I[j][1]
               for j in range(dim-1)):continue
        assert h<96 and (a.max()>0 or (b is not None and b.max()>0)), ('not certified',flags,I)
        # In the mixed cases give the thin interval a head start of ten levels.
        j=min(range(dim),key=lambda i:I[i][1]*(1024 if flags[i] else 1))
        r,u=I[j]
        z=halves(a,j)
        w=[None]*2 if b is None else halves(b,j)
        for side in (0,1):
            J=I[:j]+((2*r+side,2*u),)+I[j+1:]
            stack.append((z[side],w[side],J,h+1))
    return count

def audit(path):
    J=json.loads(Path(path).read_text())
    d=J['d']
    N=J['N']
    s,t=R(J['s']),R(J['upper'])
    assert J['n']==5 and d in (14,16) and N in (41,42,43) and -1<s<t<1
    a=list(map(R,J['a']))
    assert len(a)==d and min(a)>=0
    B=[[R(x) for x in row] for row in J['B']]
    positive(B)
    F=[[[R(x) for x in row] for row in block] for block in J['F']]
    assert len(B)==2 and [len(f) for f in F]==list(range(d+1,0,-1))
    for f in F:positive(f)
    delta=[[R(v) for v in r] for r in J['delta']]
    assert [len(row) for row in delta]==[len(f) for f in F]
    intervals=[(-R(1),s),(s,t)]
    # Independent equispaced evaluation. Flatten each tagged grid.
    grid=[(i,l+(r-l)*R(j,2*d)) for i,(l,r) in enumerate(intervals) for j in range(2*d+1)]
    grid.append((0,R(1)))
    vals=[v for i,v in grid]
    H=lcm(*(v.denominator for v in vals))
    nums=[int(v*H) for v in vals]
    Tc=[]
    for v in vals:
        y=[R(1),v]
        for _ in range(2,d+1):y += [2*v*y[-1]-y[-2]]
        Tc.append(y)
    # Incorporate both the normalizing factor of U_k and the scale H^(2k).
    gram=[]
    for k,f in enumerate(F):
        V=np.array([[Tc[i][j]+tag*delta[k][j] for j in range(len(f))]
                    for i,(tag,v) in enumerate(grid)],object)
        gram.append((V@np.array(f,object)@V.T)/R((k+1)*H**(2*k)))
    mat,L=make_integer([list(b.flat) for b in gram])
    n=len(grid)
    @lru_cache(None)
    def root(i,j,h):
        # Evaluate scaled U_k directly at the three tagged grid inputs.
        x,y,z=nums[i],nums[j],nums[h]
        a2=2*(z*H-x*y)
        b2=(H*H-x*x)*(H*H-y*y)
        w=i*n+j
        old,now=0,1
        out=0
        for row in mat:
            out+=row[w]*now
            old,now=now,a2*now-b2*old
        return out
    # Distribute all constant terms over the N-1 neighbors of each root.
    goal=sum(a)+sum(map(sum,F[0]))
    # Uniform pair check includes the positive quadratic form in B.
    target=-goal/(N-1)-B[0][0]/(N-1)-2*B[0][1]-B[1][1]
    for flag in [0,1]:
        w=[]
        for j in range(2*d+1):
            i=flag*(2*d+1)+j
            x=vals[i]
            # P_k^5 as the normalized derivative of Legendre P_(k+1).
            leg0,leg1=R(1),x
            der0,der1=R(0),R(1)
            val=target-R(root(i,i,n-1)+root(i,n-1,i)+root(n-1,i,i),L)
            for k in range(1,d+1):
                der0,der1=der1,((2*k+1)*(leg1+x*der1)-k*der0)/(k+1)
                leg0,leg1=leg1,((2*k+1)*x*leg1-k*leg0)/(k+1)
                val-=a[k-1]*der1*R(2,(k+1)*(k+2))
            w.append(val)
        tw,D=make_integer([w])
        prove(recover(np.array(tw[0],object),D),None,(flag,))
    print(N, 'matrices and pair tests passed',flush=True)
    for ext in (3,2,1,0):
        flags=(0,)*(3-ext)+(1,)*ext
        indices=[[i*(2*d+1)+2*j for j in range(d+1)] for i in flags]
        h3=3*B[1][1]
        raw=[]
        for i,j,k in product(*indices):
            raw.append(-L*h3.numerator-h3.denominator*(root(i,j,k)+root(i,k,j)+root(j,k,i)))
        a3=recover(np.array(raw,object).reshape((d+1,)*3),L*h3.denominator)
        det=[]
        for i,j,k in product(*[r[::d//2] for r in indices]):
            x,y,z=nums[i],nums[j],nums[k]
            det.append((x*x+y*y+z*z-H*H)*H-2*x*y*z)
        minusdet=recover(np.array(det,object).reshape((3,)*3),H**3)
        for j in (0,1):
            if flags[j]==flags[j+1]:assert (a3==a3.swapaxes(j,j+1)).all()
        print(N,ext,'new edges, nodes',prove(a3,minusdet,flags),flush=True)
    root.cache_clear()
    print('PASS',N,t,flush=True)

if __name__=='__main__':
    for p in sys.argv[1:] or [Path(__file__).with_name(str(n)+'.json') for n in (43,42,41)]:
        audit(p)
