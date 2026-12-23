"""Exact verification of the piecewise three-point certificates. Python 3.10+, NumPy.
Run python3 verify.py [43.json ...]. No network, optimizer or external certificate needed.
All proof decisions use integers or fractions. Do not disable assertions.
"""
from fractions import Fraction as F
from pathlib import Path
from math import comb, lcm
from time import monotonic
import sys
import json
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")

def matrix(rows, m):
    a = np.array([[F(v) for v in row] for row in rows], dtype=object)
    assert a.shape == (m,m) and (a == a.T).all()
    b = a.copy()
    for j in range(m):
        assert b[j,j] > 0
        c = b[j+1:,j]
        b[j+1:,j+1:] -= np.outer(c,c) / b[j,j]
    return a

def integral(a):
    # Avoid fixed-width integer arithmetic even on inputs consisting of integers.
    den = lcm(*(x.denominator for x in a.flat))
    return np.array([int(x*den) for x in a.flat],object).reshape(a.shape), den

def harmonics(d):
    # (k+1) Q_k for dimension four. Arguments are u,v,t.
    q = [{(0,0,0):1}]
    for k in range(1,d+1):
        z = {}
        def add(poly, i,j,h,c):
            for (a,b,r),v in poly.items():
                key = a+i,b+j,r+h
                z[key] = z.get(key,0)+v*c
        add(q[-1],0,0,1,2)
        add(q[-1],1,1,0,-2)
        if k>=2:
            for i,j,c in [(0,0,-1),(2,0,1),(0,2,1),(2,2,-1)]:
                add(q[-2],i,j,0,c)
        q.append({k:v for k,v in z.items() if v})
    return q

def kernels(matrices, delta, d):
    # Coefficient tensors for the rooted kernel. The two bits mark the new interval.
    q = harmonics(d)
    T = np.zeros((d+1,d+1),object)
    T[0,0]=T[1,1]=1
    for k in range(2,d+1):
        T[k] = -T[k-2]
        T[k,1:] += 2*T[k-1,:-1]
    polys = {}
    for i,j in [(0,0),(1,0),(1,1)]:
        a = np.zeros((d+1,)*3,object)
        den = 1
        for k,mat in enumerate(matrices):
            m = d+1-k
            x = T[:m,:m].copy()
            y = x.copy()
            if i: x[:,0] += delta[k]
            if j: y[:,0] += delta[k]
            coeff,div = integral(x.T @ mat @ y)
            div *= (k+1)
            new = lcm(den,div)
            a *= new//den
            coeff *= new//div
            den = new
            for (u,v,t),c in q[k].items():
                a[u:u+m,v:v+m,t] += c*coeff
        polys[i,j] = a/F(den)
    polys[0,1] = polys[1,0].swapaxes(0,1)
    return polys

def pair_polynomial(Y,i,a,B,allowance):
    d = len(a)
    # g1+1-allowance, including the three placements of the repeated point.
    p = np.zeros(2*d+1,object)
    p[0] = 1+2*B[0,1]+B[1,1]-allowance
    for (u,v,t),c in np.ndenumerate(Y[i,i]):
        p[u+v] += c
    for (u,v,t),c in np.ndenumerate(Y[i,0]):
        p[u+t] += 2*c
    # Normalized Gegenbauer for dimension five.
    prev = np.zeros_like(p)
    curr = np.zeros_like(p)
    curr[0] = 1
    for k in range(1,d+1):
        prev,curr = curr, (np.roll(curr,1)*(2*k+1)-prev*(k-1))/F(k+2)
        p += a[k-1]*curr
    return p

def bernstein(d,lo,hi):
    # Column i is the Bernstein expansion of x^i at degree d.
    from_power = np.array([[F(comb(j,k),comb(d,k)) for k in range(d+1)]
                           for j in range(d+1)],object)
    affine = np.array([[comb(i,k)*lo**(i-k)*(hi-lo)**k if k<=i else 0
                        for i in range(d+1)] for k in range(d+1)],object)
    return integral(from_power @ affine)

def upper_coeffs(poly,box):
    a,den = integral(poly)
    for axis,(lo,hi) in enumerate(box):
        m,l = bernstein(poly.shape[axis]-1,lo,hi)
        den *= l
        a = (a.swapaxes(axis,-1) @ m.T).swapaxes(axis,-1)
    # Signed ceiling. All subsequent operations are maxima, indexing and
    # rounded averages. This guard guarantees int64 cannot overflow.
    bits = 48
    while True:
        b = (a*(1<<bits)+den-1)//den
        if abs(b).max() < (1<<61): break
        bits -= 1
        assert bits >= 24
    return b.astype(np.int64)

def split(a,axis):
    a = a.swapaxes(0,axis)
    left = np.empty_like(a)
    right = np.empty_like(a)
    left[0],right[-1] = a[0],a[-1]
    for k in range(1,len(a)):
        # Round towards positive infinity, also for negative numbers.
        a = (a[1:]+a[:-1]+1) >> 1
        left[k],right[-1-k] = a[0],a[-1]
    return left.swapaxes(0,axis),right.swapaxes(0,axis)

def check_pair(poly,box):
    todo = [(upper_coeffs(poly,[box]),0)]
    while todo:
        a,k = todo.pop()
        if a.max()<0: continue
        assert k<60 and a.min()<0, "pair check failed"
        todo.extend((b,k+1) for b in split(a,0))

def check_triples(poly,box,mask):
    det = np.zeros((3,3,3),object)
    det[0,0,0] = 1
    det[1,1,1] = 2
    det[2,0,0] = det[0,2,0] = det[0,0,2] = -1
    widths = [hi-lo for lo,hi in box]
    # Relative dyadic coordinates within the three intervals. Only compare
    # same-interval coordinates. The polynomial is symmetric within each group.
    scale = 1<<72
    todo = [(upper_coeffs(poly,box),upper_coeffs(det,box),[(0,scale)]*3,0)]
    nodes = 0
    while todo:
        a,b,coords,k = todo.pop()
        nodes += 1
        if a.max()<0 or b.max()<0: continue
        if any(mask[i]==mask[i+1] and coords[i][1]<coords[i+1][0] for i in (0,1)):
            continue
        assert k<70 and (a.min()<0 or b.min()<0), ("triple check failed",mask,coords)
        i = max(range(3),key=lambda j: widths[j]*(coords[j][1]-coords[j][0]))
        x,y = coords[i]
        m = (x+y)//2
        for aa,bb,xy in zip(split(a,i),split(b,i),[(x,m),(m,y)]):
            todo.append((aa,bb,coords[:i]+[xy]+coords[i+1:],k+1))
    print("  new edges",sum(mask),"verified boxes including parents",nodes,flush=True)

def verify(path):
    start = monotonic()
    data = json.loads(Path(path).read_text())
    n,d = data['N'],data['d']
    assert n in (41,42,43) and data['n']==5 and d in (14,16)
    old,s = F(data['s']),F(data['upper'])
    print("N",n,"old s",old,"new s",s,flush=True)
    assert -1<old<s<1
    intervals = [(F(-1),old),(old,s)]
    a = [F(v) for v in data['a']]
    assert len(a)==d and min(a)>=0
    B = matrix(data['B'],2)
    matrices = [matrix(data['F'][k],d+1-k) for k in range(d+1)]
    delta = [[F(v) for v in row] for row in data['delta']]
    assert [len(row) for row in delta]==list(range(d+1,0,-1))
    objective = 1+sum(a)+B[0,0]+matrices[0].sum()
    allowance = (n-objective)/(n-1)
    Y = kernels(matrices,delta,d)
    for i in (0,1):
        check_pair(pair_polynomial(Y,i,a,B,allowance),intervals[i])
    print("  PSD and both pair intervals passed",flush=True)
    for count in (1,2,3,0):
        mask = (1,)*count+(0,)*(3-count)
        i,j,k = mask
        poly = Y[i,j]+Y[j,k].transpose(2,0,1)+Y[k,i].transpose(1,2,0)
        poly[0,0,0] += 3*B[1,1]
        for h in (0,1):
            if mask[h]==mask[h+1]:
                assert (poly==poly.swapaxes(h,h+1)).all()
        check_triples(poly,[intervals[t] for t in mask],mask)
    print("PASS. No",n,"points on S^4 with maximum inner product <=",s,
          "in %.1f seconds"%(monotonic()-start),flush=True)
    return n,s

if __name__=="__main__":
    for path in sys.argv[1:] or [Path(__file__).with_name(str(i)+'.json') for i in (43,42,41)]:
        verify(path)
