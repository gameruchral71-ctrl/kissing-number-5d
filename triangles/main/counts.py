import numpy as np, itertools
def tri(P):
    P=np.array(P,float); n=len(P); G=P@P.T
    assert np.allclose(np.diag(G),2); off=G[~np.eye(n,dtype=bool)]
    T=0; deg=np.zeros(n,int)
    for i,j in itertools.combinations(range(n),2):
        if abs(G[i,j]+1)>1e-9: continue
        s=-(P[i]+P[j]); k=np.where(np.linalg.norm(P-s,axis=1)<1e-9)[0]
        if len(k) and k[0]>j: T+=1; deg[[i,j,k[0]]]+=1
    return n, off.max(), T, np.bincount(deg)
E=np.eye(5)
D5=[s*E[i]+t*E[j] for i,j in itertools.combinations(range(5),2) for s in(1,-1) for t in(1,-1)]
print("D5 n,maxip,T,degree-hist:",tri(D5))
D4=[np.r_[s*np.eye(4)[i]+t*np.eye(4)[j],0] for i,j in itertools.combinations(range(4),2) for s in(1,-1) for t in(1,-1)]
half=[np.array(v)/2 for v in itertools.product((1,-1),repeat=4)]
ev=[v for v in half if np.prod(np.sign(v))>0]; od=[v for v in half if np.prod(np.sign(v))<0]
L5=D4+[np.r_[v,1] for v in ev]+[np.r_[v,-1] for v in od]
print("L5 n,maxip,T,degree-hist:",tri(L5))
a,b,c,d,e=E
for th in [0.0,0.4,np.pi/4,np.pi/2]:
    D=np.cos(th)*d+np.sin(th)*e; Ee=-np.sin(th)*d+np.cos(th)*e
    P=[s*p+t*q for p,q in [(a,b),(a,c),(b,c)] for s in(1,-1) for t in(1,-1)]
    P+=[-a+s*v for v in(d,e) for s in(1,-1)]+[-b+s*v for v in(d,e) for s in(1,-1)]+[c+s*v for v in(d,e) for s in(1,-1)]
    P+=[a+s*v for v in(D,Ee) for s in(1,-1)]+[b+s*v for v in(D,Ee) for s in(1,-1)]+[-c+s*v for v in(D,Ee) for s in(1,-1)]
    r=tri(P); print("twisted36 th=%.3f n=%d maxip=%.4f T=%d deghist=%s"%(th,*r[:3],r[3]))
