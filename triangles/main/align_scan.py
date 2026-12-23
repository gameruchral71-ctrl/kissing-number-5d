# Section 3 alignment lemma: scan every frame at y compatible with x,z, check only alpha=-1 survives
import numpy as np, itertools
E=np.eye(5); a,b,c,d,e=E
x=a+b; y=-a+c; z=-b-c
def nbhd(a_,b_,vs): return [s*(-a_)+0 for s in []] or [ -a_+sg*v for v in vs for sg in (1,-1)] + [ -b_+sg*v for v in vs for sg in (1,-1)]
Yx=nbhd(a,b,[c,d,e]); assert all(abs(p@x+1)<1e-12 for p in Yx)
Px=Yx+[x]
def viol(Py):
    m=0.0
    for p in Px:
        for q in Py:
            if np.linalg.norm(p-q)<1e-9: continue
            m=max(m,p@q-1)
    return m
def frame(al,psi,phi):
    g=1+al; be=-1-al; dd=max(0.0,-(3*al+1)*(al+1))
    ap=al*a+be*b+g*c+np.sqrt(dd)*(np.cos(psi)*d+np.sin(psi)*e)
    bp=y-ap; v1=x+ap
    B=np.array([ap,bp,v1]); 
    assert np.allclose(B@B.T,np.eye(3),atol=1e-9)
    # complement basis
    Q,_=np.linalg.qr(np.column_stack([ap,bp,v1,np.random.randn(5),np.random.randn(5)]))
    w1,w2=Q[:,3],Q[:,4]
    v2=np.cos(phi)*w1+np.sin(phi)*w2; v3=-np.sin(phi)*w1+np.cos(phi)*w2
    Yy=nbhd(ap,bp,[v1,v2,v3])
    assert all(abs(q@y+1)<1e-9 for q in Yy)
    assert any(np.linalg.norm(q-x)<1e-9 for q in Yy) and any(np.linalg.norm(q-z)<1e-9 for q in Yy)
    return Yy+[y]
np.random.seed(1)
res=[]
for al in np.linspace(-1,-1/3,201):
    best=9
    for psi in np.linspace(0,2*np.pi,25):
        for phi in np.linspace(0,np.pi/2,46):
            best=min(best,viol(frame(al,psi,phi)))
    res.append((al,best))
for al,bv in res[:6]+res[6::20]+[res[-1]]: print("alpha=%.4f  min max-violation=%.5f"%(al,bv))
print("alpha=-1 exact frame viol:",viol(nbhd(-a,c,[b,d,e])+[y]))
# rotated D,E at alpha=-1
for th in [0.3,1.0]:
    D=np.cos(th)*d+np.sin(th)*e; Ee=-np.sin(th)*d+np.cos(th)*e
    print("alpha=-1 rotated th=%.1f viol:"%th,viol(nbhd(-a,c,[b,D,Ee])+[y]))
zeros=[al for al,bv in res if bv<1e-9]; print("zero-violation alphas:",zeros)
# local rate near alpha=-1
for eps in [1e-2,1e-3,1e-4]:
    al=-1+eps; best=min(viol(frame(al,psi,phi)) for psi in np.linspace(0,2*np.pi,73) for phi in np.linspace(0,np.pi/2,91))
    print("eps=%g  min viol=%.3e  ratio viol/sqrt(eps)=%.3f ratio/eps=%.3f"%(eps,best,best/np.sqrt(eps),best/eps))
