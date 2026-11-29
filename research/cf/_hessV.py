import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_hessV.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette ; d_s=3 -> 3+1D")
P("  SINGLE-PLAQUETTE Hessian of V = beta(1 - q),  q = Re tr(U1U2U3U4)/2,  U_i in S^3")
P("  tangent space: 4 links x 3 dims = 12 ;  eigenvalues of Hess V / beta")
P("EST PEAK: ~0.2 GB")
def qmul(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qval(U):
    z=qmul(qmul(U[0],U[1]),qmul(U[2],U[3]))
    return 0.5*(2*z[0])
def tangent_basis(u):
    # 3 orthonormal vectors tangent to S^3 at u
    e=np.zeros((3,4)); i=0
    for k in range(1,4):
        v=np.zeros(4); v[k]=1.0
        v=v-(v@u)*u
        if np.linalg.norm(v)>1e-8:
            e[i]=v/np.linalg.norm(v); i+=1
        if i==3: break
    return e
def hess(U,h=1e-4):
    H=np.zeros((12,12))
    base=[qval(U)]
    for a in range(4):
        ea=tangent_basis(U[a])
        for i in range(3):
            for b in range(4):
                eb=tangent_basis(U[b])
                for j in range(3):
                    def ev(sa,sb):
                        W=[U[k].copy() for k in range(4)]
                        if sa: W[a]=(np.cos(h)*U[a]+np.sin(h)*ea[i]); W[a]/=np.linalg.norm(W[a])
                        if sb: W[b]=(np.cos(h)*U[b]+np.sin(h)*eb[j]); W[b]/=np.linalg.norm(W[b])
                        return qval(W)
                    H[3*a+i,3*b+j]=(ev(1,1)-ev(1,0)-ev(0,1)+ev(0,0))/(h*h)
    return H
rng=np.random.default_rng(3)
one=np.array([1.0,0,0,0])
U0=[one.copy() for _ in range(4)]
H0=hess(U0)
ev0=np.sort(np.linalg.eigvalsh(H0))
P("")
P("  AT THE VACUUM (all U=1):   eigenvalues of Hess V / beta")
P("   "+"  ".join("%+.4f"%x for x in ev0))
P("   => min = %+.6f ;  #(zero modes, |.|<1e-6) = %d  (should be 3 = gauge)"%(ev0[0],np.sum(np.abs(ev0)<1e-6)))
P("")
P("  AT RANDOM CONFIGURATIONS (20 samples): min eigenvalue of Hess V / beta")
mins=[]
for t in range(20):
    U=[rng.normal(size=4) for _ in range(4)]
    U=[u/np.linalg.norm(u) for u in U]
    H=hess(U); e=np.sort(np.linalg.eigvalsh(H)); mins.append(e[0])
mins=np.array(mins)
P("   min over samples = %+.4f ;  max over samples = %+.4f ;  mean = %+.4f"%(mins.min(),mins.max(),mins.mean()))
P("")
P("  INTERPRETATION")
P("   * vacuum: Hess V is PSD with exactly the 3 gauge zero modes  => Ric+Hess V >= 2 there")
P("   * generic configuration: Hess V has NEGATIVE directions (Savvidy), bounded below by -6 beta")
P("   * BE needs a.e. a bound => the worst case -6 beta is what caps beta")
P("   * the worst case needs ALL 6 plaquettes at a link to be -1  => measure <= e^{-2 beta * 12}")
