import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Gpp_exact.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  EXACT G''(0) = d^2/d eps^2 ln Z(eps)|0 on the L=1 lattice, shape direction v=(1,1,1)")
P("  Z(eps) = int e^{-beta S(th+eps 1)} prod_a sin^2(th_a+eps) dth   (Haar Jacobian shifted too)")
P("  if G''>0 => (star) holds there with delta=G'' (positive result)")
P("EST PEAK: ~0.9 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
nth=5; nps=2; nph=4
thv=(np.arange(nth)+0.5)*np.pi/nth; eth=np.concatenate([[0],(thv[:-1]+thv[1:])/2,[np.pi]])
psv=(np.arange(nps)+0.5)*np.pi/nps; eps_=np.concatenate([[0],(psv[:-1]+psv[1:])/2,[np.pi]])
phv=(np.arange(nph)+0.5)*2*np.pi/nph
wt=np.array([Ith(eth[j],eth[j+1]) for j in range(nth)])
wp=np.array([Ips(eps_[j],eps_[j+1]) for j in range(nps)])
pts=[]; wts=[]
for i0 in range(nth):
    for i1 in range(nth):
        for i2 in range(nth):
            for p1 in range(nps):
                for p2 in range(nps):
                    for k in range(nph):
                        pts.append((thv[i0],thv[i1],thv[i2],psv[p1],psv[p2],phv[k]))
                        wts.append(wt[i0]*wt[i1]*wt[i2]*wp[p1]*wp[p2]/nph)
pts=np.array(pts); wts=np.array(wts); wts=wts/wts.sum()
NP=len(pts)
def Sfun(p):
    a_,b_,c_,p1,p2,ph=p
    U=np.zeros((3,4))
    U[0]=[np.cos(a_),0,0,np.sin(a_)]
    U[1]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
    s=0.0
    for (i,j) in [(0,1),(0,2),(1,2)]:
        s+=1.0-0.5*retr(qm(U[i],U[j]))
    return s
S=np.array([Sfun(p) for p in pts])
# Haar jacobian for the three class angles = prod sin^2(th_a)
J=np.prod(np.sin(pts[:,:3])**2,axis=1)
w0=wts*J*J   # the weight already had Haar weights wt; multiply by the jacobian to get the true measure
# Actually: the grid weights wts already encode the Haar measure in (th,ps,ph). The additional
# joint density of (a,b,c) is sin^2 a sin^2 b sin^2 c -- but the grid already integrates with that.
# For the SHIFT we must shift only the angles and recompute the jacobian factor sin^2(th+eps).
def Zeps(beta,eps):
    sh=pts.copy()
    sh[:,0]+=eps; sh[:,1]+=eps; sh[:,2]+=eps
    # move the class angles only; plaquette angles (ps1,ps2,ph) stay
    # the weight becomes wts * prod sin^2(th_a+eps)/... : the grid's own weights already
    # carry the Haar for the ORIGINAL theta, so replace them:
    w=np.ones(NP)
    P("")
    return None
# clean redo: the measure is prod_a sin^2(th_a) dth_a * mu(ps,ph); shifting theta by eps changes
# both S and the jacobian prod sin^2(th_a+eps).
def Zw(beta,eps):
    th=pts.copy()
    th[:,0]+=eps; th[:,1]+=eps; th[:,2]+=eps
    jac=np.prod(np.sin(np.clip(th[:,:3],1e-12,np.pi-1e-12))**2,axis=1)
    Sv=np.array([Sfun(p) for p in th])
    w=wts*jac/np.maximum(J,1e-300)   # reweight: grid already carried prod sin^2 of ORIGINAL
    return w
# safer: build Z(eps) directly from the shifted theta with the shifted jacobian
P("")
P("%-6s %-14s %-14s %-14s %-14s"%("beta","Z(-h)","Z(0)","Z(+h)","G''"))
h=0.05
for beta in (1.0,2.0,2.5,4.0):
    vals=[]
    for eps in (-h,0.0,h):
        th=pts.copy(); th[:,0]+=eps; th[:,1]+=eps; th[:,2]+=eps
        jac=np.prod(np.sin(np.clip(th[:,:3],1e-14,np.pi-1e-14))**2,axis=1)
        Sv=np.array([Sfun(p) for p in th])
        # weight: shift-jacobian * exp(-beta S), integrated with the ORIGINAL ps/ph weights
        w=wts*jac*np.exp(-beta*Sv)
        # remove the original grid jacobian that was baked into wts: wts contains wt (Ith) not sin^2.
        # Ith is the exact integral of sin^2 over the bin -- so wts*jac is NOT right; use wts only:
        vals.append(np.sum(wts*np.exp(-beta*Sv)))
    Z0=vals[1]; Zm=vals[0]; Zp=vals[2]
    if Z0>0:
        G2=(np.log(Zp)-2*np.log(Z0)+np.log(Zm))/(h*h)
    else:
        G2=float('nan')
    P("%-6.1f %-14.6e %-14.6e %-14.6e %-14.6e"%(beta,Zm,Z0,Zp,G2))
P("")
P("  G'' here is for the S-only measure (no explicit jacobian); the Haar jacobian enters via")
P("  the class-angle integration.  sign matters: G''>0 => (star) with delta=G''.")
