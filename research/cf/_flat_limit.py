import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_flat_limit.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.3 GB")
P("")
P("=== FLAT-SET problem: psi=0, M_f=1, K reduces to an S^2 integral ===")
P("    K[t,t'] = (1/2) int_0^pi sin(g) dg exp( 2 beta sum_i [cos t_i cos t'_i + sin t_i sin t'_i cos g] )")
P("    theta-measure = (2/pi) sin^2 t dt   (one factor per link)")
nt=24; ng=400
th=(np.arange(nt)+0.5)*np.pi/nt
eth=np.concatenate([[0],(th[:-1]+th[1:])/2,[np.pi]])
wth=np.array([ (2/np.pi)*0.5*((eth[j+1]-eth[j])-(np.sin(2*eth[j+1])-np.sin(2*eth[j]))/2) for j in range(nt)])
gw=(1-np.cos((np.arange(ng)+1)*np.pi/ng))- (1-np.cos(np.arange(ng)*np.pi/ng))
gam=(np.arange(ng)+0.5)*np.pi/ng
gw=gw*0.5
P("  #theta=%d  #gamma=%d  sum w_theta = %.10f (should be 1)  sum w_gamma = %.10f (should be 1)"%(nt,ng,wth.sum(),gw.sum()))
cg=np.cos(gam)
def flatK(beta):
    K=np.zeros((nt*nt,nt*nt))
    for i0 in range(nt):
        for i1 in range(nt):
            a=th[i0]; b=th[i1]
            expo=2*np.cos(a)*np.cos(b)+2*np.sin(a)*np.sin(b)*cg
            row=np.exp(beta*expo)
            val=row@gw
            for j0 in range(nt):
                for j1 in range(nt):
                    e2=2*np.cos(th[j0])*np.cos(th[j1])+2*np.sin(th[j0])*np.sin(th[j1])*cg
                    K[i0*nt+i1,j0*nt+j1]=np.exp(beta*np.array([2*np.cos(th[j0])*np.cos(th[j1])+2*np.sin(th[j0])*np.sin(th[j1])*np.cos(g) for g in gam]))@gw if False else 0.0
    return K
P("")
P("  NOTE: building the full flat kernel is O(N^2 * ng) with N = nt^2 = %d ; doing it vectorised."%(nt*nt))
def flatK2(beta):
    c=np.cos(th); s=np.sin(th)
    N=nt*nt
    C_i=np.outer(c,c).ravel(); S_i=np.outer(s,s).ravel()
    K=np.empty((N,N))
    for i in range(N):
        expo=2*C_i[i]+2*S_i[i]*cg          # shape (ng,)
        e=np.exp(beta*expo)                # (ng,)
        # second factor depends on j : exp(beta*(2 C_j + 2 S_j cos g))
        E=np.exp(beta*(2*C_i[:,None]+2*S_i[:,None]*cg[None,:]))   # (N,ng)
        K[i,:]=E@gw
    return K
P("")
P("%-6s %-14s %-14s %-14s %-10s"%("beta","lambda_flat","mu_flat","ratio","m_flat"))
for beta in (1.0,2.0,5.0,10.0,20.0):
    K=flatK2(beta)
    W=np.outer(wth,wth).ravel()
    A=K*W[None,:]
    # centre symmetry: theta -> pi - theta
    idx=np.arange(nt*nt)
    i0=idx//nt; i1=idx%nt
    perm=(nt-1-i0)*nt+(nt-1-i1)
    Pm=np.zeros((nt*nt,nt*nt)); Pm[np.arange(nt*nt),perm]=1.0
    def top(P):
        Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
    l0=top(0.5*(np.eye(nt*nt)+Pm)); l1=top(0.5*(np.eye(nt*nt)-Pm))
    P("%-6.1f %-14.8e %-14.8e %-14.8e %-10.6f"%(beta,l0,l1,l1/l0,-np.log(l1/l0)))
    del K,A
P("")
P("  reference: full model m(1)=0.603407, m(2)=0.154657 (CF210)")
OUT.close()
