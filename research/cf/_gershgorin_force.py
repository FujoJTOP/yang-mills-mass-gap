import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_gershgorin_force.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  (star) needs Var(G_v) with G_v = -sum_P v_P grad q_P")
P("  KEY QUESTION: is the GRADIENT covariance C_ab^{PQ} = Cov(d_a q_P, d_a q_Q) DIAGONALLY DOMINANT ?")
P("  if theta = max_Q sum_{P!=Q}|C^{PQ}|/C^{QQ} < 1  =>  Gershgorin  =>  Var(G_v) >= (1-theta) sum_P v_P^2 Var(grad q_P)")
P("EST PEAK: ~0.6 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
nth=4; nps=2; nph=3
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
NP=len(pts); P("  grid NP=%d"%NP)
def build(p):
    a_,b_,c_,p1,p2,ph=p
    U=np.zeros((3,4))
    U[0]=[np.cos(a_),0,0,np.sin(a_)]
    U[1]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
    return U
def qs(p):
    U=build(p)
    out=np.zeros(3)
    for idx,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        out[idx]=0.5*retr(qm(U[i],U[j]))
    return out
# derivative wrt the 3 angles a,b,c (indices 0,1,2), via central finite differences
h=1e-5
QP=np.array([qs(p) for p in pts])          # (NP,3)
DQ=np.zeros((NP,3,3))                      # d_a q_P
names=["a","b","c"]
for a in range(3):
    for k in range(NP):
        pp=pts[k].copy(); pm=pts[k].copy()
        pp[a]+=h; pm[a]-=h
        DQ[k,a,:]=(qs(pp)-qs(pm))/(2*h)
P("")
P("%-6s %-10s %-14s %-14s %-14s %-10s"%("beta","angle","C_Q1Q1","C_Q1Q2","theta","(1-theta)"))
for beta in (1.0,1.5,2.0,4.0):
    w=wts.copy()
    S=np.zeros(NP)
    for k in range(NP):
        S[k]=np.sum(1.0-QP[k])
    w=w*w
    w=wts*np.exp(-beta*S); w=w/w.sum()
    # covariance matrices for each angle
    for a in range(3):
        d=DQ[:,a,:]
        m=np.array([w@d[:,P_] for P_ in range(3)])
        C=np.zeros((3,3))
        for P_ in range(3):
            for Q_ in range(3):
                C[P_,Q_]=w@((d[:,P_]-m[P_])*(d[:,Q_]-m[Q_]))
        theta=max(sum(abs(C[P_,Q_]) for Q_ in range(3) if Q_!=P_)/max(C[P_,P_],1e-300) for P_ in range(3))
        P("%-6.1f %-10s %-14.6e %-14.6e %-14.6e %-10.4f"%(beta,names[a],C[0,0],C[0,1],theta,1-theta))
P("")
P("  theta < 1  =>  Gershgorin  =>  the force variance is bounded below by (1-theta) times its diagonal part")
P("  => (star) reduces to a PER-PLAQUETTE inequality with explicit (1-theta) correction")
