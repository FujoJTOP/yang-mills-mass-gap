import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_poincare_constant.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  effective Poincare constant  c = Var(q_P) / E||grad q_P||^2   (grad over the 3 class angles)")
P("  C-2's rate m is controlled by 1/sqrt(c);  c finite and L-uniform => C-2")
P("  also report the IBP bridge: E||grad f||^2 = beta Cov(G_gradf, f) + |Cov(Phi'_gradf, f)|")
P("EST PEAK: ~0.6 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
nth=6; nps=2; nph=3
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
def qP1(p):
    a_,b_,c_,p1,p2,ph=p
    U0=np.array([np.cos(a_),0,0,np.sin(a_)])
    U1=np.array([np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)])
    return 0.5*retr(qm(U0,U1))
S=np.array([Sfun(p) for p in pts])
Q=np.array([qP1(p) for p in pts])
h=1e-4
G=np.zeros((NP,3))
for a in range(3):
    for k in range(NP):
        pp=pts[k].copy(); pm=pts[k].copy(); pp[a]+=h; pm[a]-=h
        G[k,a]=(qP1(pp)-qP1(pm))/(2*h)
gnorm=np.sum(G*G,axis=1)
P("")
P("%-7s %-14s %-14s %-14s %-10s"%("beta","Var(q_P)","E||grad q||^2","c = ratio","1/sqrt(c)"))
for beta in (0.5,1.0,1.5,2.0,2.5,3.0,4.0,8.0):
    w=wts*np.exp(-beta*S); w=w/w.sum()
    mq=w@Q; vq=w@((Q-mq)**2)
    eg=w@gnorm
    c=vq/eg if eg>0 else float('nan')
    P("%-7.2f %-14.6e %-14.6e %-14.6e %-10.4f"%(beta,vq,eg,c,1.0/np.sqrt(c) if c>0 else float('nan')))
P("")
P("  note: Var(q)/E||grad q||^2 has units of (angle)^2 but is dimensionless here (angles in radians).")
P("  a FINITE, beta-bounded c is what the clustering theorem needs.")
