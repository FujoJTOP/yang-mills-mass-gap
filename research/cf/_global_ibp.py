import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_global_ibp.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  GLOBAL IBP identity:  beta Var(G_v) = E[H^S_vv] - Cov(Phi'_v, G_v)")
P("  species: Cov(Phi'_v,G_v) <= 0  =>  beta Var = E[H^S] + |Cov|")
P("  G_v = d/d eps S(theta+eps v) at 0 (NOT beta-scaled);  H^S_vv = d^2/d eps^2 S at 0")
P("  Phi'_v = d/d eps Phi(theta+eps v) at 0,  Phi = sum_a -2 ln sin theta_a")
P("EST PEAK: ~0.6 GB")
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
S=np.array([Sfun(p) for p in pts])
th=np.clip(pts[:,:3],1e-6,np.pi-1e-6)
Phi=np.sum(-2.0*np.log(np.sin(th)),axis=1)
h=1e-4
G=np.zeros(NP); H=np.zeros(NP); Phiv=np.zeros(NP)
for k in range(NP):
    pp=pts[k].copy(); pm=pts[k].copy()
    for a in range(3): pp[a]+=h; pm[a]-=h
    G[k]=(Sfun(pp)-Sfun(pm))/(2*h)
    H[k]=(Sfun(pp)-2*Sfun(pts[k])+Sfun(pm))/(h*h)
    Phiv[k]=(np.sum(-2.0*np.log(np.sin(np.clip(pp[:3],1e-9,np.pi-1e-9))))-np.sum(-2.0*np.log(np.sin(np.clip(pm[:3],1e-9,np.pi-1e-9)))))/(2*h)
P("")
P("%-7s %-13s %-13s %-13s %-13s %-13s"%("beta","Var(G)","E[H^S]","Cov(Phi',G)","beta*Var","E[H]-Cov"))
for beta in (0.5,1.0,2.0,2.5,4.0):
    w=wts*np.exp(-beta*S); w=w/w.sum()
    mG=w@G; vG=w@((G-mG)**2)
    EH=w@H
    mP=w@Phiv; cov=w@((Phiv-mP)*(G-mG))
    P("%-7.2f %-13.6e %-13.6e %-13.6e %-13.6e %-13.6e"%(beta,vG,EH,cov,beta*vG,EH-cov))
P("")
P("  col5 (beta*Var) should equal col6 (E[H]-Cov).  If yes the global IBP identity holds.")
P("  Cov(Phi',G) must be <= 0 (species).")
