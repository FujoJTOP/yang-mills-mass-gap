import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_var_sum_vs_diag.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  (star) LHS = Var(sum_P v_P d_a q_P) for v=(1,1,1)")
P("  compare with the DIAGONAL sum  sum_P Var(d_a q_P)")
P("  ratio ~ 1  =>  cross terms small  =>  CF376 reduction holds WITHOUT Gershgorin")
P("EST PEAK: ~0.8 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
nth=5; nps=2; nph=3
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
def qs(p):
    a_,b_,c_,p1,p2,ph=p
    U=np.zeros((3,4))
    U[0]=[np.cos(a_),0,0,np.sin(a_)]
    U[1]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
    return np.array([0.5*retr(qm(U[i],U[j])) for (i,j) in [(0,1),(0,2),(1,2)]])
h=1e-5
QP=np.array([qs(p) for p in pts])
S=np.sum(1.0-QP,axis=1)
P("")
P("%-6s %-5s %-14s %-14s %-14s %-10s"%("beta","angle","Var(sum)","sum Var","ratio","excess"))
for beta in (1.0,2.0,2.5,4.0):
    w=wts*np.exp(-beta*S); w=w/w.sum()
    for a in range(3):
        D=np.zeros((NP,3))
        for k in range(NP):
            pp=pts[k].copy(); pm=pts[k].copy(); pp[a]+=h; pm[a]-=h
            D[k]=(qs(pp)-qs(pm))/(2*h)
        X=D.sum(axis=1)
        mX=w@X
        var_sum=w@((X-mX)**2)
        var_diag=0.0
        for P_ in range(3):
            m=w@D[:,P_]
            var_diag+=w@((D[:,P_]-m)**2)
        ratio=var_sum/var_diag if var_diag>0 else float('nan')
        P("%-6.1f %-5d %-14.6e %-14.6e %-14.6f %-10s"%(beta,a,var_sum,var_diag,ratio,"OK" if ratio<=1.3 else "LARGE"))
P("")
P("  if ratio <= ~1.1 the diagonal dominates and the single-plaquette inequality controls (star).")
