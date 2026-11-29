import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_theta_vs_nplaq.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  does theta DECREASE when more plaquettes are coupled ?")
P("  model A: 2 plaquettes (0,1),(0,2)   ;   model B: 3 plaquettes (L=1)")
P("  if theta(B) <= theta(A) then adding plaquettes does not increase theta  =>  supports theta(L) <= theta(1)")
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
def qs(p,active):
    a_,b_,c_,p1,p2,ph=p
    U=np.zeros((3,4))
    U[0]=[np.cos(a_),0,0,np.sin(a_)]
    U[1]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
    pairs=[(0,1),(0,2),(1,2)]
    out=np.zeros(3)
    for idx in active:
        i,j=pairs[idx]
        out[idx]=0.5*retr(qm(U[i],U[j]))
    return out
h=1e-5
P("")
P("%-6s %-8s %-14s %-14s %-14s %-10s"%("beta","model","C_P1P1","C_P1P2","theta","n_eff"))
for beta in (1.0,2.5,4.0):
    for label,active in (("2plaq",[0,1]),("3plaq",[0,1,2])):
        QPa=np.array([qs(p,active) for p in pts])
        Sa=np.sum([1.0-QPa[:,idx] for idx in active],axis=0)
        w=wts*np.exp(-beta*Sa); w=w/w.sum()
        # derivative wrt angle a (index 0) of the ACTIVE plaquettes
        D=np.zeros((NP,3))
        for k in range(NP):
            pp=pts[k].copy(); pm=pts[k].copy(); pp[0]+=h; pm[0]-=h
            D[k]=(qs(pp,active)-qs(pm,active))/(2*h)
        idxs=active
        m=np.array([w@D[:,i] for i in idxs])
        C={}
        for ii,i in enumerate(idxs):
            for jj,j in enumerate(idxs):
                C[(i,j)]=w@((D[:,i]-m[ii])*(D[:,j]-m[jj]))
        # P1 = first active
        p0=idxs[0]
        num=sum(abs(C[(p0,j)]) for j in idxs if j!=p0)
        den=max(C[(p0,p0)],1e-300)
        theta=num/den
        offs=[abs(C[(p0,j)]) for j in idxs if j!=p0]
        n_eff=(sum(offs)/max(offs)) if max(offs)>0 else 0.0
        P("%-6.1f %-8s %-14.6e %-14.6e %-14.6e %-10.3f"%(beta,label,C[(p0,p0)],C[(p0,idxs[1])],theta,n_eff))
P("")
P("  if theta(3plaq) <= theta(2plaq)  =>  adding plaquettes does not increase theta.")
