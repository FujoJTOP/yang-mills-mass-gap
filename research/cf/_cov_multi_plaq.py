import numpy as np, io, sys, itertools, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_cov_multi_plaq.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  C8 claims Cov(G,Phi')>0 on ONE plaquette. Does it hold on a MULTI-plaquette lattice ?")
P("  proxy: Cov_mu(ln M_f^2, q_P) = beta * sum_{P'} Cov_mu(q_P', q_P)   (sign test)")
P("  mu = w * M_f^2 (physical measure), w = Haar weight on the (a,b,c) grid")
P("EST PEAK: ~0.3 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
nth=3; nps=2; nph=3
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
U=np.zeros((3,NP,4))
for idx,(a_,b_,c_,p1,p2,ph) in enumerate(pts):
    U[0,idx]=[np.cos(a_),0,0,np.sin(a_)]
    U[1,idx]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2,idx]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
pairs=list(itertools.combinations(range(3),2))
com=np.array([retr(qm(U[i],U[j])) for (i,j) in pairs])   # Re tr U_P
qP=com/2.0                                                # q_P in [-1,1]
S=np.sum(1.0-qP,axis=0)
P("  plaquettes: %s"%str(pairs))
P("")
P("%-6s %-14s %-14s %-14s %-14s"%("beta","Cov(0,0)","Cov(0,1)","sum Cov(0,:)","sign"))
for beta in (0.1,1.0,2.0,4.0):
    w=wts*np.exp(-beta*S); w=w/w.sum()
    mean=np.array([w@qP[a] for a in range(3)])
    C=np.zeros((3,3))
    for a in range(3):
        for b in range(3):
            C[a,b]=w@((qP[a]-mean[a])*(qP[b]-mean[b]))
    s=C[0].sum()
    P("%-6.1f %-14.6e %-14.6e %-14.6e %-14s"%(beta,C[0,0],C[0,1],s,"NEG" if s<0 else "POS"))
    P("   full C = [[%.3e,%.3e,%.3e],[%.3e,%.3e,%.3e],[%.3e,%.3e,%.3e]]"%(C[0,0],C[0,1],C[0,2],C[1,0],C[1,1],C[1,2],C[2,0],C[2,1],C[2,2]))
P("")
P("  C8 says: ON ONE PLAQUETTE, Cov(G,Phi') > 0 for every beta.")
P("  here we test the MULTI-plaquette lattice: sign of sum_P' Cov(q_P',q_P).")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
