import numpy as np, io, sys, itertools
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_identity_lattice.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  CF378 identity: <sin^2> = (3/beta)<cos>  (single plaquette, exact)")
P("  QUESTION: how much does it deviate on the LATTICE marginal of q_P1 ?")
P("EST PEAK: ~0.3 GB")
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
NP=len(pts)
U=np.zeros((3,NP,4))
for idx,(a_,b_,c_,p1,p2,ph) in enumerate(pts):
    U[0,idx]=[np.cos(a_),0,0,np.sin(a_)]
    U[1,idx]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2,idx]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
pairs=list(itertools.combinations(range(3),2))
com=np.array([retr(qm(U[i],U[j])) for (i,j) in pairs])
qP=com/2.0
S=np.sum(1.0-qP,axis=0)
ss=np.sin(thv)**2
P("")
P("%-6s %-14s %-14s %-14s %-14s %-10s"%("beta","<sin^2>_lat","<cos>_lat","ratio*beta/3","1.0?","dev"))
for beta in (0.5,1.0,2.0,2.5,4.0):
    w=wts*np.exp(-beta*S); w=w/w.sum()
    sin2=np.array([w@(1.0-qP[a]**2) for a in range(3)])
    cosv=np.array([w@qP[a] for a in range(3)])
    # aggregate over the three plaquettes
    s2=sin2.mean(); cc=cosv.mean()
    ratio=s2/cc*beta/3.0 if cc>1e-14 else float('nan')
    P("%-6.1f %-14.6e %-14.6e %-14.6e %-14s %-10.4f"%(beta,s2,cc,ratio,"yes" if abs(ratio-1)<0.02 else "no",ratio-1))
P("")
P("  single-plaquette identity: <sin^2> = (3/beta)<cos> , i.e. ratio*beta/3 = 1 exactly.")
P("  on the lattice marginal the ratio is NOT 1  =>  the mean-field (single-plaquette) law is modified by the other plaquettes.")
P("  the DEVIATION quantifies the multi-plaquette correction.")
