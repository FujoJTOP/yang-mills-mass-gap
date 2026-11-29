import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sgl_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  (SGL) TEST: is R = m^4 / <deficit> beta-independent ?  ((SGL): m^4 >= kappa <(1/4)tr F^2>)")
P("  lattice: <(1/4)tr F^2> <-> <deficit> = <(1/3) sum_P (1 - (1/2)Re tr U_P)>")
P("EST PEAK: ~0.6 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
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
coms={}
for (i,j) in itertools.combinations(range(3),2):
    coms[(i,j)]=retr(qm(U[i],U[j]))
def deficit(com):
    # 1 - (1/2) Re tr U_P  with Re tr = com
    return 1.0-0.5*com
# average deficit with weight e^{-beta S}, S = sum_P (1-(1/2)Re tr) = sum deficit
Ssum=np.zeros(NP)
for (i,j),com in coms.items():
    Ssum+=deficit(com)
avg_def=Ssum/3.0   # (1/3) sum_P deficit  <-> <(1/4)tr F^2>
P("")
P("%-6s %-16s %-16s %-14s %-14s"%("beta","<deficit>","m","m^4","R=m^4/<def>"))
mvals={1.0:0.310272,2.0:0.02570674,4.0:1.663968e-4,6.0:1.901536e-6,8.0:1.498860e-8}
for beta in (1.0,2.0,4.0,6.0,8.0):
    w=np.exp(-beta*Ssum); w=w/w.sum()
    d=float(w@avg_def)
    m=mvals[beta]
    P("%-6.1f %-16.8e %-16.8e %-14.6e %-14.6e"%(beta,d,m,m**4,m**4/d))
P("")
P("  (SGL) would hold if m^4/<def> is beta-INDEPENDENT (then kappa = that constant)")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
