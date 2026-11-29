import numpy as np, io, sys, time, itertools
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_31d_fine.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL=3, plaq=3, tp=3 => TRUE 3+1D")
P("  FINE GRID: n_theta=5, n_psi=3, n_phi=5 => 5^3 * 3^2 * 5 = 5625 points")
P("  TEST: is m_pureK monotone and close to N_L|l n(c2/c1)| ?  And what is the full m ?")
t0=time.time()
P("EST PEAK: ~1.5 GB (K is 5625^2*8 = 253 MB)")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rand_su2(rng,n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
nth=5; nps=3; nph=5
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
NP=len(pts); P("  grid %d points (nth=%d nps=%d nph=%d)"%(NP,nth,nps,nph))
U=np.zeros((3,NP,4))
for idx,(a_,b_,c_,p1,p2,ph) in enumerate(pts):
    U[0,idx]=[np.cos(a_),0,0,np.sin(a_)]
    U[1,idx]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2,idx]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
Vc=[qc(U[i]) for i in range(3)]
S=np.zeros(NP)
for (i,j) in itertools.combinations(range(3),2):
    a=2*U[i][:,0]; b=2*U[j][:,0]; c=retr(qm(U[i],U[j]))
    S+=1.0-rc(a,b,c)/2.0
P("  S range [%.4f, %.4f]"%(S.min(),S.max()))
NW=100
rng=np.random.default_rng(101)
W=rand_su2(rng,NW); WI=qc(W)
B=[np.array([qm(qm(W,U[i][k]),WI) for k in range(NP)]) for i in range(3)]
P("  precompute %.0fs"%(time.time()-t0))
sw=np.sqrt(wts)
P("")
P("%-6s %-16s %-16s %-14s %-14s %-14s"%("beta","lambda0","lambda1","m_full","m_pureK","prediction"))
for beta in (1.0,2.0,4.0,8.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NW,NP))
        for l in range(3):
            acc+=retr(qm(B[l][k][:,None,:],Vc[l][None,:,:]))
        K[k,:]=np.mean(np.exp(beta*acc),axis=0)
        if k%1000==0: P("     beta=%.1f row %d/%d [%.0fs]"%(beta,k,NP,time.time()-t0))
    K=0.5*(K+K.T)
    As=sw[:,None]*K*sw[None,:]; As=0.5*(As+As.T)
    evk=np.linalg.eigvalsh(As)[::-1]; mk=-np.log(evk[1]/evk[0])
    Mf=np.exp(-beta/2.0*S)
    Af=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; Af=0.5*(Af+Af.T)
    evf=np.linalg.eigvalsh(Af)[::-1]; mf=-np.log(evf[1]/evf[0])
    c1=(2*1/beta)*iv(1,2*beta); c2=(2*2/beta)*iv(2,2*beta)
    P("%-6.2f %-16.6e %-16.6e %-14.6e %-14.6f %-14.6f"%(beta,evf[0],evf[1],mf,mk,3*abs(np.log(c2/c1))))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
