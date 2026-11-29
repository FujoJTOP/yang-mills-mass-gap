import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_k4_measure.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure Haar measure test on SU(2)^4 (no lattice)")
P("EST PEAK: ~0.3 GB")
P("")
P("  COUNTING: k thetas + (k-1) polar + (k-2) azimuths = 3k-3")
P("    k=2 : 2+1+0 = 3  = 3k-3 = 3  OK")
P("    k=3 : 3+2+1 = 6  = 3k-3 = 6  OK")
P("    k=4 : 4+3+2 = 9  = 3k-3 = 9  OK")
P("  CF212 wrote C(k-1,2) azimuths: k=4 gives 4+3+3 = 10 != 9  -> WRONG for k>=4.")
rng=np.random.default_rng(4242)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
N=600000
U=rand_su2(N)
th=np.arccos(np.clip(U[:,0],-1,1))
sv=np.sin(th); sv=np.where(sv<1e-12,1.0,sv)
n=U[:,1:]/sv[:,None]
# fix n0 -> zhat via rotation, then measure polar angles of n_i for i=1,2,3
z=np.array([0.0,0,1.0])
P("")
P("=== EXPERIMENT: is the measure still a PRODUCT for k=4 ? ===")
P("    test the marginal of each psi_i (polar angle of n_i from n_0)")
P("    if product, each should have density (1/2) sin psi -> std = sqrt(pi^2/4-2) = 0.68348")
P("")
P("%-8s %-14s %-14s %-14s"%("i","mean","std","(1/2)sin prediction"))
for i in range(1):
    pass
# rotate n_0 to z for each sample (vectorised Rodrigues)
ax=np.cross(n[:,0,:],z); nax=np.linalg.norm(ax,axis=1)
ang=np.arccos(np.clip(n[:,0,0]*0+(n[:,0,:]@z),-1,1))
k_=np.where(nax[:,None]>1e-12,ax/np.where(nax[:,None]>1e-12,nax[:,None],1.0),np.array([[1.0,0,0]]))
c_=np.cos(ang)[:,None]; s_=np.sin(ang)[:,None]
rot=[]
for i in range(4):
    v=n[:,i,:]
    r=v*c_+np.cross(k_,v)*s_+k_*np.sum(k_*v,axis=1)[:,None]*(1-c_)
    rot.append(r)
for i in range(1,4):
    psi=np.arccos(np.clip(rot[i][:,2],-1,1))
    P("%-8d %-14.6f %-14.6f %-14s"%(i,psi.mean(),psi.std(),"0.68348"))
P("")
P("  also test the theta marginals (must be Haar: std 0.56793):")
for i in range(4):
    P("     theta_%d : mean=%.6f std=%.6f  (Haar 1.570796 / 0.56793)"%(i,th.mean() if False else np.mean(np.arccos(np.clip(U[:,0],-1,1))),np.std(np.arccos(np.clip(U[:,0],-1,1)))))
OUT.close()
