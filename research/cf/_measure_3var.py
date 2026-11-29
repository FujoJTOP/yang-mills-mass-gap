import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_measure_3var.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=d_s*L^d_s=3 ; plaq=C(3,2)*L^3=3 ; tp=3  => TRUE 3+1D")
P("EST PEAK: ~0.3 GB")
rng=np.random.default_rng(11)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
N=800000
U=[rand_su2(N) for _ in range(3)]
th=[np.arccos(np.clip(u[:,0],-1,1)) for u in U]
n=[]
for u,t in zip(U,th):
    s=np.sin(t); s=np.where(s<1e-12,1.0,s)
    n.append(u[:,1:]/s[:,None])
# rotate so that n[0] -> zhat ; rotation axis = n0 x zhat , angle = angle(n0,zhat)
z=np.array([0.0,0,1.0])
ax=np.cross(n[0],z); nax=np.linalg.norm(ax,axis=1)
ang=np.arccos(np.clip(n[0]@z,-1,1))
# Rodrigues for each sample (vectorised)
def rot(v,axis,angle):
    # v,axis (N,3)
    k=np.where(nax[:,None]>1e-12, axis/np.where(nax[:,None]>1e-12,nax[:,None],1.0), np.array([[1.0,0,0]]))
    c=np.cos(angle)[:,None]; s=np.sin(angle)[:,None]
    return v*c+np.cross(k,v)*s+k*np.sum(k*v,axis=1)[:,None]*(1-c)
n1=rot(n[1],ax,ang); n2=rot(n[2],ax,ang)
psi01=np.arccos(np.clip(n1[:,2],-1,1)); psi02=np.arccos(np.clip(n2[:,2],-1,1))
phi=np.arctan2(n2[:,1],n2[:,0])-np.arctan2(n1[:,1],n1[:,0]); phi=(phi+2*np.pi)%(2*np.pi)
P("  sampled %d triples ; parameters (theta0,theta1,theta2,psi01,psi02,phi)"%N)
P("")
P("  marginal means / std  (uniform on [0,a] would give mean a/2, std a/sqrt(12)):")
for nm,v,a in [("theta0",th[0],np.pi),("theta1",th[1],np.pi),("theta2",th[2],np.pi),
               ("psi01",psi01,np.pi),("psi02",psi02,np.pi)]:
    P("     %-7s mean=%.6f (unif %.6f)  std=%.6f (unif %.6f)  ratio std=%.4f"%(
        nm,v.mean(),a/2,v.std(),a/np.sqrt(12),v.std()/(a/np.sqrt(12))))
P("     %-7s mean=%.6f (unif %.6f)  std=%.6f (unif %.6f)  ratio std=%.4f"%(
    "phi",phi.mean(),np.pi,phi.std(),2*np.pi/np.sqrt(12),phi.std()/(2*np.pi/np.sqrt(12))))
P("")
P("  => if all 'ratio std' are ~1 the measure is FLAT in these 6 parameters.")
P("  compare with the 2-variable case (CF204) where the measure in (a,b,c) was exactly flat.")
OUT.close()
