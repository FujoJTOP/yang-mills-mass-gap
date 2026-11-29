import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_k4_azimuth.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure Haar measure test on SU(2)^4 (no lattice)")
P("EST PEAK: ~0.4 GB")
P("")
P("  k=4: the (k-2)=2 azimuths are phi_2 - phi_4 and phi_3 - phi_4 (relative to n_4, after fixing n_1->z).")
P("  question: are they uniform AND independent?  (a product measure needs both)")
rng=np.random.default_rng(909)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
N=400000
U=[rand_su2(N) for _ in range(4)]
th=[np.arccos(np.clip(U[i][:,0],-1,1)) for i in range(4)]
nn=[]
for i in range(4):
    s=np.sin(th[i]); s=np.where(s<1e-12,1.0,s)
    nn.append(U[i][:,1:]/s[:,None])
z=np.array([0.0,0,1.0])
ax=np.cross(nn[0],z); nax=np.linalg.norm(ax,axis=1)
ang=np.arccos(np.clip(nn[0]@z,-1,1))
k_=np.where(nax[:,None]>1e-12,ax/np.where(nax[:,None]>1e-12,nax[:,None],1.0),np.array([[1.0,0,0]]))
c_=np.cos(ang)[:,None]; s_=np.sin(ang)[:,None]
rot=[]
for i in range(4):
    v=nn[i]
    rot.append(v*c_+np.cross(k_,v)*s_+k_*np.sum(k_*v,axis=1)[:,None]*(1-c_))
phi=[np.arctan2(rot[i][:,1],rot[i][:,0]) for i in range(4)]
d2=(phi[1]-phi[3])%(2*np.pi); d3=(phi[2]-phi[3])%(2*np.pi)
P("")
P("  phi_2-phi_4 : mean=%.6f (uniform: 3.141593) std=%.6f (uniform: 1.813799) ratio=%.5f"%(d2.mean(),d2.std(),d2.std()/1.813799))
P("  phi_3-phi_4 : mean=%.6f std=%.6f ratio=%.5f"%(d3.mean(),d3.std(),d3.std()/1.813799))
P("")
P("  correlation between the two relative azimuths:")
P("     Pearson r = %.6f"%np.corrcoef(d2,d3)[0,1])
P("     cos of the difference vs cos of each: <cos(d2-d3)> = %.6f (independent => 0)"%np.mean(np.cos(d2-d3)))
P("     <cos d2 * cos d3> = %.6f ; <cos d2><cos d3> = %.6f"%(np.mean(np.cos(d2)*np.cos(d3)),np.mean(np.cos(d2))*np.mean(np.cos(d3))))
P("")
P("  => if r != 0 the two azimuths are NOT independent => the product measure fails for k=4.")
OUT.close()
