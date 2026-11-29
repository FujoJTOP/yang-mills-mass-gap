import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_k4_measure2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure Haar measure test on SU(2)^4 (no lattice)")
P("EST PEAK: ~0.4 GB")
P("")
P("  COUNTING: k thetas + (k-1) polar + (k-2) azimuths = 3k-3   (CF212 used C(k-1,2): wrong for k>=4)")
rng=np.random.default_rng(4242)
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
P("  theta marginals (Haar: mean 1.570796, std 0.56793):")
for i in range(4):
    P("     theta_%d : mean=%.6f std=%.6f"%(i,th[i].mean(),th[i].std()))
P("")
P("=== psi_i = angle(n_i, n_0) marginals ; (1/2)sin psi predicts std 0.68348 ===")
for i in range(1,4):
    cg=np.clip(np.sum(nn[i]*nn[0],axis=1),-1,1)
    psi=np.arccos(cg)
    P("     psi_%d : mean=%.6f std=%.6f   (prediction 1.570796 / 0.68348)  ratio=%.4f"%(i,psi.mean(),psi.std(),psi.std()/0.68348))
P("")
P("=== reference: k=3 case (CF212 verified) ===")
cg=np.clip(np.sum(nn[1]*nn[0],axis=1),-1,1); psi=np.arccos(cg)
P("     psi_1 (k=3 grid, same code) : mean=%.6f std=%.6f ratio=%.4f"%(psi.mean(),psi.std(),psi.std()/0.68348))
P("")
P("  => if all ratios ~1.00 the (1/2)sin psi factor survives for k=4 (product form plausible).")
P("  => if not, CF225's claim that CF212 covers all L is NOT established.")
OUT.close()
