import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_hall_measure2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) Haar / orbit-space measure (no lattice)")
P("EST PEAK: ~0.5 GB")
rng=np.random.default_rng(12345)
def rand_su2(n):
    th=rng.uniform(0,np.pi,3*n)
    keep=np.sin(th)**2>rng.uniform(0,1,3*n)
    th=th[keep][:n]
    k=len(th)
    ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    nhat=np.stack([st*np.cos(ph),st*np.sin(ph),ct],axis=1)
    return np.cos(th), np.sin(th)[:,None]*nhat
n=2_000_000
A=rand_su2(n); B=rand_su2(n)
P("  |q|^2 dev: %.2e %.2e"%(np.max(np.abs(A[0]**2+np.sum(A[1]**2,axis=1)-1)),np.max(np.abs(B[0]**2+np.sum(B[1]**2,axis=1)-1))))
def mul(q,r):
    s=q[0]*r[0]-np.sum(q[1]*r[1],axis=1)
    v=q[0][:,None]*r[1]+r[0][:,None]*q[1]+np.cross(q[1],r[1])
    return (s,v)
def conj(q): return (q[0],-q[1])
a=2*A[0]; b=2*B[0]; c=2*mul(A,B)[0]
P("  a,b,c ranges: [%.3f,%.3f] [%.3f,%.3f] [%.3f,%.3f]"%(a.min(),a.max(),b.min(),b.max(),c.min(),c.max()))
# commutator Re tr  (check it is a function of (a,b,c))
com=2*mul(mul(A,B),mul(conj(A),conj(B)))[0]
key=np.round(np.stack([a,b,c],axis=1),6)
order=np.lexsort((key[:,2],key[:,1],key[:,0]))
# test: group by (a,b,c) bins and check spread of com
B_=60
ia=np.clip(((a+2)/4*B_).astype(int),0,B_-1); ib=np.clip(((b+2)/4*B_).astype(int),0,B_-1); ic=np.clip(((c+2)/4*B_).astype(int),0,B_-1)
cell=ia*B_*B_+ib*B_+ic
uniq,inv=np.unique(cell,return_inverse=True)
spread=np.zeros(len(uniq))
for u in range(len(uniq)):
    m=inv==u
    if m.sum()>30: spread[u]=com[m].std()
P("  Re tr commutator spread within (a,b,c) cells (mean over populated cells): %.4f  => constant on (a,b,c) ? %s"%(
    float(spread[spread>0].mean()) if (spread>0).any() else 0.0,"YES" if (spread[spread>0].max() if (spread>0).any() else 0)<0.05 else "NO"))
P("")
P("=== FLAT measure test:  E_sample[f] vs (1/(4 pi^2)) int_D f ===")
# region D: a,b in [-2,2], c between ab/2 -+ sqrt((4-a^2)(4-b^2))/2
ns=3_000_000
aa=4*rng.random(ns)-2; bb=4*rng.random(ns)-2
rad=np.sqrt(np.maximum((4-aa**2)*(4-bb**2),0))/2.0
cc=aa*bb/2 + rad*(2*rng.random(ns)-1)
P("  analytic vol(D) = (int_{-2}^{2} sqrt(4-a^2) da)^2 = (2 pi)^2 = %.8f"%(4*np.pi**2))
P("  MC vol(D)       = %.8f"%((16*(2*rad)).mean()))
def flat(f):
    return np.sum(f(aa,bb,cc)*rad)/np.sum(rad)
tests=[("1",lambda x,y,z:1.0,np.ones_like(a)),
       ("a^2",lambda x,y,z:x**2,a**2),
       ("c^2",lambda x,y,z:z**2,c**2),
       ("abc",lambda x,y,z:x*y*z,a*b*c),
       ("cos(abc)",lambda x,y,z:np.cos(x*y*z),np.cos(a*b*c)),
       ("a^2 b^2",lambda x,y,z:x**2*y**2,a**2*b**2)]
for (name,f,samp) in tests:
    e1=float(np.mean(samp)); e2=float(flat(f))
    P("     f=%-10s : E_sample=%+.8f   E_flat(D)=%+.8f   rel dev=%.2e"%(name,e1,e2,abs(e1-e2)/max(abs(e2),1e-12)))
OUT.close()
