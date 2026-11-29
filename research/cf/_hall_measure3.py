import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_hall_measure3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) Haar / orbit-space measure (no lattice)")
P("EST PEAK: ~0.2 GB")
rng=np.random.default_rng(12345)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(2.5*n))
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.cos(th), np.sin(th)[:,None]*np.stack([st*np.cos(ph),st*np.sin(ph),ct],axis=1)
n=1_500_000
A=rand_su2(n); B=rand_su2(n)
def qmul(q,r):
    return (q[0]*r[0]-np.sum(q[1]*r[1],axis=1), q[0][:,None]*r[1]+r[0][:,None]*q[1]+np.cross(q[1],r[1]))
a=2*A[0]; b=2*B[0]; c=2*qmul(A,B)[0]
P("  ranges: a in [%.3f,%.3f]  b in [%.3f,%.3f]  c in [%.3f,%.3f]"%(a.min(),a.max(),b.min(),b.max(),c.min(),c.max()))
P("")
P("=== FLAT measure:  E_sample[f] = (1/(4 pi^2)) int_D f da db dc ===")
P("    D = {a,b in [-2,2], c in [ab/2 -+ sqrt((4-a^2)(4-b^2))/2]}")
ns=3_000_000
aa=4*rng.random(ns)-2; bb=4*rng.random(ns)-2
rad=np.sqrt(np.maximum((4-aa**2)*(4-bb**2),0))/2.0
cc=aa*bb/2 + rad*(2*rng.random(ns)-1)
P("  analytic vol(D) = (int_{-2}^{2} sqrt(4-a^2) da)^2 = (2 pi)^2 = %.8f"%(4*np.pi**2))
P("  MC vol(D)       = %.8f"%((16*(2*rad)).mean()))
def flat(f): return float(np.sum(f(aa,bb,cc)*rad)/np.sum(rad))
tests=[("1",lambda x,y,z:1.0,np.ones_like(a)),
       ("a^2",lambda x,y,z:x**2,a**2),
       ("c^2",lambda x,y,z:z**2,c**2),
       ("abc",lambda x,y,z:x*y*z,a*b*c),
       ("cos(abc)",lambda x,y,z:np.cos(x*y*z),np.cos(a*b*c)),
       ("a^2 b^2",lambda x,y,z:x**2*y**2,a**2*b**2)]
for (name,f,samp) in tests:
    e1=float(np.mean(samp)); e2=flat(f)
    P("     f=%-10s : E_sample=%+.8f   E_flat(D)=%+.8f   rel dev=%.2e"%(name,e1,e2,abs(e1-e2)/max(abs(e2),1e-12)))
OUT.close()
