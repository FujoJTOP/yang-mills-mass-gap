import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_hall_measure.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) Haar measure / orbit-space measure (no lattice)")
P("EST PEAK: ~0.2 GB")
rng=np.random.default_rng(12345)
N=4_000_000
def rand_su2(n):
    # uniform SU(2): q = (cos th, sin th * nhat) ; th in [0,pi] with density sin^2, nhat uniform
    th=np.arccos(2*rng.random(n)-1)          # density sin^2(th)/... : P(th<t)= (1-cos t)/2? use acos(1-2u)
    # correct sampling for density sin^2: th = 2*asin(sqrt(u))/... use rejection-free: cos th uniform gives sin^2? no.
    # use: th with density (2/pi) sin^2 ; sample via cos th = 1-2u gives density 1/2 on [-1,1] => th density sin/2. Not right.
    # proper: sample cos th = 1-2u1 (uniform in [-1,1]) -> density 1/2 * dcos ; we need sin^2 dth = (1-cos^2) dth
    # do it by inverse CDF of F(t) = (2/pi) int_0^t sin^2 = (1/pi)(t - sin t cos t)
    # simpler: rejection on th uniform with weight sin^2
    th=rng.uniform(0,np.pi,n*2)
    w=np.sin(th)**2; keep=w> rng.uniform(0,1,n*2)
    th=th[keep][:n]
    ph=2*np.pi*rng.random(n); ct=2*rng.random(n)-1; st=np.sqrt(1-ct**2)
    nhat=np.stack([st*np.cos(ph),st*np.sin(ph),ct],axis=1)
    n=len(th)
    return np.cos(th), np.sin(th)*nhat
n=N
a0,a1=rand_su2(n)
b0,b1=rand_su2(n)
A=(a0,a1); B=(b0,b1)
def tr2(q):  # Re tr = 2*scalar part
    return 2*q[0]
def mul(q,r):
    s=q[0]*r[0]-np.dot(q[1],r[1])
    v=q[0]*r[1]+r[0]*q[1]+np.cross(q[1],r[1])
    return (s,v)
def conj(q): return (q[0],-q[1])
a=tr2(A); b=tr2(B); c=tr2(mul(A,B))
P("  sampled %d pairs ; ranges a,b,c in [%.4f,%.4f]"%(n,a.min(),a.max()))
P("  check |q|^2=1 : max dev %.2e"%max(np.max(np.abs(a0**2+np.sum(a1**2,axis=1)-1)),np.max(np.abs(b0**2+np.sum(b1**2,axis=1)-1))))
P("")
P("=== 1) the measure in (a,b,c) is FLAT: test density on a grid ===")
# volume element check: integrate 1 over D  = 4 pi^2 ; and the flat density = 1/(4 pi^2)
# test with the marginal of (a,b): should be proportional to sqrt((4-a^2)(4-b^2))/(4 pi^2)*... 
# simpler: compare E[f] from sampling with (1/(4pi^2)) int_D f da db dc computed by MC on D
ns=2_000_000
aa=4*rng.random(ns)-2; bb=4*rng.random(ns)-2
rad=np.sqrt(np.maximum((4-aa**2)*(4-bb**2),0))
cc=aa*bb/2 + rad*(2*rng.random(ns)-1)     # c in [ab/2 - rad/2, ab/2 + rad/2] with rad = sqrt((4-a^2)(4-b^2))
# acceptance: the region D has c in [ab/2 - rad/2, ab/2 + rad/2]; the (a,b,c) box volume is 4*4*(2*rad) -> weight
# flat integral = int_{-2}^{2}int_{-2}^{2} 2*(rad/2) da db = int int rad da db = (2 pi)^2 = 4 pi^2  (analytic)
P("  analytic vol(D) = (int_{-2}^{2} sqrt(4-a^2) da)^2 = (2 pi)^2 = %.6f"%(4*np.pi**2))
P("  MC estimate of vol(D) = %.6f"%((4*4)*(2*rad).mean()))
P("")
P("=== 2) test  E[f] = (1/(4 pi^2)) int_D f  for several f ===")
# MC over D with flat weight: sample (a,b) uniform in [-2,2]^2, c uniform in [ab/2-rad/2, ab/2+rad/2]
# this has density proportional to 1/rad ; correct by reweighting with rad (since dV = da db dc and the box is 2*rad tall)
w=(rad/2.0)     # half-width; Jacobian of c-uniform sampling is 2*(rad/2)=rad -> use 1/(2*rad/2)=1/rad
w=1.0/np.maximum(rad,1e-12)
w=w*rad/ (4*4*rad)   # normalising: total measure = int int rad da db
Z=np.sum(rad*(4*4)/(4*4))  # not used
def D_expect(f):
    num=np.sum(f(aa,bb,cc)*rad)
    den=np.sum(rad)
    return num/den
for name,f,sample in [("a^2",lambda a,b,c:a**2,a**2),("c^2",lambda a,b,c:c**2,c**2),
                      ("abc",lambda a,b,c:a*b*c,a*b*c),("cos-like",lambda a,b,c:np.cos(a*b*c),np.cos(a*b*c))]:
    P("     f=%-10s : E_sample=%+.8f   E_flat(D)=%+.8f   rel dev=%.2e"%(
        name,float(np.mean(sample)),float(D_expect(f)),
        abs(float(np.mean(sample))-float(D_expect(f)))/max(abs(float(D_expect(f))),1e-12)))
OUT.close()
