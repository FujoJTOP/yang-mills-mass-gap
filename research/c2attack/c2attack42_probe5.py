"""C2ATTACK-42 probe 5: gap quantification + extra extreme families + step-function [T] check.
 A. max of (tau-sigma^2) over the log-concave family EXCLUDING near-constant members (gap).
 B. new extreme families: truncated affine 1_[a,b](c+dw), truncated quadratic, symmetric caps.
 C. Turan for interval indicators (the [T] proof predicts >=0): dense check.
 D. Bessel-Turan and quadratic-Turan spot values for the record.
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from scipy.special import i0e, ive

t0 = time.time()
def guard():
    if time.time()-t0 > 180:
        print("TIME GUARD %.1f s" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: < 0.6 GB")

NQ = 800
xx, ww = leggauss(NQ); ps = 0.5*np.pi*(xx+1.0); wq = 0.5*np.pi*ww
cs, sn = np.cos(ps), np.sin(ps)

def lambdas(beta, u):
    sa = np.sqrt(max(0.0,1.0-u*u)); th = beta*sa*sn; thc = np.cosh(th)
    return np.exp(beta*u*cs)*thc, beta*(cs-(u*sn/sa)*np.tanh(th)), \
           (beta*beta*sn*sn*u*u/(sa*sa))/thc**2-(beta*sn/(sa**3))*np.tanh(th)
def triples(Gm,beta,u):
    ker,s,a2 = lambdas(beta,u); pref = 1.0/(np.pi*i0e(beta)*np.exp(beta))
    A = pref*(Gm@(ker*wq)); B = pref*(Gm@(s*ker*wq)); C = 0.5*pref*(Gm@((a2+s*s)*ker*wq))
    return A,B,C

# ---- A: gap, excluding near-constant
fam=[]; tags=[]
for k in np.linspace(-16,16,321):
    fam.append(np.exp(k*cs)); tags.append(("loglin",k))
for d in np.linspace(-0.99,0.99,199):
    fam.append(1.0+d*cs); tags.append(("affine",d))
for k1 in np.linspace(-8,8,41):
    for k2 in np.linspace(-8,8,41):
        if k2>k1: continue
        for t in np.linspace(-0.95,0.95,13):
            fam.append(np.where(cs<t,np.exp(k1*(cs-t)),np.exp(k2*(cs-t)))); tags.append(("hinge",k1,k2,t))
for k in np.linspace(-12,12,25):
    for a in np.linspace(-1,0.85,11):
        for b in np.linspace(-0.85,1,11):
            if b>a+0.08:
                fam.append(np.where((cs>=a)&(cs<=b),np.exp(k*(cs-a)),0.0)); tags.append(("trunc",k,a,b))
# truncated affine / quadratic
for c1 in [0.2,0.5,1.0,2.0]:
    for d in np.linspace(-0.95,0.95,21):
        for a in np.linspace(-1,0.8,7):
            for b in np.linspace(-0.8,1,7):
                if b<=a+0.1 or c1+d*b<=1e-6 or c1+d*a<=1e-6: continue
                fam.append(np.where((cs>=a)&(cs<=b),c1+d*cs,0.0)); tags.append(("truncaff",c1,d,a,b))
for a in np.linspace(-1,0.8,9):
    for b in np.linspace(-0.8,1,9):
        if b<=a+0.1: continue
        for cen in np.linspace(-1,1,7):
            G = np.where((cs>=a)&(cs<=b),(1.0+0.5*(cs-cen))**2,0.0)
            fam.append(G); tags.append(("truncquad",a,b,cen))
fam=np.array(fam); tags=list(tags)
print("family size:", len(fam))

betas=[0.1,1.0,2.3,10.0,50.0]; us=[-0.9,-0.5,0.0,0.5,0.9]
print("\n=== A: max(tau-sigma^2) and the max EXCLUDING near-constant members ===")
print("  beta    u     max(tau-sig^2)   tag@max                     max(excl. near-const)   tag")
for beta in betas:
    for u in us:
        A,B,C = triples(fam,beta,u); sig=B/A; tau=2*C/A; d=tau-sig*sig
        i=int(np.argmax(d))
        # near-constant mask: loglin |k|<0.2, affine |d|<0.05, hinge with |k1|,|k2|<0.2, trunc k=0
        keep=[]
        for t in tags:
            if t[0]=="loglin": keep.append(abs(t[1])>0.2)
            elif t[0]=="affine": keep.append(abs(t[1])>0.05)
            elif t[0]=="hinge": keep.append(max(abs(t[1]),abs(t[2]))>0.2)
            elif t[0]=="trunc": keep.append(abs(t[1])>0.2)
            else: keep.append(True)
        keep=np.array(keep)
        j=int(np.argmax(np.where(keep,d,-1e9)))
        print("  %5.1f  %5.1f  %14.6e   %-26s  %14.6e   %s"
              % (beta,u,d.max(),str(tags[i]),d[j],str(tags[j])))
    guard()

# ---- C: interval indicators, Turan check (dense)
print("\n=== C: Turan for interval indicators (the [T] proof) ===")
rng=np.random.default_rng(7); worst=1e9
for _ in range(20000):
    a,b = np.sort(rng.uniform(0,np.pi,2))
    if b-a<1e-4: continue
    # g_n on the arc [a,b] analytically, no quadrature
    g0=(b-a)/np.pi
    g1=(np.sin(b)-np.sin(a))/np.pi
    g2=(np.sin(2*b)-np.sin(2*a))/(2*np.pi)
    v=g1*g1-g0*g2
    if v<worst: worst=v
print("  20000 random arcs: min (g1^2-g0 g2) = %.6e   (must be >=0)" % worst)
# analytic margin check: cos^2 A tanD - D cos2A >= 0
worst2=1e9; arg=None
for A in np.linspace(1e-6,np.pi-1e-6,401):
    for D in np.linspace(1e-6,np.pi/2-1e-6,401):
        if not (0<=A-D and A+D<=np.pi): continue
        val=np.cos(A)**2*np.sin(D)-D*np.cos(2*A)*np.cos(D)
        if val<worst2: worst2=val; arg=(A,D)
print("  analytic margin  cos^2 A sinD - D cos2A cosD : min = %.3e at %s" % (worst2,arg))

# ---- D: record values
print("\n=== D: record values ===")
for beta in [0.5,2.3,10.0]:
    r1=ive(1,beta)/ive(0,beta); r2=ive(2,beta)/ive(0,beta); r3=ive(3,beta)/ive(0,beta)
    print("  beta=%4.1f  r1=%.10f r2=%.10f  Bessel Turan I1^2-I0I2 = %.6e" % (beta,r1,r2,r1*r1-r2))
    for d in [0.5,0.9]:
        G=1.0+d*cs
        A,B,C=triples(G[np.newaxis,:],beta,0.0)
        print("      affine d=%.1f at u=0: Phi = %.6e   exact -d^2r1^2 = %.6e"
              % (d,(2*C[0]*A[0]-B[0]*B[0])/A[0]**2, -d*d*r1*r1))
guard()
print("\nDONE %.1f s" % (time.time()-t0))
