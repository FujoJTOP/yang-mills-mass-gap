import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
print("="*74)
print("FORK3 FINAL CHAIN VERIFICATION")
print("="*74)
cf=0.25-1/np.pi**2
af=1/8
print()
print("[1] C_inf = 1/4 - 1/pi^2 = %.15f"%cf)
print("    analytic 1/4 - 1/pi^2 = %.15f"%(0.25-1/np.pi**2))
S=np.linspace(1e-9,4,400001)
def Tmax(S):
    out=np.zeros_like(S)
    for i,s in enumerate(S):
        best=-1.0
        for j in range(0,5):
            for k in range(0,5-j):
                if j+k==0: continue
                v=(s-j)/k
                if -1e-12<=v<=1+1e-12:
                    val=j*np.pi**2/4+k*np.arcsin(np.sqrt(max(v,0.0)))**2
                    if val>best: best=val
        out[i]=max(best,1e-12)
    return out
T=Tmax(S)
f=0.25*(1/S-1/T)
print("    numeric max over S in (0,4]: %.15f"%f.max())
print("    matches:", abs(f.max()-cf)<1e-6)
print()
print("[2] A_inf = 1/8 = %.15f"%af)
def S_max(r): return 4*np.sin(r/2)**2
def m(r): return max(1.0, 4*r*r/np.pi**2)
def h(r):
    sm=S_max(r); mm=m(r)
    return 0.0 if sm<=mm else (sm-mm)/(4*sm*mm)
r=np.linspace(np.pi/2,np.pi,200001)
hv=np.array([h(x) for x in r])
print("    max h on [pi/2,pi] = %.15f"%hv.max())
print("    matches:", abs(hv.max()-af)<1e-12)
print()
print("[3] Phi(pi/4)=8/pi = %.15f  ; 8/pi = %.15f"%(np.pi**2*np.tan(np.pi/4)*np.sin(np.pi/4)**2/(4*(np.pi/4)**3),8/np.pi))
print("    min L on [pi/4,pi/2) = 4-12/pi = %.15f"%(4-12/np.pi))
print()
print("[4] Theorem 18: kappa = ln2/(8 pi^2) = %.15f"%(np.log(2)/(8*np.pi**2)))
print()
print("[5] pi^2/12 / C_inf = %.6f"%((np.pi**2/12)/cf))
print()
print("[6] the two inequalities that carry everything:")
u=np.linspace(1e-9,np.pi/2,200001)
print("    arcsin t <= (pi/2)t     : max excess = %.3e"%((np.arcsin(np.linspace(0,1,100001))-(np.pi/2)*np.linspace(0,1,100001)).max()))
print("    sin^2 u >= 4u^2/pi^2    : min excess = %.3e"%((np.sin(u)**2-4*u*u/np.pi**2).min()))
print("    sin a/a)^3 > cos a      : min excess = %.3e"%(((np.sin(u)/u)**3-np.cos(u)).min()))
print()
print("="*74)
print("elapsed %.1fs"%(time.time()-t0))
