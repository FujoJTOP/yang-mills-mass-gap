import numpy as np
print("EST PEAK: 0.01 GB")
print("=== verify R46: sin^2 u >= 4u^2/pi^2 on [0,pi/2] ===")
u=np.linspace(1e-9,np.pi/2,400001)
d=np.sin(u)**2-4*u*u/np.pi**2
print("  min of [sin^2 u - 4u^2/pi^2] = %.6e   (must be >= 0)"%d.min())
print("  at u = %.6f"%u[np.argmin(d)])
print()
print("=== verify h(r) <= 1/8 on [pi/2, pi] ===")
def S_max(r): return 4*np.sin(r/2)**2
def m(r): return max(1.0, 4*r*r/np.pi**2)
def h(r):
    sm=S_max(r); mm=m(r)
    if sm<=mm: return 0.0
    return (sm-mm)/(4*sm*mm)
r=np.linspace(np.pi/2,np.pi,400001)
hv=np.array([h(x) for x in r])
print("  max h = %.15f   (1/8 = %.15f)"%(hv.max(),0.125))
print("  argmax r = %.8f (= pi/2 = %.8f)"%(r[np.argmax(hv)],np.pi/2))
print("  increasing steps = %d of %d"%((np.diff(hv)>0).sum(),len(hv)-1))
print()
print("=== and the REAL f (not the bound) on [pi/2,pi] ===")
def S_min_greedy(rr):
    rem=rr*rr; xs=[]
    for _ in range(4):
        take=min(rem,(np.pi/2)**2); xs.append(np.sqrt(take)); rem-=take
        if rem<=1e-15: break
    while len(xs)<4: xs.append(0.0)
    return sum(np.sin(v)**2 for v in xs)
fr=[]
for x in r:
    sm=S_max(x); sn=S_min_greedy(x)
    fr.append((sm-sn)/(4*sm*sn) if sn>1e-14 else 0.0)
fr=np.array(fr)
print("  max f_real = %.15f"%fr.max())
print("  => f_real <= h <= 1/8  :", bool((fr<=hv+1e-12).all() and hv.max()<=0.125+1e-12))
