import numpy as np, time
t0=time.time(); print("EST PEAK: 0.04 GB")
print("=== anisotropy constant WITH the constraint |x_mu| <= pi/2 ===")
print("  x = a p/2 in [-pi/2,pi/2]^4 ,  |x| = r <= pi")
print()
def S_min(r):
    # minimize sum sin^2 x_mu subject to |x_mu|<=pi/2, sum x_mu^2 = r^2
    # sin^2 concave on [0,pi/2] => minimum at an extreme (greedy) point
    rem=r*r; xs=[]
    for _ in range(4):
        take=min(rem,(np.pi/2)**2)
        xs.append(np.sqrt(take)); rem-=take
        if rem<=1e-15: break
    while len(xs)<4: xs.append(0.0)
    return sum(np.sin(v)**2 for v in xs)
def S_max(r):
    # sin^2 concave => maximum when all components equal
    v=r/2.0
    if v>np.pi/2: return None
    return 4*np.sin(v)**2
r=np.linspace(1e-6,np.pi,200001)
fs=[]
for rr in r:
    sm=S_max(rr); sn=S_min(rr)
    if sm is None or sn<=1e-14: fs.append(0.0); continue
    fs.append(abs(sm-sn)/(4*sm*sn))
fs=np.array(fs); j=np.argmax(fs)
print("  A_inf = max_r |S_max-S_min|/(4 S_max S_min) = %.12f   at r = %.8f (%.6f pi)"%(fs[j],r[j],r[j]/np.pi))
print()
print("  r        S_max        S_min        f")
for rr in [0.3,0.5,0.8,1.0,1.2,1.4,1.5708,1.8,2.0,2.4]:
    i=np.argmin(np.abs(r-rr))
    sm=S_max(r[i]); sn=S_min(r[i])
    print("  %-8.4f %-12.8f %-12.8f %.10f"%(r[i],sm,sn,fs[i]))
print()
print("  small-r limit: S_max - S_min ~ r^4/4, S ~ r^2  =>  f -> 1/16 = %.6f"%(1/16))
i=np.argmin(np.abs(r-0.02)); print("  f at r=0.02 = %.10f"%fs[i])
print()
print("  elapsed %.1fs"%(time.time()-t0))
