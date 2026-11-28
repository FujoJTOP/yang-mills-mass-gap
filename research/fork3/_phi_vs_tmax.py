import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
print("=== is fork2's phi(S) on [1,2] equal to my T_max(S) = (1,1) branch? ===")
print()
def branch(j,k,S):
    # j components at pi/2, k components equal at arcsin(sqrt((S-j)/k))
    if k==0:
        return j*np.pi**2/4 if abs(S-j)<1e-12 else -1
    if not (0<= (S-j)/k <= 1+1e-12): return -1
    return j*np.pi**2/4 + k*np.arcsin(np.sqrt(max((S-j)/k,0.0)))**2
def phi(S):
    best=-1
    for j in range(0,5):
        for k in range(0,5-j):
            if j+k==0: continue
            v=branch(j,k,S)
            if v>best: best=v
    return best
def Tmax_mine(S):
    return np.pi**2/4+np.arcsin(np.sqrt(max(S-1,0.0)))**2
print("  S         phi(S)         my T_max(S)     diff          winner")
worst=0
for S in np.linspace(1,2,20001):
    p=phi(S); m=Tmax_mine(S)
    worst=max(worst,abs(p-m))
    # find winner
    win=None; bv=-1
    for j in range(0,5):
        for k in range(0,5-j):
            if j+k==0: continue
            v=branch(j,k,S)
            if v>bv: bv=v; win=(j,k)
    if abs(S-round(S*2)/2)<1e-6:
        print("  %-9.5f %-14.10f %-14.10f %+.2e     %s"%(S,p,m,p-m,win))
print()
print("  max |phi - T_max_mine| over [1,2] = %.6e"%worst)
print("  => equal:", worst<1e-9)
print()
print("=== and full range: max over S in (0,4] of psi(S) = (1/4)(1/S - 1/phi(S)) ===")
S=np.linspace(1e-6,4,400001)
P=np.array([phi(x) for x in S])
psi=0.25*(1/S-1/P)
j=np.argmax(psi)
print("  max psi = %.15f  at S = %.6f"%(psi[j],S[j]))
print("  1/4-1/pi^2 = %.15f"%  (0.25-1/np.pi**2))
print("  => max psi <= 1/4-1/pi^2 :", psi[j]<=0.25-1/np.pi**2+1e-12)
print()
print("  elapsed %.1fs"%(time.time()-t0))
