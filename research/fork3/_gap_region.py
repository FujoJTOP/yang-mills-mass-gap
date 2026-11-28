import numpy as np, time
t0=time.time(); print("EST PEAK: 0.2 GB")
print("=== is the gap region S>1 safe?   f=(T-S)/(4ST) ===")
print()
print("  [bound] f <= 1/(4S) since T >= S =>  S>=2 gives f <= 1/8 = 0.125 < 0.1487 DONE")
print("  => only S in (1,2) needs checking.")
print()
N=31
u=np.linspace(0,np.pi/2,N)
G=np.stack(np.meshgrid(u,u,u,u,indexing="ij"),axis=-1)
S=np.sum(np.sin(G)**2,axis=-1); T=np.sum(G*G,axis=-1)
del G
with np.errstate(divide="ignore",invalid="ignore"):
    f=np.where((S>1e-14)&(T>1e-14),(T-S)/(4*S*T),0.0)
print("  %d^4 grid: max f = %.12f  at S=%.6f"%(N,f.max(),S[np.unravel_index(np.argmax(f),f.shape)]))
print()
for lo,hi in [(0,0.5),(0.5,1),(1,1.2),(1.2,1.5),(1.5,2),(2,3),(3,4.01)]:
    m=(S>=lo)&(S<hi)
    if m.sum()>0: print("  S in [%.1f,%.1f):  max f = %.10f   (n=%d)"%(lo,hi,f[m].max(),m.sum()))
print()
m=(S>1)
print("  max f over S>1 = %.10f    vs  1/4-1/pi^2 = %.10f"%(f[m].max(),0.25-1/np.pi**2))
print()
print("  => S>=2 is covered analytically (f <= 1/(4S) <= 1/8).")
print("     S in (1,2) needs the numeric max above to be < 0.1487.")
print("  elapsed %.1fs"%(time.time()-t0))
