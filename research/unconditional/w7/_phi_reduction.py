import numpy as np
print("EST PEAK: 0.02 GB")
print("=== reduce the remaining window to ONE variable via phi(S) ===")
print()
print("  S = sum sin^2 x_mu fixed ; maximise T = sum x_mu^2.")
print("  Lagrange: x_mu / sin(2 x_mu) = const for nonzero components.")
print("  psi(t) := t/sin(2t) is increasing on (0,pi/2)?")
t=np.linspace(1e-6,np.pi/2-1e-6,400001)
psi=t/np.sin(2*t)
print("   monotone increasing? %s   (psi(0+)=0.5, psi(pi/2-)=large)"%bool(np.all(np.diff(psi)>=-1e-9)))
print("  => all nonzero components equal: k of them at a=arcsin(sqrt(S/k)), T=k a^2")
print()
def phi(S):
    best=0.0
    for k in range(1,5):
        if S/k<=1.0+1e-15:
            v=k*np.arcsin(np.sqrt(min(S/k,1.0)))**2
            best=max(best,v)
    return best
print("  phi(S) = max_{k=1..4, S/k<=1} k arcsin^2(sqrt(S/k))")
for S in (0.25,0.5,1.0,1.2,1.5,1.8,2.0,3.0,4.0):
    kbest=min(range(1,5),key=lambda k:-k*np.arcsin(np.sqrt(min(S/k,1.0)))**2 if S/k<=1+1e-15 else 1e18)
    print("   S=%-5.2f phi(S)=%-12.8f  (argmax k=%d, T/(pi^2/4)=%.4f)"%(S,phi(S),kbest,phi(S)/(np.pi**2/4)))
print()
print("  === now the 1D bound:  f <= psi(S) := (1/S - 1/phi(S))/4 ===")
Ss=np.linspace(1e-4,4.0,400001)
ps=np.array([ (1/S-1/phi(S))/4 for S in Ss ])
i=np.argmax(ps)
print("  max psi(S) = %.15f  at S = %.6f"%  (ps[i],Ss[i]))
print("  target 1/4-1/pi^2 = %.15f"%  (0.25-1/np.pi**2))
print("  is max psi <= target ? %s"%(ps[i]<=(0.25-1/np.pi**2)+1e-12))
print()
print("  === where S=1 sits ===")
print("  psi(1) = %.15f   (= 1/4 - 1/pi^2 ? %s)"%((1/1-1/phi(1))/4, abs((1/1-1/phi(1))/4-(0.25-1/np.pi**2))<1e-12))
print()
print("  === the two regimes ===")
print("  S<=1 : phi(S)=arcsin^2(sqrt S) (k=1) => psi(S) = (1/S - 1/arcsin^2(sqrt S))/4 = g(arcsin sqrt S)/4")
print("        increasing in S (since g increasing) => max at S=1 = 1/4-1/pi^2  [T] OK")
print("  S>=2 : f <= 1/(4S) <= 1/8 = 0.125 < 0.1487  [T] OK")
print("  S in (1,2) : NOW bounded by psi(S) ; check numerically")
m=(Ss>1)&(Ss<2)
print("    max psi on (1,2) = %.15f at S=%.6f"%(ps[m].max(),Ss[m][ps[m].argmax()]))
