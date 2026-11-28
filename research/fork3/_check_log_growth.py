import numpy as np, math
print("EST PEAK: 0.4 GB")
print("=== does the 1-loop log grow as m_lat -> 0 ? ===")
print()
print("  free lattice: I(m) = int_BZ d^4k/(2pi)^4 * 1/(khat^2+m^2)^2")
print("  continuum:    I ~ (1/16pi^2) * ln(Lambda/m)  => grows as m -> 0")
print("  if fork2 is right (log = O(1)), I(m) should be BOUNDED as m -> 0")
print()
def I_lat(m, N=48):
    q=(np.arange(N)+0.5)*2*np.pi/N - np.pi
    kh2=4*(np.sin(q[:,None,None,None]/2)**2+np.sin(q[None,:,None,None]/2)**2
          +np.sin(q[None,None,:,None]/2)**2+np.sin(q[None,None,None,:]/2)**2)
    return float(np.mean(1.0/(kh2+m*m)**2))
print("  %-10s %-18s %-18s"%("m_lat","I(m)","dI/dln(1/m) approx"))
prev=None; prevm=None
for m in [1.0,0.5,0.3,0.2,0.1,0.07,0.05,0.03,0.02,0.01]:
    v=I_lat(m)
    der="-"
    if prev is not None:
        der=(v-prev)/(math.log(prevm/m))
    print("  %-10.4f %-18.10f %-18.6f"%(m,v,der if der!="-" else 0))
    prev=v; prevm=m
print()
print("  continuum prediction: dI/dln(1/m) -> 1/(16pi^2) = %.6f"%(1/(16*math.pi**2)))
print()
print("  => if the last column approaches 0.00633 (not 0), the log GROWS.")
print("  => if it decays to 0, I(m) is bounded (fork2 right).")
