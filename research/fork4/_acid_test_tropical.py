import numpy as np
print("EST PEAK: 0.5 GB")
print("="*78)
print("R194 (round 6): prefactor fit, and the ACID TEST -- can the tropical object")
print("                distinguish m ~ a^1 (SU(2)-like) from m ~ a^3 (Z2-like) ?")
print("="*78)
print()
creq=1.0/(8*22.0/(3*(4*np.pi)**2))
print("  c_req = 1/(8 b0) = %.6f  (a ~ exp(-c_req beta))"%creq)
print()
data={"(2,2)":[(1.0,1.002135e-02),(2.0,3.596302e-06),(3.0,1.208013e-09)],
      "(2,3)":[(1.0,6.659146e-03),(2.0,1.865850e-06),(3.0,6.070050e-10)]}
for name,pts in data.items():
    b=np.array([p[0] for p in pts]); m=np.array([p[1] for p in pts])
    c=np.polyfit(b,np.log(m),1)
    slope=c[0]; intercept=c[1]
    print("  %s : ln m = %.4f * beta + %.4f"%(name,slope,intercept))
    print("         => d = %.4f , prefactor c = exp(%.4f) = %.6f"%(slope,intercept,np.exp(intercept)))
    p=-slope/creq
    print("         => m ~ a^p with p = d/c_req = %.4f / %.4f = %.4f"%(abs(slope),creq,p))
    print()
print("  === ACID TEST ===")
print("  physical SU(2) requires m = Theta(a), i.e. p = 1.")
print("  the Z2 toy gives p ~ 3.")
print("  tropical criterion (T2) only says m = o(beta), i.e. p > 0 for ANY p.")
print("  => the criterion is satisfied by p = 1, 2, 3, ... : it CANNOT distinguish them.")
print()
for p in (1.0,2.0,3.0):
    print("     p = %.1f : (1/b)ln m = -%.4f b -> 0  => (T2) holds"%(p,p*creq))
