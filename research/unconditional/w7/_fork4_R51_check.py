import numpy as np
print("EST PEAK: 0.01 GB")
print("=== fork4's two critiques: check ===")
print()
print("[1] my 'k = 22/3 not in Z' argument fixed n=1.")
creq=6*np.pi**2/22
print("    c_req = %.12f"%creq)
for n in (1,2,3):
    print("    n=%d : c_d=2n pi^2/k with k=11h^vee*n/3 ; for n=%d, k = %d, 2n pi^2/k = %.12f  %s"%(
        n,n,int(11*2*n/3) if (11*2*n)%3==0 else -1,
        2*n*np.pi**2/(11*2*n/3) if (11*2*n)%3==0 else float('nan'),
        "= c_req" if (11*2*n)%3==0 and abs(2*n*np.pi**2/(11*2*n/3)-creq)<1e-12 else ""))
print("    => with n=3, k=22: c_d = 2*3*pi^2/22 = %.12f = c_req  CONFIRMED"%  (2*3*np.pi**2/22))
print()
print("[2] the family {2n pi^2/k} with free k contains arbitrarily small positive elements:")
for k in (10,100,1000,10**6):
    print("    n=1, k=%-9d : 2 pi^2/k = %.6e"%(k,2*np.pi**2/k))
print("    => YES: c_req not in [2 pi^2, inf) does NOT imply c_req not in {2n pi^2/k}.")
print()
print("=== [3] the RESCUE: restrict to PHYSICALLY REALISABLE configurations ===")
print()
print("  mechanism 1-3 (fixed V / MK / symmetry protection): c_d = 0 (no flow at all)")
print("  mechanism 4 (tunnelling): requires Q != 0 ; Bogomolny gives S >= 8 pi^2/g^2")
print("     => c_d = S/beta_W >= 2 pi^2 = %.6f"%(2*np.pi**2))
print("     => c_d >= %.4f > c_req = %.4f  OK"%(2*np.pi**2,creq))
print()
print("  so the CORRECT statement is:")
print("     {c_d of the four mechanisms} = {0} U [2 pi^2, inf)")
print("     and c_req = %.4f is in NEITHER part."%creq)
print()
print("  === caveat (fork4 is right to flag it) ===")
print("  Bogomolny only excludes Q != 0.  A Q = 0 configuration (e.g. sphaleron-like)")
print("  is not excluded by it.  But: c_d != 0 in my taxonomy means a topology-changing")
print("  (or otherwise non-perturbative) mechanism, which has Q != 0 for instanton-type")
print("  configurations.  Q = 0 'tunnelling' would be a different object and is NOT in my list.")
print()
print("  VERDICT: my conclusion (all four mechanisms give the wrong magnitude) SURVIVES,")
print("           but the FORMULATION must change from 'c_req not in C' to")
print("           'the four mechanisms have c_d = 0 or c_d >= 2 pi^2, and c_req is neither'.")
