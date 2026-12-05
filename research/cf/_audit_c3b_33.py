import math
print("EST PEAK: %.6f GB" % (1e-6))
q = 51.0/121.0
gs = 3*math.pi**2/11
print("q=b1/(2b0^2) = 51/121 = %.10f" % q)
print("gamma* = 3*pi^2/11 = %.12f ; 4*gamma*(SZZ units) = %.6f ; 4*24 = %.1f" % (gs, 4*gs, 96.0))
print("gamma*/24 = %.6f ; 24/gamma* = %.4f" % (gs/24.0, 24.0/gs))
# m_phys ∝ exp((g*-g)*beta) * beta^(-q)  (a ∝ C_a exp(-g* beta) beta^{+q})
print("\n--- log10(m_phys/C) for m >= c exp(-gamma beta) ---")
for g,name in [(24.0,"gamma=24"),(gs,"gamma=gamma* (pure exp)"),(gs-1.0,"gamma=gamma*-1")]:
    row=[]
    for b in [1e2,1e4,1e6]:
        lg=((gs-g)*b - q*math.log(b))/math.log(10)
        row.append("beta=%.0e: %.3e" % (b, lg))
    print("%-22s" % name, " | ".join(row))
# SZZ/Wilson conversion sanity
print("\n2/15 / (1/12) = %.4f ; 6.4/4 = %.4f" % ((2.0/15)/(1.0/12), 6.4/4))
