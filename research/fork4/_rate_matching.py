import numpy as np
print("EST PEAK: 0.01 GB")
print("="*78)
print("R105 (48th line): BETA-RATE MATCHING selects a unique candidate Q")
print("="*78)
b0=11*2/(48*np.pi**2); creq=1/(8*b0)
print("  c_req = 1/(8 b0) = %.10f  (a ~ Lambda^-1 exp(c_req beta), so a ~ exp(-c_req beta))"%creq)
print()
print("  every intensive quantity's beta-rate (exponent in exp(-rate*beta)):")
print("  %-22s %-14s %-24s %s"%("quantity","dimension","lattice scaling","beta-rate"))
rows=[
 ("m",            "1", "m = C' Lambda a",          1.0),
 ("sqrt(sigma)",  "1", "sqrt(sigma) = c_s Lambda a", 1.0),
 ("sigma",        "2", "sigma = c_s^2 Lambda^2 a^2", 2.0),
 ("chi_t",        "4", "chi_t = c_t Lambda^4 a^4",  4.0),
 ("<P>",          "0", "<P> -> 1 - c_1/beta",        0.0),
]
for name,dim,scaling,rate in rows:
    print("  %-22s %-14s %-24s %.0f"%(name,dim,scaling,rate))
print()
print("  m has rate 1.  which Q has the SAME rate ?")
for name,dim,scaling,rate in rows[1:]:
    print("    Q=%-16s rate=%.0f  match=%-6s"%(name,rate,abs(rate-1.0)<1e-9))
print()
print("  => sqrt(sigma) is the UNIQUE match (rate 1, dimension 1).")
print("     <P> has rate 0 (power law)  -> mismatch")
print("     chi_t has rate 4            -> mismatch")
print("     sigma has rate 2 (dimension 2): m/sigma -> 0, so m >= F(sigma) would need")
print("        F to behave as exp(-rate 2) while m is exp(-rate 1) -> also mismatch for an")
print("        INEQUALITY valid at all beta.")
print()
print("  === consequence ===")
print("  only a ratio of two quantities with the SAME rate can tend to a nonzero constant.")
print("  m and sqrt(sigma) both have rate 1 => m/sqrt(sigma) -> C' is possible.")
print("  any other pairing gives 0 or infinity.")
print()
print("  => (I3f)'s form (f)  m/sqrt(sigma) -> C'  is the UNIQUE form with matching rates.")
print("     this EXPLAINS why (f) is the right form (R8/R14).")
