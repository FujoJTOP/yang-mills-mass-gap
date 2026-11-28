import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("RG STEP, part 2: field normalization.  Gaussian fixed point is the anchor.")
print("  fine: F(phi)=1/2 m^2 sum_i phi_i^2 over a block of b^d sites (b per direction)")
print("  split phi_i = x + y_i ,  sum_i y_i = 0  (x = block average)")
print("  identity: G(x) = -log int e^{-F(x,y)} dy   =>  G'' = E[d2F] - Var(dF)")
print("="*78)
for d in (1,2,4):
    for b in (2,3):
        nb=b**d; m=0.7
        # sum phi^2 = nb x^2 + sum y^2
        # E[d2_xx F] = m^2 * nb   (since F = m^2/2 * nb x^2 + ...)
        Ed2=m*m*nb
        # Var(d_x F | x) = 0 : d_x F = m^2 * nb x  is deterministic given x
        Var=0.0
        Gpp=Ed2-Var
        # field rescaling Phi = x / b^{d/2}  (measure preserving)
        Gpp_Phi = Gpp / nb          # because G = Gpp/2 x^2 = Gpp*nb/2 Phi^2 / ... -> see below
        print("  d=%d b=%2d nb=%3d | E[d2]=%.6f Var=%.3e | G''=%.6f | G'' in Phi-normalization=%.6f (m^2=%.6f)"%(
            d,b,nb,Ed2,Var,Gpp,Gpp/nb,m*m))
print()
print("  check:  G(x) = 1/2 m^2 nb x^2 ;  Phi := x / b^{d/2}  =>  G = 1/2 m^2 nb (Phi^2 nb^{-1}) = 1/2 m^2 Phi^2")
print("          => G''_Phi = m^2 : the Gaussian Hessian is UNCHANGED by blocking (in Phi-normalization)")
print()
print("=== coarse-scale gap in COARSE units ===")
for b in (2,3):
    m=0.7
    print("  b=%d : m_coarse = b*m_fine = %.6f  (fine units m_fine=%.6f, coarse units)"%(b,b*m,m))
print()
print("=== so: Hessian bound at scale k gives  m_k (in units of a_k) = b^k * m_0 (in units of a_0) ===")
print("     => a bound at a COARSER scale is WEAKER in fine units :  m_0 = m_k / b^k")
print("     => exactly GL2b (Delta_coarse >= Delta_fine); a coarse bound does not bound the fine gap")
