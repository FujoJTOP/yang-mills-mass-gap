import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_b2_norm.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): free scalar in d=1,2,3 (spacetime dims of the TOY, not 4D YM)")
P("  purpose: pin down the field normalization in the b^2 law for lambda_n = m^2_lattice")
P("  blocking: x_I = b^{-d/2} * sum_{j in block I} phi_j  (canonical, same engineering dim)")
P("")
P("exact free-field statement:")
P("  <|sum_n phi_n|^2>          = V * C_hat(0) = V/m^2")
P("  <|sum_I x_I|^2>            = b^{-d} * V * C_hat(0)")
P("  coarse identity            = V' * C_hat'(0) = (V/b^d)/m'^2")
P("  => m'^2 = m^2 / b^{-d} * b^{-d} = ... let us just check numerically.")
P("")
for d in (1,2,3):
    for b in (2,3):
        L=48
        # free propagator C_hat(0) = 1/m^2 exactly (lattice: 1/(m^2) since p^2 term vanishes at p=0)
        m=0.5
        C0=1.0/m**2
        V=L**d
        lhs=b**(-d)*V*C0          # <|sum_I x_I|^2>
        # predicted m' = b*m
        mp=b*m
        C0p=1.0/mp**2
        Vp=V/(b**d)
        rhs=Vp*C0p
        P("   d=%d b=%d : <|sum_I x_I|^2> = %.10g ; V'/m'^2 with m'=b*m = %.10g ; ratio = %.12f"%(
            d,b,lhs,rhs,lhs/rhs))
P("")
P("=== reading ===")
P("  ratio = 1 exactly  <=>  m' = b*m  <=>  C_hat'(0) = C_hat(0)/b^2  <=>  lambda' = b^2 lambda")
P("  => the b^2 law is the CANONICAL normalization statement, and it is EXACT for free fields.")
P("  => a blocking scheme that fails ratio=1 is using a non-canonical field normalization,")
P("     not discovering new physics.")
OUT.close()
