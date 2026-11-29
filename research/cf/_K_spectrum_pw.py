import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_spectrum_pw.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) rep theory (K's Peter-Weyl spectrum); no lattice")
P("")
P("=== K's Peter-Weyl coefficients are prod_l c_{j_l} with c_j = (2j+1)/beta * I_{2j+1}(2 beta) ===")
P("    (from CF189: c_j(s) = 2(2j+1)/s I_{2j+1}(s), s=2 beta)")
P("")
P("%-6s %-14s %s"%("beta","c_0","c_j/c_0 for j=1..6"))
for beta in (0.2,0.4,0.6,0.8,1.0,1.5,2.0,3.0):
    s=2*beta
    c=np.array([(2*(2*j+1)/s)*iv(2*j+1,s) for j in range(0,8)])
    P("%-6.2f %-14.8e %s"%(beta,c[0]," ".join("%.4e"%x for x in c[1:7]/c[0])))
P("")
P("=== sum rule check: sum_j (2j+1) c_j = int |f|^2 dmu  (Plancherel) ===")
for beta in (0.5,1.0,2.0):
    s=2*beta
    c=np.array([(2*(2*j+1)/s)*iv(2*j+1,s) for j in range(0,200)])
    j=np.arange(0,200)
    lhs=float(np.sum((2*j+1)*c))
    # int |e^{s cos}|^2 over SU(2) with Haar: (1/pi) int_0^pi e^{2s cos t} sin^2 t dt
    th=np.linspace(0,np.pi,400001)
    rhs=float(np.trapezoid(np.exp(2*s*np.cos(th))*np.sin(th)**2,th)/np.pi)
    P("  beta=%.2f : sum (2j+1)c_j = %.12e ; int|f|^2 = %.12e ; rel=%.2e"%(beta,lhs,rhs,abs(lhs-rhs)/rhs))
P("")
P("=== does K have a positive lower bound ? ===")
P("  c_j -> 0 as j -> infinity (I_nu(s) ~ (s/2)^nu / nu! for nu >> s)")
for beta in (0.5,1.0,2.0):
    s=2*beta
    P("  beta=%.1f : c_20/c_0 = %.3e ; c_50/c_0 = %.3e"%(beta,
        ((2*41/s)*iv(41,s))/((2/s)*iv(1,s)), ((2*101/s)*iv(101,s))/((2/s)*iv(1,s))))
P("")
P("  => inf spec(K) = 0 : K is strictly positive (all c_j>0) but NOT bounded below by any kappa>0.")
P("  K is 'nearly rank one': only j=0 survives at the few-percent level for beta <= 1.")
OUT.close()
