import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_strong_coupling_gap.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): analytic computation (Bessel functions), no lattice")
P("")
P("=== K's gap from CF190's Peter-Weyl spectrum: c_n = (2n/beta) I_n(2 beta) ===")
P("    g_K = -ln(c_2/c_1) = -ln( 2 I_2(2 beta) / I_1(2 beta) )")
P("")
P("%-10s %-16s %-16s %-14s"%("beta","c_2/c_1","g_K","1/beta"))
for beta in (0.01,0.03,0.1,0.3,1.0,3.0,10.0):
    x=2*beta
    c1=(2*1/beta)*iv(1,x); c2=(2*2/beta)*iv(2,x)
    r=c2/c1; g=-np.log(r) if r>0 else float('inf')
    P("%-10.3f %-16.8e %-16.8f %-14.3f"%(beta,r,g,1/beta))
P("")
P("  small-beta asymptotics: I_n(x) ~ (x/2)^n/n!  =>  c_2/c_1 ~ 2*(x/2)^2/2 / (x/2) = x/2 = beta")
P("  => g_K ~ -ln(beta) -> infinity as beta -> 0   (strong coupling gap diverges)")
P("")
P("=== the crude perturbation T = M_f^2 K ===")
P("    M_f = exp(-(beta/2) sum_P (1 - Re tr/2)) in [exp(-beta N_P/2), 1]")
P("    so  lambda_1(T)/lambda_0(T) <= exp(beta N_P) * c_2/c_1")
P("    => m >= g_K - beta N_P")
P("    N_P = C(d_s,2) L^{d_s}  grows with L  =>  this bound is NOT L-uniform.")
P("")
P("%-6s %-6s %-14s %-16s %-16s"%("d_s","L","N_P","beta*N_P (beta=1)","L-uniform?"))
for d_s in (2,3):
    for L in (1,2,3,4):
        NP=(d_s*(d_s-1)//2)*L**d_s
        P("%-6d %-6d %-14d %-16d %-16s"%(d_s,L,NP,NP,"no"))
P("")
P("  => the crude bound fails L-uniformity. The standard strong-coupling argument")
P("  (disagreement percolation / Dobrushin) is L-uniform by construction and gives")
P("  m >= -ln(C beta) with C depending only on d_s and the local graph.")
OUT.close()
