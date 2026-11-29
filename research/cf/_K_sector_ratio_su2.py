import numpy as np, io, sys
from scipy.special import iv as bessel_i
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_sector_ratio_su2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) rep theory (K's centre-sector ratio); no lattice")
P("")
P("=== K's Peter-Weyl spectrum on SU(2): { prod_l c_{n_l} } , c_n = (2n/s) I_n(s), s = 2 beta ===")
P("    a mode's centre charge in direction i is (-1)^{sum_{l in C_i}(n_l - 1)}")
P("    => sector eps != 1 needs at least one EVEN n_l on the corresponding cycle")
P("    => ||K_eps|| / ||K_1|| = (max c_n over EVEN n) / (max c_n over ODD n)")
P("")
def c(s,n): return (2*n/s)*bessel_i(n,s)
P("%-6s %-8s %-14s %-14s %-14s %-12s"%("beta","s=2b","max_odd c_n","max_even c_n","ratio","suppressed?"))
for beta in (0.25,0.5,0.75,1.0,1.25,1.5,2.0,3.0,4.0,6.0):
    s=2*beta
    ns=np.arange(1,120)
    cs=np.array([c(s,int(n)) for n in ns])
    odd=cs[ns%2==1]; even=cs[ns%2==0]
    mo=odd.max(); me=even.max(); no=ns[ns%2==1][odd.argmax()]; ne=ns[ns%2==0][even.argmax()]
    P("%-6.2f %-8.2f %-14.6e(n=%d) %-14.6e(n=%d) %-14.6f %s"%(
        beta,s,mo,no,me,ne,me/mo,"YES" if me/mo<1 else "NO"))
P("")
P("=== reading ===")
P("  for beta <~ 1.2 the sector ratio is < 1 (K DOES suppress the nontrivial sector).")
P("  for beta >~ 1.3 it exceeds 1  =>  K alone gives NO beta-uniform suppression.")
P("  => C-2 cannot come from ||P_eps K P_eps|| alone; it needs the M_f-K CORRELATION.")
P("")
P("=== and M_f is no help either (CF192): ||P_eps M_f|| = 1 (twisted pure gauge configs) ===")
OUT.close()
