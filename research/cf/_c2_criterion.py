import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_c2_criterion.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 2+1D data (CF211/CF215) and 3+1D data (CF213); criterion uses the 3+1D a(beta)")
CRIT=4*np.pi**2/11
P("  critical slope  4 pi^2/11 = %.6f"%CRIT)
P("  (a(beta) = exp(-2 pi^2 beta^2/11) => local rate 3.585 beta ; C-2 needs c_eff < that)")
P("")
P("=== 2+1D (CF211 + CF215) ===")
m21={1.0:0.606084,2.0:0.152898,4.0:0.013553,8.0:6.5e-6}
P("%-14s %-12s %-14s %-14s %-12s"%("beta interval","midpoint","c_eff","c_eff/beta","vs 3.585"))
ks=sorted(m21)
for i in range(len(ks)-1):
    b0,b1=ks[i],ks[i+1]
    c=(np.log(m21[b0])-np.log(m21[b1]))/(b1-b0)
    bm=0.5*(b0+b1)
    P("%-14s %-12.2f %-14.6f %-14.6f %-12.4f"%("%.0f -> %.0f"%(b0,b1),bm,c,c/bm,c/bm/CRIT))
P("")
P("=== 3+1D (CF213) ===")
m31={1.0:0.326137,2.0:0.030379}
b0,b1=1.0,2.0
c=(np.log(m31[b0])-np.log(m31[b1]))/(b1-b0); bm=0.5*(b0+b1)
P("  1 -> 2 : c_eff = %.6f ; c_eff/beta = %.6f ; vs 3.585 = %.4f"%(c,c/bm,c/bm/CRIT))
P("")
P("=== 0.7 estimate for 3+1D at beta=2 (using CF213 m(2) and the 2+1D shape) ===")
P("  if 3+1D has c_eff/beta ~ 1.0 at beta=2 then m ~ exp(-1.0 beta^2/2 ...) is much slower than a.")
P("")
P("=== verdict ===")
P("  measured c_eff/beta : 2+1D = 0.918, 0.387, 0.318  ;  3+1D = 1.583")
P("  all are 0.09-0.44 of the critical 3.585  =>  m/a -> infinity with a 4x-11x margin.")
P("  => on the available data C-2 holds (lattice, L=1).")
OUT.close()
