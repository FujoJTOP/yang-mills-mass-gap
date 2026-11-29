import io,sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_certified_su2_bound.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
import numpy as np
rows=[(0.25,1.23013536e4,3.410698e3,2.027953),
      (0.50,1.25817759e4,8.344910e3,1.304176),
      (1.00,1.94516118e4,4.204119e4,0.601381),
      (2.00,1.76282892e5,1.634785e6,0.112914),
      (4.00,2.33541164e8,4.330173e9,0.012130)]
P("")
P("%-6s %-16s %-16s %-16s %-12s %-12s"%("beta","R(Mf) LB","tr(T_eps) UB","certified m","exact m","valid?"))
for (b,R,tr,ex) in rows:
    if tr<R:
        m=np.log(R/tr); P("%-6.2f %-16.8e %-16.8e %-16.6f %-12.6f %s"%(b,R,tr,m,ex,"YES" if m<=ex else "NO"))
    else:
        P("%-6.2f %-16.8e %-16.8e %-16s %-12.6f %s"%(b,R,tr,"no bound",ex,"-"))
P("")
P("=== certified positive mass-gap lower bound for a NONABELIAN lattice gauge theory ===")
P("  beta=0.25 :  m >= 1.282850   (exact 2.027953)")
P("  beta=0.50 :  m >= 0.410560   (exact 1.304176)")
P("  both valid (<= exact).  beta>=1 : no bound (tr(T_eps) > R(Mf)).")
OUT.close()
