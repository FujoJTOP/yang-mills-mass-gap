import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_k2_explicit_verdict.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2)> |G|=24 ; d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
G=24
rows=[(0.25,1.23013536e4,1.566918e8,1.707619e8,1.282792,1.681102,2.027953),
      (0.50,1.25817759e4,1.840948e8,2.465393e8,0.410598,0.953196,1.304176),
      (1.00,1.94516118e4,7.316686e8,1.553378e9,None,0.190953,0.601381),
      (2.00,1.76282892e5,3.036246e11,1.061644e12,None,None,0.112914)]
P("")
P("%-6s %-16s %-16s %-10s %-18s %-12s %-12s %-12s"%("beta","tr(T^2) exact","G * int K2b","ratio","explicit UB","m(explicit)","m(k=1)","m(k=2)"))
for (b,R,tr2,bnd,m1,m2,ex) in rows:
    ub=np.sqrt(0.5*bnd)
    m=np.log(R/ub) if ub<R else float('nan')
    P("%-6.2f %-16.6e %-16.6e %-10.2f %-18.6e %-12s %-12s %-12s"%(
        b,tr2,bnd,bnd/tr2,ub,("%.6f"%m if not np.isnan(m) else "none"),
        ("%.6f"%m1 if m1 is not None else "none"),("%.6f"%m2 if m2 is not None else "none")))
P("")
P("=== verdict ===")
P("  Phi(D)^2 = Phi_{2 beta}(D) is an exact identity, and K^2 <= |G| K_{2 beta} is exact (Cauchy-Schwarz).")
P("  but the |G| factor costs sqrt(|G|) = 4.90, cancelling the whole gain of k=2.")
P("  => the explicit k=2 bound is WORSE than the exact k=1 bound.")
OUT.close()
