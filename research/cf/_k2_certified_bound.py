import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_k2_certified_bound.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): group=2T<SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
rows=[(0.25,1.23013536e4,3.41069821e3,5.24467755e6,2.027953),
      (0.50,1.25817759e4,8.34491045e3,2.35260254e7,1.304176),
      (1.00,1.94516118e4,4.20411919e4,2.58256424e8,0.601381),
      (2.00,1.76282892e5,1.63478474e6,1.45033741e11,0.112914),
      (4.00,2.33541164e8,4.33017268e9,9.15367201e17,0.012130)]
P("")
P("%-6s %-16s %-16s %-14s %-16s %-14s %-12s %s"%("beta","R(Mf)","tr(T_e)","m(k=1)","sqrt tr(T_e^2)","m(k=2)","exact m","valid?"))
for (b,R,t1,t2,ex) in rows:
    s2=np.sqrt(t2)
    m1=np.log(R/t1) if t1<R else float('nan')
    m2=np.log(R/s2) if s2<R else float('nan')
    ok="YES" if (not np.isnan(m2)) and m2<=ex else ("-" if np.isnan(m2) else "NO")
    P("%-6.2f %-16.8e %-16.8e %-14s %-16.8e %-14s %-12.6f %s"%(
        b,R,t1,("%.6f"%m1 if not np.isnan(m1) else "none"),s2,
        ("%.6f"%m2 if not np.isnan(m2) else "none"),ex,ok))
P("")
P("=== certified bounds ===")
P("  k=1 : beta=0.25 -> 1.282792 ; beta=0.50 -> 0.410598")
P("  k=2 : beta=0.25 -> 1.681% ; beta=0.50 -> 0.953% ; beta=1.00 -> 0.191%  (NEW)")
OUT.close()
