import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_c2_criterion2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 2+1D data (CF211/CF215) and 3+1D data (CF213); a(beta) applies to 3+1D only")
P("")
P("  CORRECTION: beta = 4/g^2 for SU(2) Wilson action  =>  a ~ exp(-8 pi^2/(11 g^2)) = exp(-2 pi^2 beta/11)")
RATE=2*np.pi**2/11
P("  => a(beta) is EXPONENTIAL in beta with the CONSTANT rate 2 pi^2/11 = %.6f"%RATE)
P("  (an earlier draft used 3.585*beta, i.e. treated a as exp(-c beta^2) -- that was WRONG.)")
P("")
P("=== Criterion:  C-2 (lattice form  m >= c a) needs  c_eff < 2 pi^2/11 = %.6f ==="%RATE)
P("")
m21={1.0:0.606084,2.0:0.152898,4.0:0.013553,8.0:6.5e-6}
P("=== 2+1D (no asymptotic freedom, illustrative only) ===")
P("%-14s %-12s %-14s %-16s"%("interval","c_eff","c_eff/rate","> 1 ?"))
ks=sorted(m21)
for i in range(len(ks)-1):
    b0,b1=ks[i],ks[i+1]
    c=(np.log(m21[b0])-np.log(m21[b1]))/(b1-b0)
    P("%-14s %-12.6f %-14.4f %-16s"%("%.0f -> %.0f"%(b0,b1),c,c/RATE,"YES" if c>RATE else "no"))
P("")
m31={1.0:0.326137,2.0:0.030379}
P("=== 3+1D (CF213, one interval only) ===")
c=(np.log(m31[1.0])-np.log(m31[2.0]))/1.0
P("  1 -> 2 :  c_eff = %.6f ; c_eff/rate = %.4f ;  %s"%(c,c/RATE,"EXCEEDS the critical rate" if c>RATE else "below"))
P("")
P("=== reading (HONEST) ===")
P("  the 3+1D data has c_eff = 2.374 > 1.794, i.e. m decays FASTER than a(beta).")
P("  if that persisted, m/a -> 0 and C-2 (m >= c a) would FAIL.")
P("  BUT: (i) L=1 is a single-site lattice, not the physical lattice;")
P("       (ii) CF213 quotes 10-30% errors on m, so c_eff carries about +-0.3;")
P("       (iii) the 2+1D sequence 1.377 -> 1.212 -> 1.911 is NOT monotone, so the trend is not established.")
P("  => this is a [C]-level WARNING, not a refutation.")
OUT.close()
