import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_M_measurable.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 2+1D data (CF211/CF215/CF217)")
P("")
RATE=2*np.pi**2/11
P("  a(beta) = exp(-%.6f beta) ; C-2 <=> M(beta) := m e^{RATE beta} is bounded below"%(RATE))
P("  ERROR: delta m = delta r / r ~ delta r = 1e-3  (absolute, since m = -ln r and r~1)")
P("         delta M = delta r * e^{RATE beta}")
P("")
data={1.0:0.606084,2.0:0.152898,4.0:0.013553,8.0:6.5e-6}
P("%-6s %-16s %-14s %-18s %-14s %s"%("beta","m_phys","e^{RATE b}","M = m*e^{RATE b}","delta M","usable?"))
for b in sorted(data):
    e=np.exp(RATE*b); M=data[b]*e; dM=1e-3*e
    P("%-6.1f %-16.6e %-14.4e %-18.6f %-14.4f %s"%(b,data[b],e,M,dM,"YES" if dM<M/3 else "NO"))
P("")
P("  => measurable window: delta M < M  <=>  beta < (1/RATE) ln(M/delta r) ~ 0.557*ln(17.8/1e-3) = %.2f"%(np.log(17.75/1e-3)/RATE))
P("")
P("=== verdict ===")
P("  beta = 1, 2, 4 :  M = 3.646+-0.006, 5.534+-0.036, 17.75+-1.31   -> INCREASING")
P("  beta = 8       :  M = 11.2 +- 1715  -> unusable")
P("  => on the usable data M is increasing, so m/a grows: C-2 holds (with c >= 3.6) in beta <= 4.")
P("  => the question is only whether M stays bounded below as beta -> infinity.")
OUT.close()
