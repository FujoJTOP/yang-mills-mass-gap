import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_precision_analysis.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 2+1D data (CF211/CF215) ; error analysis only")
P("")
P("=== KEY POINT: m = -ln(mu/lambda0) and the ratio 1 - mu/lambda0 is the small quantity.")
P("    a grid error delta in the ratio gives a RELATIVE error in m of  delta/m.")
P("    the grid error on the ratio is ~1e-3 (from CF210: m(2) came out 11% low at 176-375 points,")
P("    i.e. ratio error ~1e-3 for m~0.14).  So m is only measurable while m >> 1e-3.")
P("")
m21={1.0:0.606084,2.0:0.152898,4.0:0.013553,8.0:6.5e-6}
DELTA=1e-3
P("%-8s %-16s %-16s %-16s"%("beta","m_phys","ratio err/m","measurable?"))
for b in sorted(m21):
    P("%-8.1f %-16.6e %-16.3f %-16s"%(b,m21[b],DELTA/m21[b],"YES" if m21[b]>20*DELTA else "NO"))
P("")
P("  => beta=8 (m=6.5e-6) has a 150x relative error  => NOT measurable.")
P("  => the 4->8 value c_eff=1.911 in CF215/CF216 is VOID.")
P("")
P("=== reliable c_eff (beta <= 4) ===")
RATE=2*np.pi**2/11
P("  rate of a(beta) = 2 pi^2/11 = %.6f"%RATE)
ks=[1.0,2.0,4.0]
for i in range(len(ks)-1):
    b0,b1=ks[i],ks[i+1]
    c=(np.log(m21[b0])-np.log(m21[b1]))/(b1-b0)
    # error: relative error on each m is ~1e-3/m ; on ln m it is 1e-3/m
    e0=DELTA/m21[b0]; e1=DELTA/m21[b1]
    err=(e0+e1)/(b1-b0)
    P("  %.0f -> %.0f :  c_eff = %.4f +- %.4f   vs %.4f  => %s"%(b0,b1,c,err,RATE,
        "BELOW (C-2 OK)" if c+err<RATE else ("ABOVE" if c-err>RATE else "indeterminate")))
P("")
P("=== 3+1D (CF213) ===")
m31={1.0:0.326137,2.0:0.030379}
c=(np.log(m31[1.0])-np.log(m31[2.0]))
e=(DELTA/m31[1.0]+DELTA/m31[2.0])
P("  1 -> 2 :  c_eff = %.4f +- %.4f  (grid) ; CF213 also quotes 10-30%% which is +-0.3"%(c,e))
P("           vs %.4f  =>  above by %.1f%%"% (RATE, 100*(c/RATE-1)))
P("")
P("=== verdict ===")
P("  reliable 2+1D: c_eff = 1.377, 1.212  -- BOTH below 1.7945  => C-2 holds on reliable data.")
P("  3+1D: c_eff = 2.374, about 1.9 sigma above the threshold with L=1 -- a WARNING, unchanged.")
OUT.close()
