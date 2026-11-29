import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_pd_lemma3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) rep theory lemma (no lattice)")
P("")
P("=== FIX: SU(2) characters are chi_j(?)=sin((2j+1)?)/sin? with j in {0,1/2,1,3/2,...}")
P("    so the index n=2j+1 runs over ALL positive integers 1,2,3,...  (I had used odd n only)")
P("    c_n = (2/pi) int_0^pi f sin(n?) sin? d? ;  candidate  c_n = (2n/s) I_n(s)")
P("")
th=np.linspace(0,np.pi,800001)
sinth=np.sin(th)
for s in (0.5,1.0,2.0,4.0):
    f=np.exp(s*np.cos(th))
    P("  s=%.1f"%s)
    err=0.0
    for n in range(1,25):
        q=np.trapezoid(f*np.sin(n*th)*sinth,th)*(2/np.pi)
        pr=(2*n/s)*iv(n,s)
        if pr>1e-12: err=max(err,abs(q-pr)/pr)
    P("     max rel deviation quadrature vs (2n/s)I_n(s), n=1..24 : %.3e"%err)
    for n in (1,2,3,4):
        q=np.trapezoid(f*np.sin(n*th)*sinth,th)*(2/np.pi)
        pr=(2*n/s)*iv(n,s)
        P("        n=%d quadr=%.12e formula=%.12e"%(n,q,pr))
    # reconstruction over all n
    for J in (10,40,120):
        rec=np.zeros_like(th)
        for n in range(1,J+1):
            rec+=((2*n/s)*iv(n,s))*np.sin(n*th)/np.where(sinth>0,sinth,1.0)
        P("     reconstruction J=%-4d max|err| = %.3e   f(0)=%.6f  series(0)=%.6f"%(
            J,np.max(np.abs(rec-f)),f[0],rec[0]))
    P("")
P("=== positivity: c_n = (2n/s) I_n(s) > 0 for all n>=1, s>0 ? ===")
pos=True
for s in (0.01,0.05,0.2,1,2,4,8,16,32,64,128):
    for n in range(1,60):
        if (2*n/s)*iv(n,s)<=0: pos=False
P("  yes: %s"%pos)
P("")
P("=== conclusion ===")
P("  f_s = sum_{n>=1} c_n chi_{n} (n=2j+1=1,2,3,...) with c_n=(2n/s)I_n(s)>0")
P("  => f_s is a positive-definite class function on SU(2) for every s>=0.")
P("  *** CF189's indexing used odd n only (integer spin) and is CORRECTED here. ***")
OUT.close()
