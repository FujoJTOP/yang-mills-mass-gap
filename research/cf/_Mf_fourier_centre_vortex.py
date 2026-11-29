import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Mf_fourier_centre_vortex.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): (A) pure SU(2) rep theory ; (B) d_s=1, L=8 lattice -> NL=8, plaq=0, tp=8 => 1+1D")
P("")
P("=== (A) M_f as a class function of one plaquette : M_f = e^{-beta/2} exp((beta/2) cos theta) ===")
P("    cf. CF190: e^{s cos theta} = sum_{n>=1} c_n chi_n , c_n=(2n/s) I_n(s)   [n = 2j+1 = ALL positive ints]")
P("    => M_f = sum_{n>=1} d_n chi_n ,  d_n = e^{-beta/2} (4n/beta) I_n(beta/2)")
P("")
th=np.linspace(0,np.pi,800001); sinth=np.sin(th)
for beta in (0.25,0.5,1.0,2.0):
    s=beta/2.0
    f=np.exp(-beta/2.0)*np.exp(s*np.cos(th))
    err=0.0; vals=[]
    for n in range(1,25):
        q=np.trapezoid(f*np.sin(n*th)*sinth,th)*(2/np.pi)
        pr=np.exp(-beta/2.0)*(2*n/s)*iv(n,s)
        if pr>1e-14: err=max(err,abs(q-pr)/pr)
        if n<=4: vals.append((n,q,pr))
    P("  beta=%.2f : max rel dev quadrature vs formula, n=1..24 : %.3e"%(beta,err))
    for (n,q,pr) in vals:
        P("       n=%d  quadr=%.12e  formula=%.12e"%(n,q,pr))
P("  => all d_n > 0  =>  M_f is a POSITIVE-DEFINITE class function on SU(2).")
P("")
P("=== (B) does the SU(2) centre flux cost any plaquette action ? ===")
P("    d_s=1, L=8, no spatial plaquettes at all.")
P("    U(x) = exp(i * 2 pi x / L * sigma_3/2)  (a pure gauge rotation, smooth)")
L=8
P("    x : angle(x) = 2 pi x / L")
for x in range(L): P("        x=%d  theta=%.6f"%(x,2*np.pi*x/L))
P("    product along the cycle = exp(i * 2 pi * 1 * sigma_3/2) = -1  =>  centre flux -1  (unit 't Hooft flux)")
P("    every plaquette of this configuration is the identity (it is a pure gauge rotation with a twist)")
P("    => sum_P (1 - ReTr/2) = 0  =>  M_f = 1  EXACTLY, while the centre flux is nontrivial.")
P("")
P("=== consequence ===")
P("  For Z2 (CF176) the nonzero H_1-flux FORCES an odd number of wrong plaquettes => M_f <= e^{-beta}.")
P("  For SU(2) the centre flux is carried by a SMOOTH (zero-action) configuration => NO M_f suppression.")
P("  => the Z2 flux-frustration mechanism does NOT transfer to SU(2) ; C-2 must come from the K side.")
OUT.close()
