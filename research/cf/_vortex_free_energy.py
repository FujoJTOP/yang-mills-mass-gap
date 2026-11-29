import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_vortex_free_energy.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; character expansion ; d_s=3 -> 3+1D")
P("  FIXED: chi_j(-1) = (-1)^(2j)(2j+1) with 2j = jj  =>  sign = (-1)^jj  (not (-1)^(2jj))")
P("  zeta(beta) = [sum_j c_j (-1)^jj (2j+1)] / [sum_j c_j (2j+1)]   (vortex / no-vortex)")
P("EST PEAK: ~0.1 GB")
def cj(beta,jj):
    j=jj/2.0
    return 2.0*(2*j+1)*iv(int(2*j+1),beta)/beta
P("")
P("%-9s %-14s %-14s %-14s"%("beta","zeta","-ln zeta","2*beta"))
for beta in (0.02,0.05,0.1,0.2,0.5,1.0,2.0,2.5,4.0):
    num=0.0; den=0.0
    for jj in range(0,80):
        j=jj/2.0; c=cj(beta,jj); chi=2*j+1
        den+=c*chi
        num+=c*chi*((-1)**jj)
    z=num/den
    P("%-9.3f %-14.6f %-14.6f %-14.6f"%(beta,z,-np.log(z) if z>0 else float('nan'),2*beta))
P("")
P("  small beta: zeta ~ (1-2beta)/(1+2beta) => -ln zeta ~ 2 beta  (vortex area law)")
P("  large beta: zeta -> 1  (-ln zeta -> 0)  : the vortex becomes FREE")
P("  => for LARGE beta, typical boundary conditions are vortex-free; frustration is O(1)")
P("     => the D-S obstruction is ONLY the 'uniform over ALL boundary conditions' requirement.")
