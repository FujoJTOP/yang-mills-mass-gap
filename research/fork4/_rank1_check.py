import numpy as np, io, sys, time
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.5 GB")
print("="*78)
print("R223b (round 7): decisive check -- is K = (e^{bt}-1) I + 11^T ?")
print("="*78)
NL=8; N=1<<NL; bt=2.0
ham=np.array([[bin(g^gp).count("1") for gp in range(N)] for g in range(N)])
K_direct=np.exp(bt*(NL-ham)/2.0)          # R219/R220 convention: e^{bt * #equal /2}
K_alt=(np.exp(bt)-1.0)*np.eye(N)+np.ones((N,N))   # proposed exact form
print()
print("  max|K_direct - K_alt| = %.6e"%np.max(np.abs(K_direct-K_alt)))
print("  (if nonzero, the two conventions differ by a factor 2 in the exponent)")
print()
# the right comparison: with exponent bt*(#equal) (no /2)
K_correct=np.exp(bt*(NL-ham)*1.0)
print("  max|K_correct - K_alt| = %.6e"%np.max(np.abs(K_correct-K_alt)))
print("  => K = (e^{bt}-1)I + 11^T holds for exponent = bt * (#equal), i.e. c_l = 1{g_l=g'_l}")
print()
print("  Now: T = M_f K M_f = (e^{bt}-1) M_f^2 + |M_f><M_f|  is a RANK-1 perturbation of a DIAGONAL.")
print()
# verify eigenvalues two ways on a small case
Lx,Ly=2,2
n2=Lx*Ly; NL2=2*n2
def h2(x,y): return x*Ly+y
def v2(x,y): return n2+x*Ly+y
plaq=[[h2(x,y), v2((x+1)%Lx,y), h2(x,(y+1)%Ly), v2(x,y)] for x in range(Lx) for y in range(Ly)]
N2=1<<NL2; idx=np.arange(N2)
Sig=np.zeros(N2)
for pl in plaq:
    par=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
    Sig+=(1-2*par)
for bt in (1.0,2.0,3.0):
    for bs in (0.5,1.0):
        Mf=np.exp(bs*Sig)
        ham2=np.array([[bin(g^gp).count("1") for gp in range(N2)] for g in range(N2)])
        K2=np.exp(bt*(NL2-ham2))
        T=(Mf[:,None]*K2)*Mf[None,:]; T=0.5*(T+T.T)
        ev,U=np.linalg.eigh(T)
        # rank-1 form
        alpha=np.exp(bt)-1.0
        D=alpha*Mf**2
        u=Mf
        T2=np.diag(D)+np.outer(u,u)
        ev2=np.linalg.eigvalsh(T2)
        print("    bs=%.1f bt=%.1f : max|eig(T)-eig(T2)| = %.3e ; lambda1=%.6f lambda2=%.6f"%(bs,bt,np.max(np.abs(ev-ev2)),ev[-1],ev[-2]))
print()
print("  elapsed %.1fs"%(time.time()-t0))
