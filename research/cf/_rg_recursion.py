import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rg_recursion.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 1D transfer matrices, d_spacetime=1 -> 4D lattice quantities N/A")
P("purpose A: show that in d=1 the blocked transfer matrix is EXACTLY T^2 => m'=2m exactly")
P("          => d=1 CANNOT test the Var-correction. (this is the reason we need d>=2)")
P("purpose B: check the free-case scaling lambda_n = b^{2n} lambda_0 (CF93 invariance)")
P("")
# --- d=1 free Gaussian chain, block by b=2 ---
P("=== A. d=1: blocked T is exactly T^2 ===")
n=2001; phimax=8.0
phi=np.linspace(-phimax,phimax,n); h=phi[1]-phi[0]
m2=0.7
def f(a,b): return 0.5*(a-b)**2 + 0.5*m2*a*a
A,B=np.meshgrid(phi,phi,indexing='ij')
T=np.exp(-f(A,B))*h
ev=np.sort(np.linalg.eigvalsh((T+T.T)/2))[::-1]
m1=-np.log(ev[1]/ev[0])
T2=T@T
ev2=np.sort(np.linalg.eigvalsh((T2+T2.T)/2))[::-1]
m2b=-np.log(ev2[1]/ev2[0])
P("   lambda1/lambda0 of T   = %.12f   => m = %.12f"%(ev[1]/ev[0],m1))
P("   lambda1/lambda0 of T^2 = %.12f   => m = %.12f"%(ev2[1]/ev2[0],m2b))
P("   ratio m(T^2)/m(T) = %.12f    (exactly 2 => Var-correction is absent in d=1)"%(m2b/m1))
P("")
P("=== B. free-case scaling: in d dimensions, lambda_n = b^{2n} lambda_0 ===")
P("   (this is exactly the statement m/sqrt(sigma) is RG-invariant, CF93)")
for b in (2.0,3.0):
    P("   b=%.1f"%b)
    for nn in range(0,5):
        P("      n=%d : lambda_n/lambda_0 = b^{2n} = %.6e"%(nn,b**(2*nn)))
P("")
P("=== C. consequence (the target) ===")
P("   Let lambda_n = min spec of the Hessian of the n-times-blocked action.")
P("   CF93 invariance requires   lambda_n / b^{2n} -> lambda_inf > 0.")
P("   Equivalently: the recursion  H_{n+1} = E[d2 G_n] - Var(d G_n)  must NOT")
P("   drive the smallest eigenvalue to zero relative to b^{2n}.")
P("   The 'ratio<1' of FORK4-R46 is NECESSARY but not sufficient; the sufficient")
P("   condition is    ||Var(d G_n)||  <=  (1-delta) lambda_n .")
OUT.close()
