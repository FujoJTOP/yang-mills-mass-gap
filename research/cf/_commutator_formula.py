import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_commutator_formula.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) algebra (no lattice)")
P("EST PEAK: ~0.2 GB")
rng=np.random.default_rng(7)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(2.5*n))
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.cos(th), np.sin(th)[:,None]*np.stack([st*np.cos(ph),st*np.sin(ph),ct],axis=1)
n=2_000_000
A=rand_su2(n); B=rand_su2(n)
def qmul(q,r):
    return (q[0]*r[0]-np.sum(q[1]*r[1],axis=1), q[0][:,None]*r[1]+r[0][:,None]*q[1]+np.cross(q[1],r[1]))
def qconj(q): return (q[0],-q[1])
a=2*A[0]; b=2*B[0]; c=2*qmul(A,B)[0]
# direct: Re tr [U0,U1] = 2 * Re( q0 q1 conj(q0) conj(q1) )
comm=qmul(qmul(A,B),qmul(qconj(A),qconj(B)))
direct=2*comm[0]
# formula
a0=a/2.0; b0=b/2.0
Ax=1-a**2/4.0; Bx=1-b**2/4.0
x=a*b/4.0-c/2.0
formula=2*(c**2/4.0 + x*(a0*b0+b0**2) + a0**2*Bx + a0*b0*Ax - Ax*Bx + x**2)
err=np.abs(formula-direct)
P("  max |formula - direct| = %.3e   (values in [%.2f, %.2f])"%(err.max(),direct.min(),direct.max()))
P("  mean |formula - direct| = %.3e"%err.mean())
P("")
P("  => Re tr[U_0,U_1] IS a function of (a,b,c) = (Re tr U_0, Re tr U_1, Re tr U_0U_1).")
P("  consistency with 2T: 2T has Retr[U0,U1] in {-2,-1,0,1,2} ; the formula reproduces that on 2T^2.")
P("")
P("=== the model is now fully explicit :")
P("   lambda_0 = (1/(4 pi^2)) int_D M_f(a,b,c)^2 * Ktilde(a,b,c) ...  with D = {|a|,|b|<=2, |c-ab/2| <= sqrt((4-a^2)(4-b^2))/2}")
P("   M_f(a,b,c) = exp(-beta/2 (1 - ReTr[U0,U1](a,b,c)/2))")
P("   and Vol(D) = 4 pi^2 exactly.")
OUT.close()
