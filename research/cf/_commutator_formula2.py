import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_commutator_formula2.out","w",encoding="utf-8")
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
comm=qmul(qmul(A,B),qmul(qconj(A),qconj(B)))
direct=2*comm[0]
a0=a/2.0; b0=b/2.0; Ax=1-a**2/4.0; Bx=1-b**2/4.0; x=a0*b0-c/2.0
formula=2*(c**2/4.0 + 2*a0*b0*x + a0**2*Bx + b0**2*Ax - Ax*Bx + x**2)
err=np.abs(formula-direct)
P("  max |formula - direct| = %.3e ; mean = %.3e ; range of direct [%.3f,%.3f]"%(err.max(),err.mean(),direct.min(),direct.max()))
P("")
if err.max()<1e-9:
    P("  => CONFIRMED : Re tr[U_0,U_1] = 2( c^2/4 + 2 a0 b0 x + a0^2 B + b0^2 A - A B + x^2 )")
    P("     with a0=a/2, b0=b/2, A=1-a^2/4, B=1-b^2/4, x = ab/4 - c/2.")
    P("  => and it equals 2*( (ab-2c)^2/16 ... ) ; simplify:")
    # simplify symbolically-ish: substitute
    aa,bb,cc=a,b,c
    Aq=1-aa**2/4; Bq=1-bb**2/4; xx=aa*bb/4-cc/2
    val=2*(cc**2/4 + 2*(aa/2)*(bb/2)*xx + (aa/2)**2*Bq + (bb/2)**2*Aq - Aq*Bq + xx**2)
    P("     check on 2T-style integer points is covered by the numerical test above.")
else:
    P("  => still WRONG")
OUT.close()
