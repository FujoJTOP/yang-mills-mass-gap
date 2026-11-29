import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rg_diag2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 1D transfer matrix, d=1 -> 4D quantities N/A")
P("FIX: T = D_V * G is NOT symmetric (V(a) breaks a<->b).")
P("     correct similarity:  T ~ D_V^{1/2} G D_V^{1/2}   (D_V = diag(e^{-V}), G symmetric)")
P("")
for n,phimax,m2 in ((201,8.0,0.7),(401,8.0,0.7),(401,10.0,1.5)):
    phi=np.linspace(-phimax,phimax,n); h=phi[1]-phi[0]
    A,B=np.meshgrid(phi,phi,indexing='ij')
    V=0.5*m2*A*A
    G=np.exp(-0.5*(A-B)**2)*h
    Ds=np.diag(np.exp(-0.5*V[0,:]))          # sqrt(D_V) = diag(e^{-V/2})
    T =np.diag(np.exp(-V[0,:]))@G            # the actual (non-symmetric) transfer matrix
    Ts=Ds@G@Ds                               # similar to T
    P("--- n=%d phimax=%.1f m2=%.2f ---"%(n,phimax,m2))
    P("   max|T-T.T|          = %.3e   (non-symmetric, as expected)"%np.max(np.abs(T-T.T)))
    P("   max|Ts-Ts.T|        = %.3e   (symmetric)"%np.max(np.abs(Ts-Ts.T)))
    evt=np.sort(np.linalg.eigvals(T).real)[::-1]
    evs=np.sort(np.linalg.eigvalsh(Ts))[::-1]
    P("   top3 eig(T)   : "+" ".join("%.10e"%v for v in evt[:3]))
    P("   top3 eig(Ts)  : "+" ".join("%.10e"%v for v in evs[:3]))
    P("   max rel diff eig(T) vs eig(Ts) = %.3e"%(np.max(np.abs(evt[:6]-evs[:6]))/abs(evs[0])))
    m_T =-np.log(evs[1]/evs[0])
    # blocked transfer matrix is exactly T^2 ; its symmetrized form:
    T2 = Ts@Ts
    ev2=np.sort(np.linalg.eigvalsh(T2))[::-1]
    m_T2=-np.log(ev2[1]/ev2[0])
    P("   m(T)  = %.12f"%m_T)
    P("   m(T^2)= %.12f"%m_T2)
    P("   ratio = %.12f   (exactly 2 iff the exact-blocking statement holds)"%(m_T2/m_T))
    P("")
P("=== conclusion ===")
P("  in d=1 the blocked transfer matrix is EXACTLY T^2, so lambda_i -> lambda_i^2 and")
P("  m -> 2m identically. The Var-term of G''=E[d2F]-Var(dF) cannot show up.")
P("  => d=1 is structurally unable to test whether the RG recursion keeps the Hessian")
P("     positive. Any such test needs d>=2.")
OUT.close()
