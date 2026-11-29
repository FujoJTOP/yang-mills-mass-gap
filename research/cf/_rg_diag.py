import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rg_diag.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 1D transfer matrix, d=1 -> 4D quantities N/A")
P("diagnose: why is m(T^2)/m(T) = 2.0323 instead of exactly 2 ?")
P("")
for n,phimax,m2 in ((101,8.0,0.7),(201,8.0,0.7),(401,8.0,0.7),(201,12.0,0.7)):
    phi=np.linspace(-phimax,phimax,n); h=phi[1]-phi[0]
    A,B=np.meshgrid(phi,phi,indexing='ij')
    T=np.exp(-(0.5*(A-B)**2+0.5*m2*A*A))*h
    P("--- n=%d phimax=%.1f  (symmetric? max|T-T.T| = %.1e) ---"%(n,phimax,np.max(np.abs(T-T.T))))
    ev=np.linalg.eigvalsh(T)          # ascending
    ev=ev[::-1]
    neg=int((ev<0).sum())
    P("   top 5 eigenvalues of T   : "+" ".join("%.8e"%v for v in ev[:5]))
    P("   most negative eigenvalue : %.8e   (# negative = %d)"%(ev[-1],neg))
    T2=T@T
    ev2=np.linalg.eigvalsh(T2)[::-1]
    P("   top 5 eigenvalues of T^2 : "+" ".join("%.8e"%v for v in ev2[:5]))
    P("   check ev2[i] == ev[i]^2  : max|ev2-ev**2|/|ev[0]|^2 = %.3e"%(np.max(np.abs(ev2-ev**2))/ev[0]**2))
    P("   m from T   = %.10f"%(-np.log(ev[1]/ev[0])))
    P("   m from T^2 = %.10f"%(-np.log(ev2[1]/ev2[0])))
    P("   ratio      = %.10f"%((-np.log(ev2[1]/ev2[0]))/((-np.log(ev[1]/ev[0])))))
    P("")
P("=== verdict ===")
P("  if max|ev2-ev^2| is at machine precision AND all ev>0, then m(T^2)=2m(T) exactly.")
P("  a ratio != 2 then means some ev<0 made |ev|^2 the new second-largest.")
OUT.close()
