import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_cond_poincare_1d.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; 1D conditional class-angle measure ; dimension-free")
P("  conditional measure: mu_gamma(theta) ~ exp(gamma cos theta) sin^2 theta ,  theta in (0,pi)")
P("  Poincare constant c1(gamma) = 1/lambda1 of  L f = -f'' - (ln mu)' f'   (natural BC)")
P("  if sup_gamma c1(gamma) < inf  =>  Dobrushin-Shlosman complete analyticity => exponential clustering")
P("EST PEAK: ~0.2 GB")
def c1(gamma, n=4001):
    th=np.linspace(1e-7,np.pi-1e-7,n)
    h=th[1]-th[0]
    logmu=gamma*np.cos(th)+2*np.log(np.sin(th))
    # L f = -f'' - (logmu)' f'   ; discretize with the symmetric (weighted) form
    # use the standard 3-point scheme for -(1/mu)(mu f')'
    w=np.exp(logmu-np.max(logmu))
    # eigenvalues of the weighted Laplacian: (-1/mu) d/dth(mu d/dth)
    # symmetric similarity: A = W^{-1} D^T W D  ... do it via the generalized eigenproblem
    # finite difference: (mu_{i+1/2}(f_{i+1}-f_i) - mu_{i-1/2}(f_i-f_{i-1}))/h^2 = lam mu_i f_i
    mup=np.sqrt(w[:-1]*w[1:])   # geometric mean of mu at half points
    N=n-2
    main=(mup[:-1]+mup[1:])/h**2
    off=-mup[1:-1]/h**2
    A=np.diag(main)+np.diag(off,1)+np.diag(off,-1)
    B=np.diag(w[1:-1])
    from scipy.linalg import eigh
    vals=eigh(A,B,eigvals_only=True)
    vals=np.sort(vals)
    vals=vals[vals>1e-12]
    return 1.0/vals[0] if len(vals)>0 else float('inf')
P("")
P("%-10s %-14s"%("gamma","c1(gamma)"))
for g in (0.0,0.5,1.0,2.0,2.5,3.0,4.0,6.0,8.0,12.0,20.0):
    P("%-10.2f %-14.6f"%(g,c1(g)))
P("")
P("  gamma = beta * |coefficient| ; for the Wilson action the coefficient is <= 1 per plaquette")
P("  so gamma in [0, beta] suffices; a bounded c1 over that range is what we need.")
