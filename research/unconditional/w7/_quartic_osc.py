import numpy as np
print("EST PEAK: 0.05 GB")
# 1D quartic oscillator: H = -(1/(2m)) d^2/dx^2 + lam * x^4
# check gap ~ (lam/m^2)^{1/3}
def gap_quartic(m,lam,N=4000,L=None):
    if L is None:
        L=6.0*(lam/m**2)**(-1/12.0) if lam/m**2>0 else 10.0
        L=max(L,6.0)
    x=np.linspace(-L,L,N); h=x[1]-x[0]
    V=lam*x**4
    main=1.0/(m*h*h)+V
    off=-0.5/(m*h*h)
    from scipy.linalg import eigh_tridiagonal
    w=eigh_tridiagonal(main,np.full(N-1,off),select='i',select_range=(0,1))[0]
    return w[1]-w[0]
print("=== 1D quartic oscillator gap  vs  (lam/m^2)^(1/3) ===")
print("%-10s %-10s %-16s %-16s %-10s"%("m","lam","gap","(lam/m^2)^(1/3)","ratio"))
for m in (1.0,2.0,4.0):
    for lam in (1.0,8.0,64.0):
        g=gap_quartic(m,lam); pred=(lam/m**2)**(1.0/3.0)
        print("%-10.2f %-10.2f %-16.10f %-16.10f %-10.6f"%(m,lam,g,pred,g/pred))
print()
print("=== ratio should be a universal constant (E1-E0 of p^2+x^4) ===")
print("  p^2+x^4 : E0=1.06036209, E1=3.79967303  => E1-E0 = 2.73931094")
print("  (our H has -(1/(2m))d^2 => p^2/(2m);  rescale x -> check constant)")
