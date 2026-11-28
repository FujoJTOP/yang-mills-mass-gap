import numpy as np
print("EST PEAK: 0.01 GB")
print("=== verify the identity  (t-1)^2 (2t+1) = 2t^3 - 3t^2 + 1 ===")
import sympy as sp
t=sp.symbols("t")
print("  expand((t-1)^2*(2t+1)) =", sp.expand((t-1)**2*(2*t+1)))
print("  2t^3-3t^2+1            =", sp.expand(2*t**3-3*t**2+1))
print("  equal:", sp.simplify(sp.expand((t-1)**2*(2*t+1))-(2*t**3-3*t**2+1))==0)
print()
print("=== verify 3 c^{4/3} G'(a) = 1 + 2c^2 - 3c^{4/3}  numerically ===")
for a in [0.3,0.7,1.2]:
    c=np.cos(a)
    # numeric derivative of G(a)= sin a / c^{1/3} - a
    h=1e-6
    def G(x): return np.sin(x)/np.cos(x)**(1/3)-x
    Gp=(G(a+h)-G(a-h))/(2*h)
    lhs=3*c**(4/3)*Gp
    rhs=1+2*c**2-3*c**(4/3)
    print("  a=%.2f  c=%.8f   3c^{4/3}G'=%.10f   1+2c^2-3c^{4/3}=%.10f   diff=%.2e"%(a,c,lhs,rhs,lhs-rhs))
print()
print("=== verify the lemma itself at many points ===")
a=np.linspace(1e-8,np.pi/2-1e-12,200001)
print("  min of (sin a/a)^3 - cos a = %.6e"%((np.sin(a)/a)**3-np.cos(a)).min())
print()
print("=== verify C_inf = 1/4 - 1/pi^2 by the reduction formula ===")
print("  G(S)=1/S-1/h(S), h(S)=arcsin^2(sqrt S)")
S=np.linspace(1e-8,1.0,200001)
hh=np.arcsin(np.sqrt(S))**2
GG=1/S-1/hh
print("  max G = %.12f  at S=%.6f"%(GG.max(),S[np.argmax(GG)]))
print("  1 - 4/pi^2 = %.12f"%((1-4/np.pi**2)))
print("  => C_inf = max G / 4 = %.12f"%(GG.max()/4))
print("  expected              = %.12f"%(0.25-1/np.pi**2))
