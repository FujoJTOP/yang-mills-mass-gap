import numpy as np
print("EST PEAK: 0.02 GB")
print("=== where does the 2.148e+01 discrepancy come from? ===")
a=np.linspace(1e-9,np.pi/2-1e-9,400001)
c=np.cos(a); t=c**(2/3)
G=np.sin(a)/c**(1/3)-a
Gp=np.gradient(G,a)
lhs=3*c**(4/3)*Gp; rhs=1+2*c**2-3*c**(4/3)
d=np.abs(lhs-rhs)
i=np.argmax(d)
print("  max discrepancy %.3e at a=%.3e"%(d[i],a[i]))
print("  at that point: G=%.3e (tiny!) ; G'=%.3e ; lhs=%.3e ; rhs=%.3e"%(G[i],Gp[i],lhs[i],rhs[i]))
print()
print("  G(a) = O(a^5) near 0 : a - a^3/6 times (1+a^2/6) - a = O(a^5)")
print("  => both G and G' are tiny near a=0, np.gradient loses everything there.")
print()
print("  === exclude a < 1e-2 and recheck ===")
m=a>1e-2
print("  max |lhs-rhs| for a>1e-2 : %.3e"%d[m].max())
print("  === check the identity analytically instead ===")
print("  G = sin a * c^{-1/3} - a")
print("  G' = cos a*c^{-1/3} + sin a*(-1/3)c^{-4/3}*(-sin a) - 1")
print("     = c^{2/3} + (1/3) sin^2 a * c^{-4/3} - 1")
print("  3 c^{4/3} G' = 3c^2 + sin^2 a - 3c^{4/3} = 3c^2 + (1-c^2) - 3c^{4/3} = 1 + 2c^2 - 3c^{4/3}  EXACT")
print()
print("  === direct high-precision check at a few points ===")
import mpmath as mp
mp.mp.dps=40
for av in (0.1,0.5,1.0,1.5):
    A=mp.mpf(str(av)); C=mp.cos(A)
    Gv=mp.sin(A)/C**(mp.mpf(1)/3)-A
    Gpv=mp.diff(lambda x: mp.sin(x)/mp.cos(x)**(mp.mpf(1)/3)-x, A)
    l=3*C**(mp.mpf(4)/3)*Gpv
    r=1+2*C**2-3*C**(mp.mpf(4)/3)
    print("   a=%-5.2f  G=%.6e  |lhs-rhs|(40 digits)=%.3e"%(av,float(Gv),float(abs(l-r))))
print()
print("  => the identity is EXACT; fork3's proof is CORRECT.")
print("  => G'>0 on (0,pi/2) ; G(0)=0 => G>0 => sin a > a cos^{1/3}a => (sin a/a)^3 > cos a")
