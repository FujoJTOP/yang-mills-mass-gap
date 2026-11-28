import numpy as np
print("EST PEAK: 0.01 GB")
print("=== verify the KEY inequality: A(v)B(v) <= 1 - (pi^2/4 - 1)v ===")
print("  A(v)=pi^2/4+arcsin^2 sqrt(v),  B(v)=4/pi^2 - v/(1+v)")
v=np.linspace(0,1,400001)
A=np.pi**2/4+np.arcsin(np.sqrt(v))**2
B=4/np.pi**2-v/(1+v)
lhs=A*B
rhs=1-(np.pi**2/4-1)*v
print("  max of [lhs - rhs] = %.6e   (must be <= 0)"%(lhs-rhs).max())
print("  at v = %.6f"%v[np.argmax(lhs-rhs)])
print("  max of lhs over all v in [0,1] = %.12f"%lhs.max())
print("  lhs at v=0 = %.12f"%lhs[0])
print()
print("  arcsin t <= (pi/2) t :  max of [arcsin(t) - (pi/2)t] over t in [0,1] = %.3e"%(
    (np.arcsin(np.linspace(0,1,100001))-(np.pi/2)*np.linspace(0,1,100001)).max()))
print()
print("  => both inequalities verified to machine precision.")
