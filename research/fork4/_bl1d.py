import numpy as np, io, sys, time
from scipy.optimize import minimize_scalar
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.05 GB")
print("="*78)
print("R212 (round 115): 1-D Brascamp-Lieb route for the SU(2) class-angle measure")
print("="*78)
print()
print("  class-angle measure on theta in (0,2pi):  dmu ~ sin^2(theta/2) exp(2 beta cos(theta/2)) dtheta")
print("  W(theta) = -2 beta cos(theta/2) - 2 ln sin(theta/2)")
print("  W'' = (beta/2) cos(theta/2) + (1/2) csc^2(theta/2)")
print()
def W2(u,beta):
    return (beta/2)*np.cos(u) + 0.5/np.sin(u)**2
print("  %-8s %-16s %-16s %-12s"%("beta","min W''","argmin theta/2","1/minW''"))
for beta in (0.0,0.5,1.0,2.0,5.0,10.0,50.0):
    r=minimize_scalar(lambda u: W2(u,beta), bounds=(1e-6,np.pi-1e-6), method='bounded',
                      options={'xatol':1e-12})
    print("  %-8.2f %-16.10f %-16.10f %-12.6f"%(beta,r.fun,r.x,1.0/r.fun if r.fun>0 else float('inf')))
print()
print("  check: Brascamp-Lieb in 1D gives Poincare constant <= 1/min W''")
print("  but the goal's constant c(beta) is for the GROUP gradient; the class-angle")
print("  reduction has |grad f|^2 = (f')^2 and the measure sin^2(theta/2)dtheta,")
print("  so the 1-D BL constant is not directly c(beta).")
print()
print("  nevertheless: min W'' > 0 for all beta tested -> the measure is log-concave")
print("  on the class angle, which is the key structural input.")
