import numpy as np
from scipy.special import iv
print("EST PEAK: 0.05 GB")
C_Q=1.725652
cQ=0.039   # Q(hat theta)~0.039 on transverse dirs
print("=== single-coordinate K_1 gap on the flat manifold:  -ln(I_1/I_0) ===")
print("%-8s %-16s %-16s %-16s"%("beta_t","I_0","I_1/I_0","-ln(I_1/I_0)"))
for bt in (1.0,2.0,3.0,5.0,10.0):
    r=iv(1,bt)/iv(0,bt)
    print("%-8.1f %-16.10f %-16.10f %-16.10f"%(bt,iv(0,bt),r,-np.log(r)))
print()
print("=== quartic (transverse) prediction vs DATA (jm=6, beta_t=2) ===")
print("   m_quartic = C*(16*beta_s*cQ/beta_t^2)^(1/3)   [mass m=beta_t/4]")
print("%-10s %-16s %-16s %-10s"%("beta_s","m_quartic","m_data","ratio"))
data={2:0.8224948487,3:0.4374200780,4:0.2968092963,6:0.2357626157,8:0.6623630878,12:2.3240779625}
for bs in sorted(data):
    pred=C_Q*(16.0*bs*cQ/4.0)**(1/3)
    print("%-10.1f %-16.8f %-16.8f %-10.4f"%(bs,pred,data[bs],data[bs]/pred))
print()
print("=== flat-branch floor (beta_t=2): %.8f  vs  data at beta_s=12: %.8f ==="%(
    -np.log(iv(1,2.0)/iv(0,2.0)), data[12]))
