import numpy as np
from scipy.special import iv
print("EST PEAK: 0.05 GB")
print("=== GI-sector electric gap:  Delta0 = -2 ln t_1  (two links at j=1, since Sigma m=0 forbids odd) ===")
print("    project t_1 = I_{j+1}/I_1 with j=1  ->  I_2/I_1")
print()
print("%-8s %-14s %-14s %-14s %-14s"%("beta_t","t_1=I2/I1","-ln t_1","-2 ln t_1","(-2ln t_1)*beta_t"))
for bt in (1.0,2.0,3.0,5.0,10.0,20.0,50.0,100.0):
    t1=iv(2,bt)/iv(1,bt); L=-np.log(t1); D=2*L
    print("%-8.1f %-14.10f %-14.10f %-14.10f %-14.8f"%(bt,t1,L,D,D*bt))
print()
print("=== compare with the MEASURED ma(beta_s->0) (striv, jm=6, kv=15) ===")
meas={2.0:{0.02:1.6723243402,0.05:1.6705981814,0.1:1.6676023132,0.2:1.6611290864,0.5:1.6370384376,1.0:1.4386828279},
      3.0:{0.02:1.1304104751,0.05:1.1286635937,0.1:1.1255898490,0.2:1.1187729319,0.5:1.0915166553,1.0:0.8431665327},
      5.0:{0.02:0.6577061065,0.05:0.6559127676,0.1:0.6526605935,0.2:0.6450231835,0.5:0.5839265598,1.0:0.2982648373}}
for bt in sorted(meas):
    t1=iv(2,bt)/iv(1,bt); D=-2*np.log(t1)
    print("  beta_t=%.0f :  Delta0(GI) = %.10f"% (bt,D))
    for bs in sorted(meas[bt]):
        ma=meas[bt][bs]
        print("     beta_s=%-5.2f  ma=%.10f   ma/Delta0=%.6f"%(bs,ma,ma/D))
    print()
print("=== extrapolated: (2 ln t_1)*beta_t -> 8  =>  m_phys = Delta0/a_t = (8/beta_t)/(2/beta_t) = 4 ===")
