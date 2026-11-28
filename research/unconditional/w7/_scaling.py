import numpy as np
from scipy.special import iv
print("EST PEAK: 0.05 GB")
print("=== Delta_0(beta_t) = -ln t_1 = -ln(I_3/I_1)  ; scaling in beta_t ===")
print("%-8s %-14s %-14s %-14s"%("beta_t","t_1","Delta_0","Delta_0*beta_t"))
for bt in (1.0,2.0,3.0,5.0,10.0,20.0,50.0):
    t1=iv(3,bt)/iv(1,bt); D=-np.log(t1)
    print("%-8.1f %-14.10f %-14.10f %-14.6f"%(bt,t1,D,D*bt))
print()
print("=== compare with the measured ma (round 337 data, jm=6, kv=15) ===")
data={2.0:{0.2:1.6611290864,0.5:1.6370384376,1.0:1.4386828279,1.5:1.1191405348,2.0:0.8224948487,3.0:0.4374200780,4.0:0.2968092963,6.0:0.2357626157,8.0:0.6623630878},
      5.0:{0.2:0.6450231835,0.5:0.5839265598,1.0:0.2982648373,1.5:0.1042885351,2.0:0.0318470812,3.0:0.0045750648,4.0:0.0014607311,6.0:0.0006943325,8.0:0.3960262732}}
print("%-8s %-10s %-14s %-14s %-14s"%("beta_s","beta_t","ma","ma*beta_t","Delta_0(beta_t)"))
for bt in sorted(data):
    D=-np.log(iv(3,bt)/iv(1,bt))
    for bs in sorted(data[bt]):
        ma=data[bt][bs]
        print("%-8.1f %-10.1f %-14.6e %-14.6f %-14.6f"%(bs,bt,ma,ma*bt,D))
    print()
print("=== valley scaling ===")
print("  beta_t=2 : ma_min=0.2357626157  at beta_s=6")
print("  beta_t=5 : ma_min=0.0006943325  at beta_s=6")
print("  ln ratio = %.4f over Delta beta_t = 3  => rate = %.4f"%(np.log(0.2357626157/0.0006943325), np.log(0.2357626157/0.0006943325)/3))
print()
print("=== asymptotic-freedom reference ===")
print("  a ~ exp(-beta/(8 b0)), b0=22/(3*(4pi)^2)=%.6f, 1/(8b0)=%.6f"%(22/(3*(4*np.pi)**2), 1/(8*22/(3*(4*np.pi)**2))))
