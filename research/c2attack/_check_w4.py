import numpy as np, sys
sys.path.insert(0,'research\\c2attack')
from c2attack30_final import run
# W_4 ∝ (K*K)*W_2,  K*K(θ)=2π I_0(2βcos(θ/2)), W_2(ψ)=sinψ * I_1(2βcos(ψ/2))/(2βcos(ψ/2))
from scipy.special import i0, i1
beta=10.0
th=np.linspace(0.05,np.pi-0.05,400); d=np.pi/400
# W2 on the psi grid (0..pi), plus odd extension for the circle conv
ps=np.linspace(0,np.pi,4001)
x=2*beta*np.cos(ps/2)
W2=np.sin(ps)*i1(x)/x
def K2(t):
    return 2*np.pi*i0(2*beta*np.cos(np.clip(t/2,-np.pi,np.pi)/1))
# circle convolution (K*K)*W2 : integral over circle of K2(th-psi) W2odd(psi)
def W4(t):
    s=0.0
    # positive half
    for i,p in enumerate(ps):
        s+= K2(t-p)*W2[i]* (np.pi/4000)
    for i,p in enumerate(ps[:-1]):
        s+= K2(t+p)*(-W2[i])* (np.pi/4000)
    return s
# compare shape with run's F profile? we need w4: from run we get F not w. Instead compare kernel-iteration W4 via w: run returns F only.
# do our own log-space iteration is complex; instead compare two independent W4 evaluations: direct 2D vs 1D
# quick check: W4(0)/W4(pi/2) etc.
vals=[W4(t) for t in [0.1,0.5,1.0,1.57]]
print("W4 1D values:",[float(v) for v in vals], " ratios:",[float(vals[i]/vals[0]) for i in range(4)])
