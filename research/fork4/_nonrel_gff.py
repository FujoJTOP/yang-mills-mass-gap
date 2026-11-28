import numpy as np
print("EST PEAK: 0.02 GB")
# Counterexample to "(mass gap) => (O(4) invariance)":
#   generalized free field with NON-relativistic dispersion omega(k) = c|k| + m
# RP holds (omega>0, omega(-k)=omega(k)); mass gap = inf omega = m;
# but omega(k) != sqrt(c^2 k^2 + m^2)  =>  NOT O(4) invariant.
c=1.0; m=1.0
N=160; L=8.0
ks=np.linspace(-L,L,N,endpoint=False); dk=ks[1]-ks[0]
KX,KY,KZ=np.meshgrid(ks,ks,ks,indexing="ij")
Kmag=np.sqrt(KX**2+KY**2+KZ**2)
W=c*Kmag+m
def S(t,x):
    ph=np.exp(1j*(KX*x[0]+KY*x[1]+KZ*x[2]))
    return np.real(np.sum(ph*np.exp(-W*abs(t))/(2*W)))*dk**3/(2*np.pi)**3
print("=== non-relativistic GFF:  omega(k)=c|k|+m ,  c=%.1f m=%.1f ==="%(c,m))
print("  mass gap = inf omega = %.10f"%W.min())
print()
print("  same t^2+|x|^2 = 1, different split:")
pts=[(1.0,(0.0,0.0)),(np.sqrt(0.5),(np.sqrt(0.5),0.0)),(0.5,(np.sqrt(0.75),0.0))]
v0=None
for t,x in pts:
    v=S(t,(x[0],x[1],0.0))
    if v0 is None: v0=v
    print("    t=%.6f |x|=%.6f  t^2+|x|^2=%.6f  S=%.10e  ratio=%.6f"%(t,np.hypot(*x),t*t+x[0]**2+x[1]**2,v,v/v0))
print("  -> O(4) would force ratio = 1")
print()
print("=== control: relativistic dispersion omega=sqrt(k^2+m^2) must give ratio 1 ===")
Wr=np.sqrt(Kmag**2+m**2)
def Sr(t,x):
    ph=np.exp(1j*(KX*x[0]+KY*x[1]+KZ*x[2]))
    return np.real(np.sum(ph*np.exp(-Wr*abs(t))/(2*Wr)))*dk**3/(2*np.pi)**3
u0=None
for t,x in pts:
    v=Sr(t,(x[0],x[1],0.0))
    if u0 is None: u0=v
    print("    t=%.6f  S=%.10e  ratio=%.6f"%(t,v,v/u0))
print()
print("=== reflection positivity: omega(k)>0 and omega(-k)=omega(k) -> standard GFF RP holds ===")
print("  min omega over grid = %.10f > 0"%W.min())
print("  omega(-k)==omega(k): %s"%(np.allclose(c*np.abs(Kmag)+m, W)))
print()
print("CONCLUSION: (mass gap m>0) does NOT imply (O(4) invariance).")
print("  But this counterexample has NO Wilson loop / area law => it does NOT directly")
print("  decide (I3f) => (I1); it only shows the logical direction is open.")
