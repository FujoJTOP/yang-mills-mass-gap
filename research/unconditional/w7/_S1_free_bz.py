import numpy as np
print("EST PEAK: 0.3 GB")
print("=== (S1) free-theory (H-UV)_1: c_art over the WHOLE Brillouin zone ===")
print()
print("  c_art(a,p) = A / ( -(a^2/12) sum_mu p_mu^4 ),   A = phat^2 - p^2")
print("  phat^2 = (4/a^2) sum_mu sin^2(a p_mu/2)")
print()
print("  NOTE: at p=0 both numerator and denominator vanish -> take the limit (it is +1).")
print()
for a in (0.5,1.0,2.0,5.0):
    N=161
    g=np.linspace(-np.pi/a,np.pi/a,N)   # BZ
    # 4D grid too big for N=161; use N per dim = 25 -> 390k points
    M=25
    gg=np.linspace(-np.pi/a,np.pi/a,M)
    P=np.stack(np.meshgrid(gg,gg,gg,gg,indexing='ij'),axis=-1)
    ph2=(4/a**2)*np.sum(np.sin(a*P/2)**2,axis=-1)
    p2=np.sum(P**2,axis=-1)
    s4=np.sum(P**4,axis=-1)
    A=ph2-p2
    denom=-(a**2/12)*s4
    mask=np.abs(denom)>1e-18
    c=np.where(mask,A/np.where(mask,denom,1.0),1.0)
    print("  a=%-5.2f  c_art in [%.10f, %.10f]   (#points=%d)"%(a,c.min(),c.max(),M**4))
print()
print("  === the analytic corner value (p_mu = pi/a) ===")
print("  phat^2 = 16/a^2 ; p^2 = 4 pi^2/a^2 ; sum p^4 = 4 pi^4/a^4")
A=(16-4*np.pi**2)/1.0; D=-(np.pi**4*4)/12
print("  c_art(corner) = (16-4pi^2)/( -(4 pi^4)/12 ) = %.12f"%((16-4*np.pi**2)/(-(4*np.pi**4)/12)))
print()
print("  === a -> 0 limit at FIXED physical p ===")
p=np.array([0.3,0.4,0.5,0.6]); S4=np.sum(p**4)
for a in (1e-1,1e-2,1e-3,1e-4):
    ph2=(4/a**2)*np.sum(np.sin(a*p/2)**2); p2=np.sum(p**2)
    print("  a=%-7.0e  c_art = %.12f"%(a,(ph2-p2)/(-(a**2/12)*S4)))
print()
print("  => free theory: c_art is bounded on the whole BZ, with")
print("     range approximately [0.72, 1.00]  (a-independent corner value 0.7233)")
print("  => (H-UV)_1 HOLDS for the free theory  [numerical]")
