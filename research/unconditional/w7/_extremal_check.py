import numpy as np
print("EST PEAK: 0.01 GB")
rng=np.random.default_rng(3)
def rand_su2():
    q=rng.standard_normal(4); q/=np.linalg.norm(q)
    w,x,y,z=q
    return np.array([[w+1j*x, y+1j*z],[-y+1j*z, w-1j*x]])
def expr(A,B,C,D):
    Ai=np.conj(A.T); Bi=np.conj(B.T)
    return np.real(np.trace(Ai@C)+np.trace(Bi@D)-np.trace(Ai@D)-np.trace(Bi@C))
print("=== extremal configuration for  tr(a^-1 c)+tr(b^-1 d)-tr(a^-1 d)-tr(b^-1 c) ===")
print("    fork1: sup = 8 attained at a=-c, b=-d  (equivalently a=c, b=-a)")
for trial in range(5):
    A=rand_su2()
    # a=c=A, b=d=-A
    val=expr(A,-A,A,-A)
    print("  a=c=A, b=d=-A : value = %.12f"%val)
print()
print("  parse: a^-1 c = I -> tr=2 ; b^-1 d = I -> tr=2 ; a^-1 d = a^-1(-a) = -I -> tr=-2 ; b^-1 c = (-a)^-1 a = -I -> tr=-2")
print("  => 2+2-(-2)-(-2) = 8   EXACT, independent of A")
print()
print("=== random sampling underestimates (7.586) because the extremal set has measure zero ===")
best=0
for _ in range(100000):
    A,B,C,D=rand_su2(),rand_su2(),rand_su2(),rand_su2()
    v=expr(A,B,C,D)
    if abs(v)>abs(best): best=v
print("  100k random: sup |.| = %.6f  (true sup = 8)"%abs(best))
print()
print("=== so:  Delta_single = (bt/2)*8 = 4 bt ;  Delta_4link = 16 bt ;  kappa = tanh(Delta/4) = tanh(4 bt) ===")
for bt in (0.5,2.0,5.0):
    print("  beta_t=%-5.1f : kappa=tanh(4*bt)=%.10f   -ln(kappa)=%.6e"%(bt,np.tanh(4*bt),-np.log(np.tanh(4*bt))))
print()
print("=== RETRACTIONS (mine, 2 errors) ===")
print("  E1: I used scipy.special.ive (= I_nu * exp(-|z|)) instead of iv (= I_nu) -> wrong identity.")
print("      TRUE: sum_j (2j+1)(2 I_{2j+1}/bt) chi_j(g) = exp(bt tr(g)/2)   [fork1 correct]")
print("  E2: I used Delta = log(max/min) = 2 bt instead of the Hilbert PROJECTIVE DIAMETER = 4 bt (single link).")
print("      TRUE: Delta = 16 bt (4 links), kappa = tanh(4 bt).")
print("      Direction of conclusion unchanged: beta_t -> infinity => kappa -> 1 => positive-route vacuous.")
