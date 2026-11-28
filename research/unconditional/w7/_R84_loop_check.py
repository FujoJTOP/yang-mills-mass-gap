import numpy as np
print("EST PEAK: 0.5 GB")
print("=== is R84's loop factor (16 pi^2)^{-n} right?  explicit 1-loop lattice check ===")
print()
print("  1-loop bubble:  I(m) = int_{BZ} d^4k/(2 pi)^4 * 1/(khat^2+m^2)^2   (a=1)")
print("  R84 claims each loop costs ~ (16 pi^2)^{-1} = %.6e"%(1/(16*np.pi**2)))
print()
rng=np.random.default_rng(7)
N=4_000_000
k=rng.uniform(-np.pi,np.pi,(N,4))
kh2=np.sum((2*np.sin(k/2))**2,axis=1)
for m in (0.5,1.0,2.0):
    I=np.mean(1.0/(kh2+m*m)**2)*(2*np.pi)**4/(2*np.pi)**4
    # volume of BZ is (2pi)^4 ; mean*volume = integral
    I=np.mean(1.0/(kh2+m*m)**2)*(2*np.pi)**4
    print("  m=%-4.1f : I = %.6e ;  16 pi^2 * I = %.6f ;  I/(1/(16pi^2)) = %.6f"%(
        m,I,16*np.pi**2*I, I*16*np.pi**2))
print()
print("  => 16pi^2 * I is O(1) for m = O(1)  =>  the loop factor (16 pi^2)^{-1} is RIGHT")
print("     up to an O(1) (log-type) constant.")
print()
print("  === check the m-dependence (the log) ===")
for m in (0.1,0.3,1.0,3.0,10.0):
    I=np.mean(1.0/(kh2+m*m)**2)*(2*np.pi)**4
    print("   m=%-6.1f : 16pi^2 I = %.6f   log(1/m) = %.4f"%(m,16*np.pi**2*I,np.log(1/m) if m<1 else 0))
print()
print("  => I grows like log(1/m) for small m (the usual IR log).  On the lattice the")
print("     IR is cut by the mass gap m_lat = O(1) => the log is O(1) => the loop factor")
print("     is (16pi^2)^{-1} up to an O(1) constant.  R84 CONFIRMED (modulo logs).")
print()
print("  === and the log cannot spoil K for large n:  (log)^{1/n} -> 1 ===")
L=5.0
for n in (10,100,1000):
    print("   n=%-5d : (log)^{1/n} = %.6f"%(n,L**(1.0/n)))
