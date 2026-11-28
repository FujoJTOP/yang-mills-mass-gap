import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R58 (third family): Fredholm determinant  D(z)=det(1-zT);  zeros at z=1/lambda_k")
print("  claim:  m = -ln(lambda_2) = ln(z_2)   where z_2 = second-smallest positive zero")
print("="*78)
rng=np.random.default_rng(11)
print("\n%-10s %-14s %-14s %-16s %s"%("rho(=lam2)","m=-ln rho","zeros near 1","ln(z_2)","equal?"))
for rho in (0.9,0.5,0.1,0.01):
    n=30
    ev=np.empty(n); ev[0]=1.0; ev[1]=rho; ev[2:]=rng.uniform(0,rho*0.999,n-2)
    ev.sort(); ev=ev[::-1]
    # D(z) = prod_k (1 - z*ev[k]) ; zeros at 1/ev
    z=[1.0/e for e in ev]
    z.sort()
    z2=z[1]
    print("%-10.4f %-14.8f %-14s %-16.8f %s"%(rho,-np.log(rho),"1/rho=%.4f"%(1/rho),np.log(z2),abs(np.log(z2)+np.log(rho))<1e-12))
print()
print("=== the zeros are at z_k = 1/lambda_k ; z_1 = 1 ; z_2 = 1/lambda_2 ===")
print("=== so (I3f) becomes: the SECOND zero of D sits at ln z_2 ~ C'a  ===")
print()
print("=== does the trace route (third family) give a LOWER bound on m ? ===")
print("  Tr(T^p) = sum lam^p  >=  1 + lam2^p      => lam2 >= (Tr-1)^{1/p}  => m <= ... UPPER")
print("  Tr(T^p) <= 1 + (K-1) lam2^p               => lam2 >= ((Tr-1)/(K-1))^{1/p} => m <= ... UPPER")
print("  => BOTH directions from Tr give UPPER bounds on m.  Tr is A-family.")
print("  => the zero picture is a REFORMULATION, not a route.")
