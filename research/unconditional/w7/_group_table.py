import numpy as np
print("EST PEAK: 0.01 GB")
# Convention (from docs/conditional-theorem.md ?1 + fork2's c_req=6pi^2/(11N)):
#   beta = 2*Nc/g^2,  Nc = dim f
#   b0   = 11*h^vee/(48 pi^2)
#   c_req = 1/(8 b0) = 6 pi^2/(11 h^vee)
#   exponent at c_d=c_req :  c_req*beta = 12 pi^2 Nc/(11 h^vee g^2)  =>  S_req = 12 pi^2 Nc/(11 h^vee)/g^2
#   Bogomolny bound       :  S_min = 8 pi^2/g^2
#   rho := S_req/S_min    = 3 Nc/(22 h^vee)
print("=== check vs fork-2 value (SU(2): 3/22 = %.10f) ==="%(3/22))
groups = [
 ("SU(2)=A1", 2, 2), ("SU(3)=A2",3,3), ("SU(4)=A3",4,4), ("SU(5)=A4",5,5), ("SU(6)=A5",6,6),
 ("SU(7)=A6",7,7), ("SU(8)=A7",8,8), ("SU(9)=A8",9,9), ("SU(10)",10,10),
 ("Sp(4)=C2",4,3), ("Sp(6)=C3",6,4), ("Sp(8)=C4",8,5), ("Sp(10)=C5",10,6),
 ("SO(7)=B3",7,5), ("SO(9)=B4",9,7), ("SO(11)=B5",11,9), ("SO(13)=B6",13,11),
 ("SO(8)=D4",8,6), ("SO(10)=D5",10,8), ("SO(12)=D6",12,10), ("SO(14)=D7",14,12),
 ("G2",7,4), ("F4",26,9), ("E6",27,12), ("E7",56,18), ("E8",248,30),
]
print()
print("%-12s %6s %6s  %-14s %s"%("group","dim_f","h_vee","rho=S_req/S_min","Bogomolny obstruction?"))
print("-"*72)
bad=[]
for (nm, nf, hv) in groups:
    rho = 3.0*nf/(22.0*hv)
    obs = rho < 1.0
    if not obs: bad.append((nm,nf,hv,rho))
    print("%-12s %6d %6d  %-14.8f %s"%(nm,nf,hv,rho, "YES (blocked)" if obs else "*** NO -> NOT blocked ***"))
print()
print("=== groups where the Bogomolny/tunneling obstruction does NOT apply (rho >= 1) ===")
if bad:
    for (nm,nf,hv,r) in bad: print("  %s : dim_f=%d h_vee=%d rho=%.8f"%(nm,nf,hv,r))
else:
    print("  none")
print()
print("=== also: is c_req itself in C = {0} U {2n pi^2/k : n>=1, k in (1/2)Z>0} ? ===")
print("  c_req = 6 pi^2/(11 h_vee) = 2n pi^2/k  <=>  k = 11 h_vee n/3")
for (nm,nf,hv) in groups:
    ks=[(n, 11.0*hv*n/3.0) for n in (1,2,3,6)]
    ok=[(n,k) for (n,k) in ks if abs(2*k-round(2*k))<1e-12]
    print("  %-10s h_vee=%-3d  2k=22 h_vee n/3 must be integer -> n=3 gives k=%.4f, 2k=%.4f  %s"%(
        nm,hv,11.0*hv,22.0*hv,"OK (integer)" if abs(22.0*hv-round(22.0*hv))<1e-12 else "NOT integer"))
