import numpy as np
from fractions import Fraction as F
print("EST PEAK: 0.01 GB")
# fork2 THEOREM-MODEL-CLASS-CLOSURE.md ?3.1 (SU(2) conventions):
#   beta = 4/g^2  (SU(2));  S = 8 pi^2/(k g^2);  c_d = S/beta = 2 pi^2/k
# General G (conditional-theorem.md ?1): beta = 2 dim_f/g^2
#   => c_d = S/beta = 8 pi^2/(k g^2) * g^2/(2 dim_f) = 4 pi^2/(k dim_f)
#   c_req = 6 pi^2/(11 h^vee)
#   match c_d = c_req  <=>  4/(k dim_f) = 6/(11 h^vee)  <=>  k_req = 22 h^vee/(3 dim_f) = 1/rho
#   check SU(2): k_req = 22*2/(3*2) = 22/3  -- matches fork2's "needed k=22/3"
print("=== sanity: SU(2) k_req = 22/3 = %.6f  (fork2's stated 'needed k=22/3') ==="%(22/3))
# physically realised sector indices, per fork2's table:
#   instanton k=1 ; sphaleron k=3 ; I-Ibar streamline k in [1/2, 1]
def matched(kreq):
    if kreq is None: return False, ""
    if abs(kreq-1.0)<1e-12: return True,"instanton (k=1)"
    if abs(kreq-3.0)<1e-12: return True,"sphaleron (k=3)"
    if 0.5-1e-12 <= kreq <= 1.0+1e-12: return True,"I-Ibar streamline k in [1/2,1]"
    return False,""
groups=[("SU(2)=A1",2,2),("SU(3)=A2",3,3),("SU(4)=A3",4,4),("SU(5)=A4",5,5),("SU(6)=A5",6,6),
 ("SU(8)=A7",8,8),("SU(10)",10,10),
 ("Sp(4)=C2",4,3),("Sp(6)=C3",6,4),("Sp(8)=C4",8,5),("Sp(10)=C5",10,6),
 ("SO(7)=B3",7,5),("SO(9)=B4",9,7),("SO(11)=B5",11,9),("SO(13)=B6",13,11),
 ("SO(8)=D4",8,6),("SO(10)=D5",10,8),("SO(12)=D6",12,10),("SO(14)=D7",14,12),
 ("G2",7,4),("F4",26,9),("E6",27,12),("E7",56,18),("E8",248,30)]
print()
print("%-12s %6s %6s %-10s %-12s %-10s %s"%("group","dim_f","h_vee","rho","k_req=1/rho","Bogomolny?","sector match?"))
print("-"*100)
winners=[]
for (nm,nf,hv) in groups:
    rho=F(3*nf,22*hv); kreq=F(22*hv,3*nf)
    bog = rho < 1
    mt,why = matched(float(kreq))
    ok = (not bog) and mt
    if ok: winners.append((nm,nf,hv,float(rho),kreq,why))
    print("%-12s %6d %6d %-10.6f %-12s %-10s %s"%(
        nm,nf,hv,float(rho),str(kreq), "BLOCKED" if bog else "free", why if mt else "-"))
print()
print("=== ?????Bogomolny ???????????? ===")
if winners:
    for w in winners: print("  %s : dim_f=%d h_vee=%d rho=%.6f k_req=%s  (%s)"%(w[0],w[1],w[2],w[3],w[4],w[5]))
else:
    print("  none")
print()
print("=== E8 ?? ===")
print("  rho(E8)  = 744/660 = %.10f  (>1 => Bogomolny ??)"%(744/660))
print("  k_req(E8)= 22*30/(3*248) = %s = %.10f  (???? [1/2,1] ? %s)"%(
    str(F(22*30,3*248)), 22*30/(3*248), "YES" if 0.5<=22*30/(3*248)<=1.0 else "NO"))
