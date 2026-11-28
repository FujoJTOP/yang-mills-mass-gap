import numpy as np
from scipy.special import ive   # ive(nu,x) = iv(nu,x) * exp(-x)  -> ratio unchanged
print("EST PEAK: 0.01 GB")
print("=== check: beta*(1 - I_n/I_1) -> (n^2-1)/2   (use ive, ratio identical) ===")
print("%-4s %-10s %-12s %-12s %-12s %-12s"%("n","(n^2-1)/2","b=1e2","b=1e3","b=1e4","b=1e5"))
for n in (2,3,4,5,6,8,10,20):
    pred=(n*n-1)/2.0
    row=[]
    for b in (1e2,1e3,1e4,1e5):
        ratio=ive(n,b)/ive(1,b)
        row.append(b*(1-ratio))
    print("%-4d %-10.1f %-12.8f %-12.8f %-12.8f %-12.8f"%(n,pred,row[0],row[1],row[2],row[3]))
print()
print("=== ?? [T] ===")
print("  (H2) ??????????? K ???? k_n = 1 - (n^2-1)/(2 beta) + O(beta^-2)?n = ???????")
print("  => s_n = n^2 - 1 ?????? 0 < s_i < S < inf  => (H2) ??")
print("  SU(2) ???n = j+1 => s = (j+1)^2-1 = j^2+2j  ????2 ?????j=0..5 ???")
print("  E8 ?? 248 ? => s_248 = 248^2-1 = %d"%(248*248-1))
