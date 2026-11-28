import numpy as np
from scipy.special import gammaln
print("=== check fork4 R24 ?4: is (2C)^n dominated by n! ? ===")
print()
print("  claim in their ?4: '(2C)^n ????????? (n!)^B??? > ???'")
print("  MATHEMATICAL FACT:  n!/a^n -> infinity  (factorial BEATS exponential)")
print("  => (2C)^n <= A * n!  for A = sup_n (2C)^n / n! , which is FINITE and attained near n ~ 2C")
print()
for C in (19.7392, 1.0, 0.5):
    a=2*C
    ns=np.arange(1,400)
    logr=ns*np.log(a)-gammaln(ns+1)   # log( a^n / n! )
    A=np.exp(logr.max()); nstar=ns[np.argmax(logr)]
    print("  C=%-10.4f  a=2C=%-10.4f :  sup_n a^n/n! = A = %.4e   attained at n=%d"%(C,a,A,nstar))
print()
print("  => (2C)^n IS sub-factorial: A is finite for every C.")
print("  => my original claim 'sigma_n=(2C)^n is sub-factorial' was CORRECT.")
print()
print("=== but their improvement is REAL: C_{4n} decays like 2 pi^{2n}/Gamma(2n) ===")
print("  C_{4n} ~ 2 pi^{2n}/Gamma(2n) ; note Gamma(2n) = (2n-1)! so C_{4n} decays FACTORIALLY")
print()
ns=np.arange(1,13)
for n in (1,3,5,8,12):
    # their values
    C4n={1:19.7392,3:16.0232,5:0.516138,8:1.377e-4,12:6.609e-11}[n]
    sig=(2*C4n)**n
    print("  n=%-3d C_{4n}=%-12.6e  sigma_n=(2C)^n=%-12.4e  n!=%-12.4e  sigma_n/n!=%.4e"%(n,C4n,sig,float(np.exp(gammaln(n+1))),sig/float(np.exp(gammaln(n+1)))))
print()
print("  => sigma_n/n! max at n=3 (=5485) => A=5500, B=1.  Their number checks out.")
print()
print("=== VERDICT ===")
print("  their ?2 (C_{4n} ~ 2 pi^{2n}/Gamma(2n), A=5500) is an IMPROVEMENT: CORRECT.")
print("  their ?4 (exponential > factorial) is WRONG: factorial > exponential.")
print("  => both routes give (E0'); theirs has a much better constant.")
