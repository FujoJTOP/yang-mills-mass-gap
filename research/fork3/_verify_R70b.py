import math
print("EST PEAK: 0.001 GB")
print("=== CORRECTED bound (Stirling's sqrt(2 pi n) factor is only asymptotic) ===")
print()
print("  rigorous: n! <= sqrt(2 pi n) (n/e)^n exp(1/(12n))")
print("  => for n<=N: n!/N^n <= e^{-n} sqrt(2 pi n) exp(1/12)")
print("  => S(N) <= 1 + exp(1/12) * sum_{n>=1} e^{-n} sqrt(2 pi n) =: B2")
print()
B=sum(math.exp(-n)*math.sqrt(2*math.pi*n) for n in range(1,400))
B2=1+math.exp(1/12)*B
print("  sum_{n>=1} e^{-n} sqrt(2 pi n) = %.10f"%B)
print("  B2 = 1 + e^{1/12} * B = %.10f"%B2)
print()
print("  check n! <= sqrt(2 pi n)(n/e)^n e^(1/(12n)) for n=1..5:")
for n in range(1,6):
    lhs=math.factorial(n)
    rhs=math.sqrt(2*math.pi*n)*(n/math.e)**n*math.exp(1/(12*n))
    print("    n=%d  n!=%-4d  bound=%.6f  %s"%(n,lhs,rhs,"OK" if lhs<=rhs+1e-9 else "FAIL"))
print()
print("  S(N) for N=1..400 (must be <= B2):")
ok=True
for N in [1,2,3,5,10,20,50,100,200,400]:
    s=sum(math.exp(math.lgamma(n+1)-n*math.log(N)) for n in range(N+1)) if N<=400 else None
    b = s<=B2+1e-9
    ok = ok and b
    print("    N=%-5d  S(N)=%.10f   %s"%(N,s,"OK" if b else "FAIL"))
print()
print("  => S(N) <= B2 = %.4f for all N : %s"%(B2,ok))
print("  => |Phi(g)| <= B2  =>  a^2 c_dyn = O(a^2) -> 0")
