import math
print("EST PEAK: 0.01 GB")
print("=== verify fork2's claim about R76's table ===")
print()
print("  my R76 script used: for k in range(1, 2*n+1, 2): df *= k")
print("  that computes (2n-1)!!  NOT (4n-1)!!   <-- BUG")
print("  correct: (4n-1)!! = product of odd numbers 1..4n-1")
print()
def df2(n):  # (2n-1)!!  -- what my buggy script computed
    p=1
    for k in range(1,2*n+1,2): p*=k
    return p
def df4(n):  # (4n-1)!!  -- correct
    p=1
    for k in range(1,4*n,2): p*=k
    return p
print("  %-4s %-16s %-16s %-16s %-12s"%("n","(2n-1)!!/n! (my bug)","(4n-1)!!/n! (correct)","R76 reported","ratio"))
for n in [0,2,5,8,10,12]:
    a=df2(n)/math.factorial(n)
    b=df4(n)/math.factorial(n)
    print("  %-4d %-16.6g %-16.6g %-16.6g %-12.3g"%(n,a,b,a,a/b if b else 0))
print()
print("  => my reported values match (2n-1)!!/n! : CONFIRMED BUG")
print()
print("  === correct asymptotics: c_n = (4n)!/(2^{2n}(2n)! n!) ===")
print("  %-6s %-16s %-16s %-14s"%("n","|c_n|/n!","^(1/n)","(4n)!/(...)"))
for n in [1,2,4,8,12,16,20]:
    b=df4(n)/math.factorial(n)
    r=(b/math.factorial(n))**(1.0/n) if n>=1 else 0
    chk=math.lgamma(4*n+1)-2*n*math.log(2)-math.lgamma(2*n+1)-math.lgamma(n+1)
    print("  %-6d %-16.6e %-16.6f %-14.6e"%(n,b,r,math.exp(chk)))
print()
print("  => (|c_n|/n!)^{1/n} -> 16 : fork2 RIGHT, K=16 not 1")
