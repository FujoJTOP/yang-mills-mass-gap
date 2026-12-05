import math
print("EST PEAK: %.6f GB" % (1e-6))
N=16
def jmul(v,a,b2):
    w=[0.0]*N
    for i in range(N):
        w[i]+=a[i]*v[i]
        if i+1<N: w[i]+=math.sqrt(b2[i+1])*v[i+1]
        if i-1>=0: w[i]+=math.sqrt(b2[i])*v[i-1]
    return w
a=[2*n+2 for n in range(N)]; b2=[n*(n+1) for n in range(N)]
v=[0.0]*N; v[0]=1.0
err=[]
for k in range(9):
    err.append(abs(v[0]-math.factorial(k+1))); v=jmul(v,a,b2)
print("check1 max|m_k - Gamma(k+2)| k<=8 = %.3e" % max(err))
a1=[a[n+1] if n+1<N else 2*N for n in range(N)]
b21=[0.0]+[b2[n+1] if n+1<N else 0.0 for n in range(1,N)]
v=[0.0]*N; v[0]=1.0
mom1=[]
for k in range(6):
    mom1.append(v[0]); v=jmul(v,a1,b21)
print("nu1 moments m'_0..m'_5 =", ["%.6f"%x for x in mom1])
print("  mean = %.6f (a_1=4) ; var = %.6f (b_2^2=6)" % (mom1[1], mom1[2]-mom1[1]**2))
print("J1 b^2 [1..5] =", [b2[n+1] for n in range(1,6)], " ; Lag(alpha=3) m(m+3) =", [m*(m+3) for m in range(1,6)], " ; diff = +2")
print("\n x        Q=pi x e^-x   dens=Q/(2pi(P^2+Q^2)) at P=-1")
for x in [1e-8,1e-6,1e-4,1e-2,0.5,2.0,10.0]:
    Q=math.pi*x*math.exp(-x); P=-1.0
    print("%.0e  %.3e  %+.3e" % (x,Q,Q/(2.0*math.pi*(P*P+Q*Q))))
print("\nNOTE: dens>0 for EVERY real P because Q>0.")
