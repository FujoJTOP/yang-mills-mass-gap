import numpy as np
from mpmath import mp, mpf, besseli, sin, cos, pi as MPI
mp.dps = 60
def m6_mp(beta, m, theta, K):
    beta=mpf(beta); th=mpf(theta)
    I1=besseli(1,beta)
    rho=[mpf(0)]*(K+3)
    for n in range(1,K+1):
        rho[n]=mpf(n)*besseli(n,beta)/I1
    # chi via recurrence
    c=cos(th); chi=[mpf(0)]*(K+2)
    chi[1]=mpf(1)
    if K>=2: chi[2]=2*c
    for n in range(3,K+1): chi[n]=2*c*chi[n-1]-chi[n-2]
    den=mpf(0); num=mpf(0)
    for n in range(1,K+1):
        dimfac=mpf(n)**(1-m)
        den+=rho[n]**m*dimfac*chi[n]
        num+=mpf(1)/2*(rho[n-1]+rho[n+1])*rho[n]**(m-1)*dimfac*chi[n]
    return m*(1-num/den)
print("mpmath m=4 profile (b=2):")
print(" beta | K | theta=1.5708 | theta=2.37 | theta=pi-1e-3")
for beta in (10.0,15.0,20.0,25.0,30.0):
    K=int(12*np.sqrt(beta))+60
    vals=[m6_mp(beta,4,t,K) for t in (np.pi/2,2.37,np.pi-1e-3)]
    print("%5.1f | %d | %.8f | %.8f | %.8f"%(beta,K,vals[0],vals[1],vals[2]))
