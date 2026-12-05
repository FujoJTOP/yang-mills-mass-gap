# -*- coding: utf-8 -*-
# C2ATTACK-31 part 10: exact endpoint limits L''(u->+1) and L''(u->-1) for the required table
import time, mpmath as mp
t0=time.time()
EST_PEAK=10*10*8
print("EST PEAK: tiny MB"); assert EST_PEAK<3e9

def cs_mp(beta,N,dps=50):
    mp.mp.dps=dps
    b=mp.mpf(beta)
    r=[mp.mpf(0)]*(N+2)
    for n in range(N,-1,-1):
        r[n]=1/(2*(n+1)/b + r[n+1])
    c=[mp.mpf(1)]
    for n in range(1,N+1): c.append(c[-1]*r[n-1])
    return c

def endpoints(beta,m,N,dps):
    c=cs_mp(beta,N,dps)
    P=mp.mpf(1); S2=mp.mpf(0); S4=mp.mpf(0)      # theta=0
    Q=mp.mpf(1); T2=mp.mpf(0); T4=mp.mpf(0)      # theta=pi (alternating)
    for n in range(1,N+1):
        cn=c[n]**m
        if cn==0: continue
        P+=2*cn; S2+=n*n*cn; S4+=n**4*cn
        s=(-1)**n
        Q+=2*s*cn; T2+=n*n*s*cn; T4+=n**4*s*cn
    P2=-2*S2; P4=2*S4
    A2=-2*T2; A4=2*T4
    Lp1=(P2+P4)/(3*P)-(P2/P)**2
    Lm1=(A2+A4)/(3*Q)-(A2/Q)**2
    return Lp1,Lm1
print("="*96)
print(" exact endpoint limits   L''(u->+1)  and  L''(u->-1)")
print("="*96)
print("  beta    m     L''(+1)                 L''(-1)")
for beta,N,dps in [(0.1,120,40),(1,120,40),(2.3,120,40),(10,150,40),(50,240,150)]:
    for m in [1,2,3,4,9,16]:
        a,b=endpoints(beta,m,N,dps)
        print("  %-6g  %-3d  %+.12e   %+.12e"%(beta,m,float(a),float(b)))
    print("  "+"-"*80)
print("DONE %.1fs"%(time.time()-t0))
