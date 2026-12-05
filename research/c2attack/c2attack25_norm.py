import mpmath as mp
mp.mp.dps = 40
NMAX = 260
for m,bs in [(4,"1"),(4,"20"),(2,"1")]:
    beta = mp.mpf(bs); m = mp.mpf(m)
    I = [mp.besseli(n,beta) for n in range(0,NMAX+2)]
    I1 = I[1]
    r = [I[n]/I1 for n in range(0,NMAX+2)]; r[1]=mp.mpf(1)
    D0=mp.mpf(0); P0=mp.mpf(0)
    for n in range(1,NMAX+1):
        base = r[n]**int(m)
        pr = r[n]**(int(m)-1)*(r[n-1]+r[n+1])/2
        D0 += n*base*n; P0 += n*pr*n
    psi0 = m + m/beta - m*P0/D0
    # normalized-density variant: -d/dbeta log w_b = psi + m*E_nu[A]
    EnuA = 1 - I[0]/I[1] + 2/beta
    print("m=%s beta=%s : psi(0) [Z_beta unnorm] = %s ; +m*Enu[A] = %s ; Enu[A]=%s ; phi_b(0)=0" % (
        m, bs, mp.nstr(psi0,10), mp.nstr(psi0+m*EnuA,10), mp.nstr(EnuA,8)))
