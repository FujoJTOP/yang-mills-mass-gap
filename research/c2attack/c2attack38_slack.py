import mpmath as mp
mp.mp.dps = 50
print("EST PEAK: < 100 MB")
for beta in ["50","200","1000"]:
    b = mp.mpf(beta); N = max(200, int(6*float(b))+200)
    v=[mp.mpf(0)]*(N+2); v[N]=mp.mpf(1)
    for n in range(N,0,-1):
        v[n-1]=v[n+1]+(2*n/b)*v[n]
    I0=v[0]; r=[v[n]/I0 for n in range(N+1)]
    ne=N-60
    p=[None]+[r[n-1]/r[n] for n in range(1,ne+2)]
    best=None
    for n in range(1,ne):
        d=p[n+1]-p[n]-1/b
        best=(n,d) if best is None or d<best[1] else best
    print("beta=%s N=%d ne=%d : min slack = %.6e at n=%d ; p_1=%s p_2=%s" % (beta,N,ne,float(best[1]),best[0],mp.nstr(p[1],8),mp.nstr(p[2],8)))
