import mpmath as mp
mp.mp.dps = 120

def ratios(beta):
    b = mp.mpf(beta); N = 400
    v = [mp.mpf(0)]*(N+2); v[N] = mp.mpf(1)
    for n in range(N,0,-1):
        v[n-1] = v[n+1] + (2*n/b)*v[n]
    I0 = v[0]
    return [v[n]/I0 for n in range(N+1)]

def f_of(beta, m):
    r = ratios(beta); Z=mp.mpf(1); A=mp.mpf(0); B=mp.mpf(0)
    for n in range(1, 300):
        x = r[n]**m
        Z += 2*x; A += 2*n*n*x; B += 2*n**4*x
    return (B-A)*Z/(3*A*A)

for beta in ["0.01","0.03"]:
    for m in [16, 18, 19.5, 20, 20.5, 22]:
        m = mp.mpf(m)
        val = f_of(beta, m)
        h = mp.mpf('0.01')
        d = (f_of(beta, m+h)-f_of(beta, m-h))/(2*h)
        print("beta=%s m=%s : f=%s  f'=%s" % (beta, mp.nstr(m,4), mp.nstr(val,10), mp.nstr(d,8)))
