import mpmath as mp
mp.mp.dps = 30
print("EST PEAK: 0.0001 GB")
for beta in [2, 10]:
    print("=== beta =", beta)
    for n in range(1, 14):
        f = lambda th: mp.e**(-beta*(1-mp.cos(th)))*mp.sin(n*th)*mp.sin(th)
        val = (2/mp.pi)*mp.quad(f, [0, mp.pi])
        form = mp.e**(-beta)*(mp.besseli(n-1, beta) - mp.besseli(n+1, beta))
        print(" n=%2d quad=%.12e formula=%.12e diff=%.2e" % (n, float(val), float(form), float(val-form)))
    # series reconstruction at several theta
    for theta in [mp.mpf(1), mp.pi/2, mp.mpf(2)]:
        s = mp.mpf(0)
        for n in range(1, 70):
            fn = mp.e**(-beta)*(mp.besseli(n-1, beta) - mp.besseli(n+1, beta))
            s += fn*mp.sin(n*theta)/mp.sin(theta)
        print("  theta=%.4f series=%.12e true=%.12e" % (float(theta), float(s), float(mp.e**(-beta*(1-mp.cos(theta))))))
