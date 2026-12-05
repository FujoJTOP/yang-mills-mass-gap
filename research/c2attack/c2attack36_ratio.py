import mpmath as mp
mp.mp.dps = 40
PI = mp.pi
def vals(cs, beta, m):
    b = mp.mpf(beta); c = mp.mpf(cs); s = c/b; t = PI - s
    delta = 2*b*m*mp.sin(PI/m)*mp.sin(s/m)
    rho = (mp.cos(t/m)/mp.cos((2*PI-t)/m))**(mp.mpf(m-1)/2)*mp.sin((2*PI-t)/m)/mp.sin(t/m)
    x = rho*mp.e**(-delta)
    dS = x*(delta/b)/(1-x)
    exact = b**3*abs(dS)/(2*mp.cos(s))
    sig = mp.sin(PI/m)
    D = 2*sig*c
    form = b**2*sig*c*mp.e**(-D)/(1-mp.e**(-D))
    return exact, form, exact/form
for beta in (200, 6):
    print("beta=", beta)
    for m in (4,9,16):
        row=[]
        for cs in ("0.1","0.5","1","2","5"):
            e,f,r = vals(cs, beta, m)
            row.append(float(r))
        print(" m=%2d "%m + "  ".join("%.3f"%r for r in row))
