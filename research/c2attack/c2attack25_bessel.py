# c2attack25_bessel.py -- m=2 Bessel inequality: numerical verification of the [T] proof.
#  Objects (C2ATTACK-18 §1.1, C2ATTACK-23 §2.6):
#    Z_2(theta) = e^{-2 beta} * 2 I_1(2 beta cos(theta/2)) / (2 beta cos(theta/2))     [closed form, fiber integral]
#    Z_2(theta) = e^{-2 beta}(2/beta)^2 sum_n n I_n(beta)^2 sin(n theta)/sin(theta)    [character series]
#    R_2(s) = Z_2(pi-s)/Z_2(s) = f(x)/f(y),  f(z)=I_1(z)/z,  x=2 beta sin(s/2), y=2 beta cos(s/2)
#    Delta_2(s) = -d/dbeta log R_2 = 2c K'(y) - 2s K'(x),  K=log f,  c=cos(s/2), s_=sin(s/2)
#               = [g(y)-g(x)]/beta,  g(z)=z K'(z)=z I_0(z)/I_1(z)-2
#    Lemma: 0 <= g'(z) <= 1  (Riccati comparison with H(z)=sqrt(z^2-z+1))
#  AGENTS.md 7.1 / 7.5.
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: 0.001 GB")


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def f(z):
    return mp.besseli(1, z) / z


def Kp(z):
    """K'(z) = I_1'/I_1 - 1/z = I_0/I_1 - 2/z."""
    return mp.besseli(0, z) / mp.besseli(1, z) - 2 / z


def g(z):
    if z == 0:
        return mp.mpf(0)
    return z * Kp(z)


def gp(z):
    """g'(z) = z + (1-h^2)/z  with h = g+1 = z I_0/I_1 - 1."""
    h = z * mp.besseli(0, z) / mp.besseli(1, z) - 1
    return z + (1 - h * h) / z


print("=== (A) Z_2 closed form vs character series ===")
for beta_s in ["0.5", "1", "10"]:
    beta = mp.mpf(beta_s)
    for th_s in ["0.3", "1.2", "2.0", "2.9"]:
        th = mp.mpf(th_s)
        nmax = 300
        ser = mp.mpf(0)
        for n in range(1, nmax + 1):
            ser += n * mp.besseli(n, beta) ** 2 * mp.sin(n * th) / mp.sin(th)
        ser *= mp.e ** (-2 * beta) * (2 / beta) ** 2
        y = 2 * beta * mp.cos(th / 2)
        cf = mp.e ** (-2 * beta) * 2 * mp.besseli(1, y) / y
        print("  beta=%-4s theta=%-4s  series=%-22s closed=%-22s rel=%s" % (
            beta_s, th_s, mp.nstr(ser, 12), mp.nstr(cf, 12), mp.nstr((ser - cf) / cf, 4)))
guard("A")

print("\n=== (B) Delta_2(s): series vs [g(y)-g(x)]/beta vs 2cos s vs 2(c-s) ===")
for beta_s in ["0.5", "1", "5", "20"]:
    beta = mp.mpf(beta_s)
    print("  beta=%s" % beta_s)
    for k in range(0, 7):
        s = mp.pi / 2 * mp.mpf(k) / 6
        c = mp.cos(s / 2); sn = mp.sin(s / 2)
        x = 2 * beta * sn; y = 2 * beta * c
        D = (g(y) - g(x)) / beta
        print("    s=%-6s Delta2=%-16s 2(c-s)=%-16s 2cos(s)=%-16s ratio D/2cos=%s" % (
            mp.nstr(s, 5), mp.nstr(D, 12), mp.nstr(2 * (c - sn), 12), mp.nstr(2 * mp.cos(s), 12),
            mp.nstr(D / (2 * mp.cos(s)) if s != mp.pi / 2 else mp.mpf(0), 8)))
guard("B")

print("\n=== (C) Lemma check: 0 <= g'(z) <= 1 and g(y)-g(x) <= y-x ===")
worst_hi = mp.mpf(-9); worst_lo = mp.mpf(9); zarg_hi = None; zarg_lo = None
for k in range(-40, 61):
    z = mp.mpf(10) ** (mp.mpf(k) / 20)
    v = gp(z)
    if v > worst_hi:
        worst_hi = v; zarg_hi = z
    if v < worst_lo:
        worst_lo = v; zarg_lo = z
print("  max g' = %s at z=%s   (must be <= 1)" % (mp.nstr(worst_hi, 12), mp.nstr(zarg_hi, 6)))
print("  min g' = %s at z=%s   (should be >= 0)" % (mp.nstr(worst_lo, 12), mp.nstr(zarg_lo, 6)))
print("  H vs h:  min over z of h(z)^2-(z^2-z+1)  (h=z I_0/I_1-1):")
w = mp.mpf(1e9); za = None
for k in range(-40, 61):
    z = mp.mpf(10) ** (mp.mpf(k) / 20)
    h = z * mp.besseli(0, z) / mp.besseli(1, z) - 1
    d = h * h - (z * z - z + 1)
    if d < w:
        w = d; za = z
print("    min = %s at z=%s  (>=0 required)" % (mp.nstr(w, 10), mp.nstr(za, 6)))
w2 = mp.mpf(-9); za2 = None
for k in range(-40, 61):
    z = mp.mpf(10) ** (mp.mpf(k) / 20)
    h = z * mp.besseli(0, z) / mp.besseli(1, z) - 1
    d = (z * z + 1) - h * h
    if d > w2:
        w2 = d; za2 = z
print("    sup(h^2-(z^2+1)) = %s at z=%s  (<=0 required for g'>=0)" % (mp.nstr(w2, 10), mp.nstr(za2, 6)))
# g(y)-g(x) <= y-x
wv = mp.mpf(-9)
for k in range(0, 30):
    x = mp.mpf(10) ** (mp.mpf(k) / 10) * mp.mpf("0.01")
    y = 10 * x
    d = (g(y) - g(x)) - (y - x)
    if d > wv:
        wv = d
print("  max over (x,y=10x) of [g(y)-g(x)-(y-x)] = %s  (<=0 required)" % mp.nstr(wv, 10))
guard("C")

print("\n=== (D) sharpness at s=0 (beta large): Delta_2(0) -> ? and bound 2(c-s)-> 2 ===")
for beta_s in ["1", "10", "100", "1000"]:
    beta = mp.mpf(beta_s)
    x = mp.mpf(0); y = 2 * beta
    D = (g(y) - g(0)) / beta
    print("  beta=%-6s Delta_2(0)=%s   (<=2, and -> 2)" % (beta_s, mp.nstr(D, 12)))
print("\ndone %.1fs" % (time.time() - t0))
