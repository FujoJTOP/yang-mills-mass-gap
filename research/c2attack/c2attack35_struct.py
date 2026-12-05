# C2ATTACK-35 helper: structure of f(m) = (B-A)Z/(3A^2) in real m; zeros in z>1; covariance route
import mpmath as mp
import time

mp.mp.dps = 80
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 100 MB")


def ratios(beta):
    b = mp.mpf(beta)
    N = max(50, int(3.2 * float(b)) + 80)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


def moments_real(beta, m):
    r, N = ratios(beta)
    Z = mp.mpf(0); A = mp.mpf(0); B = mp.mpf(0)
    for n in range(1, N + 1):
        x = r[n] ** m
        Z += x; A += n * n * x; B += n ** 4 * x
    return Z, A, B


def f_of_m(beta, m):
    Z, A, B = moments_real(beta, m)
    return (B - A) * Z / (3 * A * A)


print("== [A] f(m) = (B-A)Z/(3A^2) along REAL m (M <=> f <= 1; f(1)=1) ==")
for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50), mp.mpf(100)]:
    ms = [mp.mpf(1) + mp.mpf(k) / 10 for k in range(0, 31)]
    fs = []
    for m in ms:
        guard()
        fs.append(f_of_m(beta, m))
    inc = sum(1 for i in range(len(fs) - 1) if fs[i + 1] > fs[i])
    print("beta=%7s f(1)=%s f(1.1)=%s f(2)=%s f(3)=%s f(4)=%s ; #increases=%d/%d"
          % (mp.nstr(beta, 5), mp.nstr(fs[0], 8), mp.nstr(fs[1], 8), mp.nstr(fs[10], 8),
             mp.nstr(fs[20], 8), mp.nstr(fs[30], 8), inc, len(fs) - 1))

print("== [B] covariance route: need 2(E4-mu)Cov(n^2,phi) <= mu Cov(n^4-n^2,phi) ==")
# phi_n = -log c_n ; nu_m ∝ c_n^m = e^{-m phi}
for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]:
    r, N = ratios(beta)
    phi = [mp.mpf(0)] + [-mp.log(r[n]) for n in range(1, N + 1)]
    for m in [1, 2, 3, 5]:
        guard()
        w = [r[n] ** m for n in range(N + 1)]
        Zn = mp.mpf(0)
        for n in range(1, N + 1):
            Zn += 2 * w[n]
        Zn += w[0]
        mu = mp.mpf(0); E4 = mp.mpf(0); c2 = mp.mpf(0); c42 = mp.mpf(0); Ephi = mp.mpf(0)
        for n in range(1, N + 1):
            p = 2 * w[n] / Zn
            mu += p * n * n
            E4 += p * n ** 4
            c2 += p * n * n * phi[n]
            c42 += p * (n ** 4 - n * n) * phi[n]
            Ephi += p * phi[n]
        c2 -= mu * Ephi
        c42 -= (E4 - mu) * Ephi
        lhs = 2 * (E4 - mu) * c2
        rhs = mu * c42
        print("beta=%6s m=%d : mu=%s E4-mu=%s  2(E4-mu)C2=%s  mu*C42=%s  ok=%s"
              % (mp.nstr(beta, 5), m, mp.nstr(mu, 8), mp.nstr(E4 - mu, 8),
                 mp.nstr(lhs, 8), mp.nstr(rhs, 8), lhs <= rhs))

print("== [C] zeros of g(z)=sum_n r_n^m T_n(1-2z) on z>1 (m=3) ==")


def gval(beta, m, z):
    r, N = ratios(beta)
    u = 1 - 2 * z
    Tm2, Tm1 = mp.mpf(1), u
    s = r[0] ** m * Tm2 + 2 * r[1] ** m * Tm1
    for n in range(2, N + 1):
        Tn = 2 * u * Tm1 - Tm2
        s += 2 * r[n] ** m * Tn
        Tm2, Tm1 = Tm1, Tn
    return s


for beta in [mp.mpf(1), mp.mpf(5)]:
    for m in [2, 3, 4]:
        guard()
        zs = [mp.mpf(1) + mp.mpf(30) * i / 120 for i in range(1, 121)]
        vals = [gval(beta, m, z) for z in zs]
        roots = []
        for i in range(len(vals) - 1):
            if vals[i] == 0:
                roots.append(zs[i])
            elif vals[i] * vals[i + 1] < 0:
                a, b = zs[i], zs[i + 1]
                for _ in range(60):
                    c = (a + b) / 2
                    if gval(beta, m, a) * gval(beta, m, c) <= 0:
                        b = c
                    else:
                        a = c
                    guard()
                roots.append((a + b) / 2)
        print("beta=%5s m=%d : first zeros in (1,31): %s"
              % (mp.nstr(beta, 4), m, [mp.nstr(x, 8) for x in roots[:6]]))

print("== [D] -- exact m=2 zeros for comparison: 1 + j_{0,k}^2/(2 beta^2) ==")
for beta in [mp.mpf(1), mp.mpf(5)]:
    js = [mp.besseljzero(0, k) for k in range(1, 5)]
    print("beta=%s : %s" % (mp.nstr(beta, 4),
                            [mp.nstr(1 + js[k - 1] ** 2 / (2 * beta ** 2), 8) for k in range(1, 5)]))

print("DONE %.1fs" % (time.time() - T0))
