# C2ATTACK-38 explore: structure of f(m,beta)=(B-A)Z/(3A^2), moments, derivatives in m
import mpmath as mp
import time

mp.mp.dps = 70
T0 = time.time()


def guard(tmax=200.0):
    if time.time() - T0 > tmax:
        print("TIME GUARD"); raise SystemExit(3)


print("EST PEAK: < 200 MB")


def ratios(beta):
    b = mp.mpf(beta)
    N = max(60, int(4.0 * float(b)) + 80)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)], N


def stats(beta, m):
    """under nu_m: Z (full sum), A, B, mu, E4, phi-covariances"""
    r, N = ratios(beta)
    phi = [mp.mpf(0)] + [-mp.log(r[n]) for n in range(1, N + 1)]
    w = [r[n] ** m for n in range(N + 1)]
    Z = mp.mpf(1)
    A = mp.mpf(0); B = mp.mpf(0)
    PA = mp.mpf(0)   # sum n^2 w phi
    PB = mp.mpf(0)   # sum n^4 w phi
    PZ = mp.mpf(0)   # sum w phi
    for n in range(1, N + 1):
        x = w[n]
        Z += 2 * x
        A += 2 * n * n * x
        B += 2 * n ** 4 * x
        PZ += 2 * x * phi[n]
        PA += 2 * n * n * x * phi[n]
        PB += 2 * n ** 4 * x * phi[n]
    mu = A / Z; E4 = B / Z
    Ephi = PZ / Z
    c2 = PA / Z - mu * Ephi          # Cov(n^2,phi)
    c42 = PB / Z - E4 * Ephi - c2    # Cov(n^4-n^2,phi)
    f = (B - A) * Z / (3 * A * A)
    # f'(m) = f * [ -c42/(E4-mu) + 2 c2/mu ]
    fp = f * (-c42 / (E4 - mu) + 2 * c2 / mu)
    return dict(Z=Z, A=A, B=B, mu=mu, E4=E4, f=f, fp=fp, c2=c2, c42=c42, r=r, phi=phi, N=N)


print("== [A] f, f', 1-f scaled by beta, kappa4-mu ==")
for beta in ["0.1", "1", "2.3", "10", "50", "200"]:
    for m in [1, mp.mpf('1.5'), 2, 3, 5, 10, 20]:
        guard()
        s = stats(beta, m)
        if s['f'] == 1:
            oneminus = mp.mpf(0)
        else:
            oneminus = 1 - s['f']
        print("beta=%6s m=%5s : f=%s  1-f=%s  beta*(1-f)=%s  f'=%s"
              % (beta, mp.nstr(m, 4), mp.nstr(s['f'], 12), mp.nstr(oneminus, 6),
                 mp.nstr(beta and mp.mpf(beta) * oneminus, 6), mp.nstr(s['fp'], 8)))

print()
print("== [B] d_n = phi_n-phi_{n-1} vs (2n-1)/(2 beta); ratio at n=1,2,5,10 ==")
for beta in ["0.1", "1", "10", "100"]:
    r, N = ratios(beta)
    b = mp.mpf(beta)
    phi = [mp.mpf(0)] + [-mp.log(r[n]) for n in range(1, N + 1)]
    d = [None] + [phi[n] - phi[n - 1] for n in range(1, N + 1)]
    out = []
    for n in [1, 2, 5, 10, 20]:
        if n <= N:
            out.append("n=%d: d=%s gauss=%s ratio=%s" % (n, mp.nstr(d[n], 8),
                       mp.nstr((2 * n - 1) / (2 * b), 8), mp.nstr(d[n] / ((2 * n - 1) / (2 * b)), 8)))
    print("beta=%6s : %s" % (beta, " | ".join(out)))

print()
print("== [C] check B = 3*beta_eff*A + A with beta_eff=beta/m using H_n identity: B_g, A_g ==")
print("   (identity: sum n^4 w H = (3 beta/m) A + (beta/m) Z ; H_n=sum_j c_{n-1}^{m-1-j} c_{n+1}^j, integer m)")
for beta in ["1", "10"]:
    for m in [2, 3, 4]:
        guard()
        r, N = ratios(beta)
        w = [r[n] ** m for n in range(N + 1)]
        Z = mp.mpf(1); A = mp.mpf(0); B = mp.mpf(0); Ag = mp.mpf(0); Bg = mp.mpf(0)
        for n in range(1, N + 1):
            H = sum(r[n - 1] ** (m - 1 - j) * r[min(n + 1, N)] ** j for j in range(m))
            x = w[n]
            Z += 2 * x; A += 2 * n * n * x; B += 2 * n ** 4 * x
            Ag += 2 * n * n * x * H; Bg += 2 * n ** 4 * x * H
        beff = mp.mpf(beta) / m
        print("beta=%4s m=%d : Bg-(3*beff*A+beff*Z) = %s ; B-(3*beff*A+A) = %s"
              % (beta, m, mp.nstr(Bg - (3 * beff * A + beff * Z), 5), mp.nstr(B - (3 * beff * A + A), 5)))

print()
print("== [D] wide monotonicity scan of f in m (fine, real m) ==")
bad = 0
for beta in [mp.mpf('0.01'), mp.mpf('0.03'), mp.mpf('0.1'), mp.mpf('0.3'), mp.mpf('1'),
             mp.mpf('2.3'), mp.mpf('5'), mp.mpf('10'), mp.mpf('50'), mp.mpf('200'), mp.mpf('1000')]:
    guard()
    ms = [mp.mpf(1) + mp.mpf(k) / 2 for k in range(0, 21)]  # 1 .. 11 step .5
    fs = [stats(beta, m)['f'] for m in ms]
    inc = [i for i in range(len(fs) - 1) if fs[i + 1] > fs[i]]
    bad += len(inc)
    print("beta=%7s : f(1)=%s f(2)=%s f(5)=%s f(11)=%s  #incr=%d  max=%s"
          % (mp.nstr(beta, 6), mp.nstr(fs[0], 8), mp.nstr(fs[2], 8), mp.nstr(fs[8], 8),
             mp.nstr(fs[-1], 8), len(inc), mp.nstr(max(fs), 8)))
print("TOTAL increases:", bad)

print("DONE %.1fs" % (time.time() - T0))
