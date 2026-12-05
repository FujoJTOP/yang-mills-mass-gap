# C2ATTACK-38 probe 3: the MLR reduction.
# Identity: sum n^2 u_n = beta Z, sum n^4 u_n = 3 beta A + beta Z,  u_n = c_n H_n,
#   H_n = (c_{n-1}^m - c_{n+1}^m)/(c_{n-1}-c_{n+1}).
# Hence Btilde/Atilde = 3 mu + 1  and  (M) <=> B/A <= Btilde/Atilde <=> R(hat u) >= R(hat w).
# Sufficient: h_n := u_n/w_n = (p_n^m - q_n^m)/(p_n - q_n)  non-decreasing in n,
#   p_n = c_{n-1}/c_n,  q_n = c_{n+1}/c_n = 1/p_{n+1},  p_n - q_n = 2n/beta.
import mpmath as mp
import time

mp.mp.dps = 80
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


print("== [A] h_n = (p^m-q^m)/(p-q) monotonicity in n ==")
for beta in ["0.1", "1", "2.3", "10", "50", "200"]:
    r, N = ratios(beta)
    b = mp.mpf(beta)
    p = [None] + [r[n - 1] / r[n] for n in range(1, N + 1)]
    q = [None] + [r[n + 1] / r[n] for n in range(1, N)]
    M = N - 1
    worst = {}
    for m in [1, mp.mpf('1.5'), 2, 3, 5, 10]:
        hs = []
        for n in range(1, M + 1):
            hs.append((p[n] ** m - q[n] ** m) / (p[n] - q[n]))
        inc = [i for i in range(len(hs) - 1) if hs[i + 1] < hs[i]]
        worst[str(m)] = (len(inc), min((hs[i + 1] - hs[i]) for i in range(len(hs) - 1)) if len(hs) > 1 else None)
    print("beta=%5s : m -> (#decreases, min increment)" % beta)
    for k, v in worst.items():
        print("     m=%-4s : %d, %s" % (k, v[0], mp.nstr(v[1], 4) if v[1] is not None else "NA"))

print()
print("== [B] identity check: Atilde = sum n^2 u_n =? beta Z ;  Btilde =? 3 beta A + beta Z ==")
for beta in ["1", "10"]:
    for m in [mp.mpf('1.5'), 2, 3]:
        guard()
        r, N = ratios(beta)
        b = mp.mpf(beta)
        w = [r[n] ** m for n in range(N + 1)]
        Z = mp.mpf(1); A = mp.mpf(0); B = mp.mpf(0); At = mp.mpf(0); Bt = mp.mpf(0)
        for n in range(1, N + 1):
            H = (r[n - 1] ** m - r[n + 1] ** m) / (r[n - 1] - r[n + 1])
            u = r[n] * H
            x = w[n]
            Z += 2 * x; A += 2 * n * n * x; B += 2 * n ** 4 * x
            At += 2 * n * n * u; Bt += 2 * n ** 4 * u
        print("beta=%3s m=%4s : Atilde-betaZ = %s ; Btilde-(3betaA+betaZ) = %s ; B/A-(3A/Z+1) = %s"
              % (beta, mp.nstr(m, 3), mp.nstr(At - b * Z, 4), mp.nstr(Bt - (3 * b * A + b * Z), 4),
                 mp.nstr(B / A - (3 * A / Z + 1), 8)))

print()
print("== [C] tail dominance check of hat u vs hat w  (Abel sums) ==")
for beta in ["1", "10", "50"]:
    for m in [2, 3]:
        guard()
        r, N = ratios(beta)
        w = [r[n] ** m for n in range(N + 1)]
        u = [mp.mpf(0)] * (N + 1)
        for n in range(1, N + 1):
            H = (r[n - 1] ** m - r[n + 1] ** m) / (r[n - 1] - r[n + 1])
            u[n] = r[n] * H
        # hat w ~ n^2 w, hat u ~ n^2 u ; compare half-line tails
        Zw = mp.mpf(0); Zu = mp.mpf(0)
        for n in range(1, N + 1):
            Zw += 2 * n * n * w[n]; Zu += 2 * n * n * u[n]
        minslack = None
        sw = mp.mpf(0); su = mp.mpf(0)
        for k in range(N, 0, -1):
            sw += 2 * k * k * w[k]; su += 2 * k * k * u[k]
            slack = su / Zu - sw / Zw
            minslack = slack if minslack is None else min(minslack, slack)
        print("beta=%3s m=%d : min_k (tail_u-tail_w) = %s ; total ratio Zu/Zw = %s"
              % (beta, m, mp.nstr(minslack, 6), mp.nstr(Zu / Zw, 8)))

print("DONE %.1fs" % (time.time() - T0))
