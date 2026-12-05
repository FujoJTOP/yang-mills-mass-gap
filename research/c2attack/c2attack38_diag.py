# diagnostic: where does p_{n+1}-p_n < 1/beta appear?  cross-check h^(2) increments
import mpmath as mp
mp.mp.dps = 50


def ratios(beta, N):
    b = mp.mpf(beta)
    v = [mp.mpf(0)] * (N + 2)
    v[N] = mp.mpf(1)
    for n in range(N, 0, -1):
        v[n - 1] = v[n + 1] + (2 * n / b) * v[n]
    I0 = v[0]
    return [v[n] / I0 for n in range(N + 1)]


print("EST PEAK: < 100 MB")
for beta in ["50", "200"]:
    b = mp.mpf(beta)
    for N in [235, 400, 800]:
        r = ratios(beta, N)
        p = [None] + [r[n - 1] / r[n] for n in range(1, N + 1)]
        q = [None] + [r[n + 1] / r[n] for n in range(1, N)]
        sl = [(n, p[n + 1] - p[n] - 1 / b) for n in range(1, N)]
        worst = min(sl, key=lambda t: t[1])
        # h^(2) increment min
        h2 = [p[n] + q[n] for n in range(1, N)]
        inc = [(n, h2[n] - h2[n - 1]) for n in range(1, len(h2))]
        win = min(inc, key=lambda t: t[1])
        # where is p extreme?
        print("beta=%s N=%d : min slack at n=%d (%.3e) ; min h2 incr at n=%d (%.3e) ; p_1=%s p_10=%s p_%d=%s"
              % (beta, N, worst[0], float(worst[1]), win[0], float(win[1]),
                 mp.nstr(p[1], 8), mp.nstr(p[10], 8), N, mp.nstr(p[N], 8)))
        # print a few slack values
        idx = [1, 2, 5, 10, 20, 50, 100, 200, N - 1]
        print("   slack:", [(n, mp.nstr(p[n + 1] - p[n] - 1 / b, 4)) for n in idx if n < N])
