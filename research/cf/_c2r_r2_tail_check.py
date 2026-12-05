"""C2R-R2 self-check: tail Sturm certificate for (L1) and the (E)/(E*) strictness examples.

Conventions (my C2R-R1 doc):
  J_{n,n}=a_n, J_{n,n+1}=J_{n+1,n}=b_{n+1}, b_0 := 0.
  full Sturm  (E)  : a_n + b_n + b_{n+1} <= s_* (<1)  => lambda_max <= s_*
  tail Sturm       : a_n + b_n + b_{n+1} <= s_* for n>=1 => min spec(J_1^h) >= 1-s_*
  (E*) on h-side    : rho' = delta_1 = min spec(J_1^h); a_0^h > rho; b_0^2 < (a_0-rho)(rho'-rho)

All Jacobi coefficients are computed in exact rational arithmetic (Chebyshev),
then compared with an independent numpy finite-section spectrum.
"""
import time
from fractions import Fraction as Fr

import numpy as np

t0 = time.time()


def guard(t_lim=200.0):
    if time.time() - t0 > t_lim:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


peak_bytes = 2_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def cheb(mom, N):
    """Gautschi Chebyshev (exact); stops at a degenerate (finite-support) tail."""
    n2 = 2 * N
    sig = [[Fr(0)] * (n2 + 2) for _ in range(n2 + 2)]
    for l in range(n2):
        sig[0][l] = mom[l]
    a = [Fr(0)] * N
    b2 = [Fr(0)] * N
    a[0] = sig[0][1] / sig[0][0]
    m = 1
    for k in range(1, N):
        for l in range(k, n2 - k):
            s = sig[k - 1][l + 1] - a[k - 1] * sig[k - 1][l]
            if k >= 2:
                s -= b2[k - 1] * sig[k - 2][l]
            sig[k][l] = s
        if sig[k][k] == 0:
            m = k
            break
        a[k] = sig[k][k + 1] / sig[k][k] - sig[k - 1][k] / sig[k - 1][k - 1]
        b2[k] = sig[k][k] / sig[k - 1][k - 1]
        m = k + 1
    return a[:m], b2[:m]


def analyse(name, mom, N):
    a, b2 = cheb(mom, N)
    n = len(a)
    a = [float(x) for x in a]
    b = [0.0] * n
    for k in range(1, n):
        if b2[k] < 0:
            raise AssertionError("negative b^2")
        b[k] = float(b2[k]) ** 0.5
    a_h = [1.0 - x for x in a]
    b_h = list(b)
    # spectra
    Js = np.diag(a) + np.diag(b[1:n], 1) + np.diag(b[1:n], -1)
    lam = np.linalg.eigvalsh(Js)
    Jh1 = np.diag(a_h[1:n]) + np.diag(b_h[2:n], 1) + np.diag(b_h[2:n], -1)
    ev1 = np.linalg.eigvalsh(Jh1) if n > 1 else np.array([a_h[0]])  # degenerate
    # (E) Sturm bound on the finite section of J^s: d=a, e=[0]+b[1:]
    d = a
    e = [0.0] + b[1:n]
    Eterms = [d[k] + e[k] + e[k + 1] for k in range(n - 1)] + [d[n - 1] + e[n - 1]]
    Ebound = max(Eterms)
    # tail Sturm bound for (L1): J_1^h has d=a_h[1:], e=[0]+b_h[2:]
    d1 = a_h[1:n]
    e1 = [0.0] + b_h[2:n]
    tail = [d1[k] - e1[k] - e1[k + 1] for k in range(n - 2)] + [d1[n - 2] - e1[n - 2]]
    tailbound = min(tail)
    # (E*) arithmetic: rho_* = smaller root of (a0-rho)(rho'-rho)=b0^2
    a0h = a_h[0]
    b0sq = b[1] ** 2 if n > 1 else 0.0
    rho_p = float(min(ev1))
    rho_p = max(rho_p, 0.0)
    disc = (a0h - rho_p) ** 2 + 4.0 * b0sq
    rho_star = ((a0h + rho_p) - disc ** 0.5) / 2.0 if disc >= 0 else -1.0
    e_star = rho_star > 0
    print("\n== %s ==" % name)
    print("  n_coeff=%d  lam_max=%.10f  (E) bound=%.10f  (E) holds=%s"
          % (n, lam[-1], Ebound, Ebound < 1.0 - 1e-12))
    print("  t_1=%.10f  delta_1=%.10f  tail Sturm=%.10f  tail<=delta_1: %s"
          % (1.0 - lam[-1], rho_p, tailbound, tailbound <= rho_p + 1e-12))
    print("  a_0^h=%.10f  b_0^2=%.10f  rho'=%.10f  rho_*=%.10f  (E*) holds=%s"
          % (a0h, b0sq, rho_p, rho_star, e_star))
    return dict(name=name, lam=lam[-1], E=Ebound, t1=1.0 - lam[-1], delta=rho_p,
                tail=tailbound, a0=a0h, b0sq=b0sq, rho_star=rho_star, estar=e_star)


N = 16
out = []

# B1s: uniform on s in [0.4,1]
out.append(analyse("B1s uniform s in [0.4,1]",
                   [Fr(1, 1) * (Fr(1) - Fr(2, 5) ** (k + 1)) / ((k + 1) * (1 - Fr(2, 5)))
                    for k in range(2 * N)], N))

# B2s: two atoms s in {0.2,0.8}
out.append(analyse("B2s two atoms s={0.2,0.8}",
                   [Fr(1, 2) * (Fr(1, 5) ** k + Fr(4, 5) ** k) for k in range(2 * N)], N))

# B3s: CF430 sharpness in s: moments 1/(k+1)^2
out.append(analyse("B3s sharpness (-ln s on [0,1])",
                   [Fr(1, (k + 1) ** 2) for k in range(2 * N)], N))

# B5: three atoms s={0.99,0.5,0}
out.append(analyse("B5 three atoms s={0.99,0.5,0}",
                   [Fr(1, 100) * Fr(99, 100) ** k + Fr(49, 100) * Fr(1, 2) ** k
                    + (Fr(1, 2) if k == 0 else Fr(0)) for k in range(12)], 6))

# B7: two atoms t={0.01,0.65}, w={0.85,0.15} -> s={0.99,0.35}
out.append(analyse("B7 (E*) holds, (E) fails?",
                   [Fr(85, 100) * Fr(99, 100) ** k + Fr(15, 100) * Fr(35, 100) ** k for k in range(8)], 4))

# ---- window check: finite sections of an edge-touching measure drift to the edge ----
print("\n== finite-section drift (B3s sharpness, support touches s=1) ==")
for NN in (6, 10, 16, 22):
    a, b2 = cheb([Fr(1, (k + 1) ** 2) for k in range(2 * NN)], NN)
    n = len(a)
    aa = [float(x) for x in a]
    bb = [0.0] + [float(x) ** 0.5 for x in b2[1:]]
    J = np.diag(aa) + np.diag(bb[1:n], 1) + np.diag(bb[1:n], -1)
    lam = np.linalg.eigvalsh(J)
    Eb = max([aa[k] + bb[k] + bb[k + 1] for k in range(n - 1)] + [aa[n - 1]])
    print("  N=%2d  lam_max=%.12f  (E) bound=%.12f  both -> 1" % (NN, lam[-1], Eb))

# independent audit of the two Sturm lemmas on random Jacobi matrices
rng = np.random.default_rng(20261129)
worst = 0.0
for _ in range(300):
    n = 40
    aa = rng.uniform(0, 1, n)
    bb = rng.uniform(0, 0.5, n)
    J = np.diag(aa) + np.diag(bb[1:], 1) + np.diag(bb[1:], -1)
    lam = np.linalg.eigvalsh(J)
    top = max(max(aa[k] + bb[k] + bb[k + 1] for k in range(n - 1)), aa[-1])
    assert lam[-1] <= top + 1e-12
    Jh = np.diag(1.0 - aa) + np.diag(bb[1:], 1) + np.diag(bb[1:], -1)
    ev1 = np.linalg.eigvalsh(Jh[1:, 1:])
    d1 = 1.0 - aa[1:]
    e1 = np.concatenate(([0.0], bb[2:]))
    terms1 = [d1[k] - e1[k] - e1[k + 1] for k in range(len(d1) - 1)] + [d1[-1] - e1[-1]]
    tail = min(terms1)
    assert ev1[0] >= tail - 1e-12
    worst = max(worst, top - lam[-1])
print("\nrandom audit: 300 trials, no violation; max (E) slack = %.3e" % worst)

# ---- search: a 3-atom measure with (E) true and (E*) false ----
def clf(atoms, weights, NN=4):
    """atoms/weights are in the h (=t) variable."""
    mom = [sum(w * (x ** k) for x, w in zip(atoms, weights)) for k in range(2 * NN)]
    a, b2 = cheb(mom, NN)
    n = len(a)
    aa = [float(x) for x in a]
    bb = [0.0] * n
    for k in range(1, n):
        bb[k] = float(b2[k]) ** 0.5
    d = aa
    e = [0.0] + bb[1:n]
    mins = [d[k] - e[k] - e[k + 1] for k in range(n - 1)] + [d[n - 1] - e[n - 1]]
    E_holds = min(mins) > 1e-9
    a0h, b0sq = aa[0], bb[1] ** 2 if n > 1 else 0.0
    J1 = np.diag(aa[1:n]) + np.diag(bb[2:n], 1) + np.diag(bb[2:n], -1)
    ev1 = np.linalg.eigvalsh(J1) if n > 1 else np.array([a0h])
    rp = max(float(min(ev1)), 0.0)
    disc = (a0h - rp) ** 2 + 4.0 * b0sq
    rho_star = ((a0h + rp) - disc ** 0.5) / 2.0 if disc >= 0 else -1.0
    return E_holds, rho_star > 0, (aa, bb, rp, a0h, b0sq, rho_star)

found = None
for _ in range(800):
    t1 = Fr(int(rng.integers(1, 25)), 100)
    t2 = t1 + Fr(int(rng.integers(5, 55)), 100)
    t3 = Fr(int(rng.integers(60, 101)), 100)
    if not (t1 < t2 < t3):
        continue
    w1 = Fr(int(rng.integers(2, 60)), 100)
    hi = 96 - int(w1 * 100)
    if hi <= 3:
        continue
    w2 = Fr(int(rng.integers(2, hi)), 100)
    w3 = 1 - w1 - w2
    if w3 <= 0:
        continue
    Eb, est, data = clf([t1, t2, t3], [w1, w2, w3])
    if Eb and not est:
        found = (t1, t2, t3, w1, w2, w3, data)
        break

print("\n== search: (E) true, (E*) false ==")
if found:
    t1, t2, t3, w1, w2, w3, data = found
    aa, bb, rp, a0h, b0sq, rho_star = data
    print("  atoms t=(%s,%s,%s) w=(%s,%s,%s)" % (t1, t2, t3, w1, w2, w3))
    print("  (E) holds=True  delta_1=%.10f  a_0^h=%.10f  b_0^2=%.10f  rho_*=%.10f"
          % (rp, a0h, b0sq, rho_star))
else:
    print("  none in 800 trials")

print("TIME: %.1fs" % (time.time() - t0))
