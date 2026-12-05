# C2ATTACK-17: profile-budget numerics for (G) + M6 model profile check
# AGENTS §7: EST PEAK printed; no long loops; total < 60 s
import numpy as np, time
t0 = time.time()
tr = getattr(np, "trapezoid", None)
if tr is None:
    tr = np.trapz
n_grid = 20001
peak_bytes = n_grid * 8 * 40
assert peak_bytes < 3e9
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD abort %.0fs" % (time.time() - t0)); raise SystemExit(3)

# SU(2): dmu = (2/pi) sin^2 th dth ; chi_n = sin((2n+1)th)/sin th, n = 0,1/2,1,...
th = np.linspace(1e-9, np.pi - 1e-9, n_grid)
w = (2.0 / np.pi) * np.sin(th) ** 2

def phi(b, t):
    return b * b * (1.0 - np.cos(t / (b * b)))

def pi_fun(f):
    return -4.0 * tr(f * np.cos(th) * w, th)

print("\n=== (1) lower-bound profile phi_b and budget constants ===")
print(" b | pi(phi_b) quad | pi(phi_b) closed | I_b | M*(b) | A*(b)=1/pi | phi_b(pi)")
for b in range(2, 9):
    p = phi(b, th)
    piq = pi_fun(p)
    s = 1.0 / (b * b)
    pic = (16.0 / np.pi) * np.sin(np.pi * s) / ((1 - s ** 2) * (9 - s ** 2))
    I = tr(np.where(th <= np.pi / 2, p, 0.0) * np.cos(th) * w, th)
    Ms = (3 * np.pi / 8) * (1 + 4 * I)
    print("%2d | %.10f | %.10f | %.10f | %.6f | %.6f | %.6f"
          % (b, piq, pic, I, Ms, 1.0 / pic, phi(b, np.pi)))

print("\n=== (2) b=1 baseline ===")
print("b=1: pi(1-cos) = %.10f" % pi_fun(1 - np.cos(th)))

print("\n=== (3) M6 model (independent plaquettes), m=b^2 ===")
NMAX = 140
def m6_profile(beta, b, thv, nmax=NMAX):
    # index k <-> j=k/2 ; dim=k+1 ; chi_k(th)=sin((k+1)th)/sin(th)
    m = b * b
    k = np.arange(nmax + 1)
    A = np.array([tr(np.sin((kk + 1) * th) * np.sin(th) * np.exp(beta * np.cos(th)) * (2 / np.pi), th)
                  for kk in k])
    a = A / A[0]
    am = np.concatenate(([0.0], a[:-1]))            # a_{k-1}
    ap = np.concatenate((a[1:], [0.0]))             # a_{k+1}
    fh = 0.5 * (k * am + (k + 2) * ap)              # fhat of q*rho
    chis = np.sin(np.outer(k + 1, thv)) / np.sin(thv)[None, :]
    dim = (k + 1)[:, None]
    D = np.sum(dim * (a[:, None] ** m) * chis, axis=0)
    N = np.sum(dim * (fh[:, None] * (a[:, None] ** (m - 1))) * chis, axis=0)
    return m * (1.0 - N / D)

thv = th[::20]
print(" beta |  b |  pi(f)  | sup|f'| | sup (f-f0)/phi_b | f(pi)")
for b in (2, 3):
    for beta in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0):
        guard()
        fv = m6_profile(beta, b, thv)
        piv = -4.0 * tr(fv * np.cos(thv) * ((2 / np.pi) * np.sin(thv) ** 2), thv)
        df = np.gradient(fv, thv)
        pb = phi(b, thv)
        ratio = (fv - fv[0]) / np.maximum(pb, 1e-12)
        print("%5.2f | %d | %8.6f | %7.4f | %18.4f | %6.4f"
              % (beta, b, piv, np.max(np.abs(df)), np.max(ratio), fv[-1]))
    print("  ref b=%d: pi(phi_b)=%.6f  sup|phi_b'|=%.4f  phi_b(pi)=%.4f  A*=%.4f"
          % (b, pi_fun(phi(b, th)), np.max(np.abs(np.gradient(phi(b, th), th))),
             phi(b, np.pi), 1.0 / pi_fun(phi(b, th))))

print("\n=== (4) witness: one-sided lower bound is not enough (h=2(1-cos) >= phi_b, pi(h)=2) ===")
for b in (2, 3, 4):
    gap = np.min(2 * (1 - np.cos(th)) - phi(b, th))
    print("b=%d: min[2(1-cos)-phi_b] = %.3e ; pi(2(1-cos)) = %.6f" % (b, gap, pi_fun(2 * (1 - np.cos(th)))))

print("\n=== (5) uniform slope budget: |psi'| <= C  =>  pi <= 32C/(9pi) ===")
for C in (9 * np.pi / 32, np.sin(np.pi / 4), 1.0):
    print("C=%.6f => pi bound = %.6f" % (C, 32 * C / (9 * np.pi)))
print("\nDONE  %.1fs" % (time.time() - t0))
