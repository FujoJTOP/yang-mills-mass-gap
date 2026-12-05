# C2ATTACK-10 verification: independent recomputation of
#   (1) one-loop constant-mode curvature C(L) = 3 sum_{k!=0} [2 cos k_mu / Q_k - 4 sin^2 k_mu / Q_k^2]
#       claimed in docs/C2ATTACK-7.md:  C_4d(L) = -0.42138(1) L^2 + O(1),  C_3d(L) ~ -0.3010 L^2
#   (2) 1 - c_{1/2}(x) ~ 3/(2x), c_{1/2}(x) = I_2(x)/I_1(x)   (docs/C2ATTACK-8.md)
#   (3) window arithmetic 108*beta at beta=1/108, 1/216 (docs/C2BLK-4-WIDE-WINDOW.md)
# AGENTS.md 7.1/7.5: EST PEAK print + time guard.
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# largest grid: 4D L=32 -> 32^4 = 1.048e6 ; 6 temporary float64 arrays
PEAK = 1.1e6 * 8 * 8
print("EST PEAK: %.4f GB" % (PEAK / 1e9))
assert PEAK < 3e9, "PEAK TOO LARGE"
print("DIMCHECK: N/A (momentum sums, no lattice transfer-matrix operator)")

def curv(d, L):
    """C(L) = 3 * sum_{k != 0} sum_{mu} [2 cos k_mu / Q - 4 sin^2 k_mu / Q^2], Q = 4 sum_mu sin^2(k_mu/2)."""
    if d == 3:
        n = np.arange(L)
        k1 = 2 * np.pi * n / L
        K = [k1[:, None, None], k1[None, :, None], k1[None, None, :]]
    elif d == 4:
        n = np.arange(L)
        k1 = 2 * np.pi * n / L
        K = [k1[:, None, None, None], k1[None, :, None, None],
             k1[None, None, :, None], k1[None, None, None, :]]
    else:
        raise ValueError
    Q = 4 * sum(np.sin(x / 2.0) ** 2 for x in K)          # blocks *inside* a block are NOT summed: k!=0 removed
    mask = Q > 1e-10
    Qm = Q[mask]
    tot = 0.0
    for mu in range(d):
        km = np.broadcast_to(K[mu], Q.shape)[mask]
        tot += np.sum(2 * np.cos(km) / Qm - 4 * np.sin(km) ** 2 / Qm ** 2)
        guard()
    return 3.0 * tot

print("\n--- (1) constant-mode one-loop curvature C(L) ---")
print(" d   L        C(L)              C(L)/L^2")
for d in (4, 3):
    Ls = [2, 4, 8, 16, 32] if d == 4 else [4, 8, 16, 32, 64, 128]
    for L in Ls:
        c = curv(d, L)
        print(" %d  %4d   %18.10e   %12.9f" % (d, L, c, c / L ** 2))
        guard()

print("\n--- (2) 1 - I_2(x)/I_1(x) vs 3/(2x) ---")
from scipy.special import ive
def ratio(x):
    # I_2/I_1 = ive(2,x)/ive(1,x)  (exponentially scaled, stable)
    return ive(2, x) / ive(1, x)
for x in (1.0, 5.0, 10.0, 1e2, 1e4, 1e8):
    r = ratio(x)
    print(" x=%-9.3g  1-c=%12.6e   3/(2x)=%12.6e   ratio=%9.6f" % (x, 1 - r, 1.5 / x, (1 - r) / (1.5 / x)))
    guard()

print("\n--- (3) wide-window arithmetic ---")
for b in (1.0 / 108.0, 1.0 / 216.0, 1e-4):
    print(" beta=%.9e  108beta=%.12f  9*12*beta=%.12f" % (b, 108 * b, 108 * b))
print("1/108 = %.12e   1/216 = %.12e" % (1/108.0, 1/216.0))
print("gamma* = %.12f   q = %.12f   e^(gamma*/9) = %.12f" % (3 * np.pi ** 2 / 11, 51 / 121, np.exp((3 * np.pi ** 2 / 11) / 9)))

print("\nDONE elapsed=%.2fs" % (time.time() - t0))
