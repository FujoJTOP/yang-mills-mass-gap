import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# High-precision quadrature on [0, pi]
N_Q = 1000
th = (np.arange(N_Q) + 0.5) * (math.pi / N_Q)
dth = math.pi / N_Q
w_su2 = (2.0 / math.pi) * (np.sin(th) ** 2) * dth
w_u1 = (1.0 / math.pi) * np.ones(N_Q) * dth

d_arr = np.arange(1, 90, dtype=np.float64)[:, None]
chi_su2 = np.sin(d_arr * th[None, :]) / np.sin(th[None, :])  # (D, N_Q)
n_arr = np.arange(-80, 81, dtype=np.float64)[:, None]
cos_u1 = np.cos(n_arr * th[None, :])

def K_su2(beta):
    c = d_arr * np.exp(-(d_arr * d_arr - 1.0) / (2.0 * beta))
    return np.sum(c * chi_su2, axis=0)

def K0_su2(beta):
    d = d_arr[:, 0]
    return float(np.sum((d * d) * np.exp(-(d * d - 1.0) / (2.0 * beta))))

def K_u1(beta):
    c = np.exp(-(n_arr * n_arr) / (2.0 * beta))
    return np.sum(c * cos_u1, axis=0)

def K0_u1(beta):
    n = n_arr[:, 0]
    return float(np.sum(np.exp(-(n * n) / (2.0 * beta))))

def best_f_lb(beta, mode="su2", gauge="temporal"):
    K_func = K_su2 if mode == "su2" else K_u1
    w = w_su2 if mode == "su2" else w_u1
    logKb = np.log(np.maximum(K_func(beta), 1e-300))
    best_val = 0.0
    best_a = 0.0
    for a in np.geomspace(0.05, 8.0 * beta, 120):
        Ka = K_func(a)
        kl_a = float(np.sum(w * Ka * np.log(np.maximum(Ka, 1e-300))))
        Ka4 = K_func(a / 4.0)
        e4 = float(np.sum(w * Ka4 * logKb))
        if gauge == "iid":
            val = e4 - (2.0 / 3.0) * kl_a
        elif gauge == "temporal":
            Ka2 = K_func(a / 2.0)
            e2 = float(np.sum(w * Ka2 * logKb))
            val = 0.5 * e2 + 0.5 * e4 - 0.5 * kl_a
        elif gauge == "axial_tree_check":
            # Wait: on a 4D lattice, maximal tree fixes 1/4 of links (same as temporal gauge!),
            # leaving 3/4 active. What if we also use Markov lower bound Z_4D >= Z_3D^L >= 1 -> val >= 0!
            val = 0.0
        if val > best_val:
            best_val = val
            best_a = a
    return best_val, best_a

print("=== SU(2) Vol I HK: LCRT-3 (Z>=1) vs LCRT-3b (iid & temporal-gauge convolution) ===", flush=True)
for beta in [0.90, 1.00, 1.024357, 1.05, 1.08, 1.10, 1.12, 1.15, 1.20]:
    lnK0 = math.log(K0_su2(beta))
    f_iid, a_iid = best_f_lb(beta, "su2", "iid")
    f_tmp, a_tmp = best_f_lb(beta, "su2", "temporal")
    m_old = 1.5 - 2.0 * lnK0
    m_iid = 1.5 - 2.0 * lnK0 + 2.0 * f_iid
    m_tmp = 1.5 - 2.0 * lnK0 + 2.0 * f_tmp
    print("b=%.6f | old(Z>=1)=%+.6f | iid=%+.6f (f=%.5f,a=%.2f) | temporal=%+.6f (f=%.5f,a=%.2f)" % (
        beta, m_old, m_iid, f_iid, a_iid, m_tmp, f_tmp, a_tmp), flush=True)

print("\n=== LITMUS 2: 4D Compact U(1) HK ===", flush=True)
for beta in [0.255797, 0.30, 0.40, 0.50, 1.011]:
    lnK0 = math.log(K0_u1(beta))
    f_tmp, a_tmp = best_f_lb(beta, "u1", "temporal")
    m_old = 0.5 - 2.0 * lnK0
    m_tmp = 0.5 - 2.0 * lnK0 + 2.0 * f_tmp
    print("b=%.6f | old(Z>=1)=%+.6f | temporal=%+.6f (f=%.5f,a=%.2f)" % (
        beta, m_old, m_tmp, f_tmp, a_tmp), flush=True)

print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
