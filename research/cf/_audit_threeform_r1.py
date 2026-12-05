# -*- coding: utf-8 -*-
"""AUDIT-THREEFORM-r1 独立数值核对（第 2 版，2026-11-29，含自纠）

物理协方差（OS）: Cov(t) = <Omega q, T^t(q Omega)>_mu0 - <q>_nu^2
在 P 图下 = <q_c, P^t q_c>_nu, q_c = q - E_nu[q].
核对:
 (1) <q_c,P^t q_c>_nu  ==  <q_c Omega, T^t(q_c Omega)>_mu0   (OS 表示)
 (2) g=Omega q_c 与 g=q_c/Omega 都是非物理对象, 与物理 K 的相对差
 (3) 常数词典 theta_SD=1-e^-t1, theta_CV=1-e^-2t1
 (4) 全谱 vs 通道 theta*
非格点计算(抽象矩阵/谱测度), 四维闸门 N/A.
"""
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)

import numpy as np
rng = np.random.default_rng(20261129)

n = 8
peak_bytes = n * n * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))
print("DIM GATE: N/A (abstract matrix model, no lattice / no transfer matrix on sites)")

print("\n=== Part 1: physical vector q_c (nu-inner product), OS representation ===")
B = rng.normal(size=(n, n))
A = 0.3 * (B + B.T)
T = np.exp(A)
T = 0.5 * (T + T.T)
w, V = np.linalg.eigh(T)
T = T / w[-1]                             # top eigenvalue = 1
w, V = np.linalg.eigh(T)
Omega = V[:, -1].copy()
if Omega.sum() < 0:
    Omega = -Omega
assert np.all(Omega > 0), "PF eigenvector must be positive"
Omega = Omega / np.sqrt(np.mean(Omega ** 2))   # ||Omega||_{mu0}=1, mu0 = uniform
print("||T Omega - Omega|| = %.3e" % np.linalg.norm(T @ Omega - Omega))
print("||Omega||_mu0 - 1  = %.3e" % abs(np.mean(Omega ** 2) - 1))

P = T * Omega[None, :] / Omega[:, None]        # diag(1/Omega) T diag(Omega)
one = np.ones(n)
print("||P 1 - 1||        = %.3e" % np.linalg.norm(P @ one - one))
D = np.diag(Omega ** 2 / n)
print("||D P - P^T D||    = %.3e" % np.linalg.norm(D @ P - P.T @ D))
print("max|spec(P)-spec(T)| = %.3e" % np.max(np.abs(np.sort(np.linalg.eigvals(P).real) - np.sort(w))))

Q = rng.normal(size=n)
c = float(np.mean(Q * Omega ** 2))             # E_nu[Q]
Qc = Q - c
print("E_nu[Q_c] = %.3e (should be 0)" % np.mean(Qc * Omega ** 2))

def E_nu(h):
    return float(np.sum((Omega ** 2 / n) * h))

def physK(t):     # <Qc, P^t Qc>_nu
    return E_nu(Qc * (np.linalg.matrix_power(P, t) @ Qc))

def osK(t):       # <Qc Omega, T^t(Qc Omega)>_mu0
    u = Qc * Omega
    return float(u @ (np.linalg.matrix_power(T, t) @ u) / n)

def wrong_OmegaQ(t):
    g = Omega * Qc
    return E_nu(g * (np.linalg.matrix_power(P, t) @ g))

def wrong_divOmega(t):
    g = Qc / Omega
    return E_nu(g * (np.linalg.matrix_power(P, t) @ g))

print("\nt  K_phys(t)      OS-side        rel.err     g=OmegaQc rel.err   g=Qc/Omega rel.err")
for t in range(4):
    guard()
    kp = physK(t); ko = osK(t)
    print("%d  %.12e  %.12e  %.2e   %.12e  %.2e   %.12e  %.2e" %
          (t, kp, ko, abs(ko - kp) / max(1e-300, abs(kp)),
           wrong_OmegaQ(t), abs(wrong_OmegaQ(t) - kp) / max(1e-300, abs(kp)),
           wrong_divOmega(t), abs(wrong_divOmega(t) - kp) / max(1e-300, abs(kp))))

# ================= Part 2: constant dictionary =================
print("\n=== Part 2: constant dictionary (random spectral measures, 2000 draws) ===")
worst_sd = 0.0; worst_cv = 0.0; ratio_sd = []; ratio_cv = []
for _ in range(2000):
    guard()
    m = rng.integers(2, 7)
    E = np.sort(rng.uniform(0.05, 6.0, size=m))
    wts = rng.uniform(0.05, 1.0, size=m)
    lam = np.exp(-E)
    t1 = E[0]
    K = [float(np.sum(wts * lam ** t)) for t in range(80)]
    sd = min((K[t] - K[t + 1]) / K[t] for t in range(79))
    cv = min((K[t] - K[t + 2]) / K[t] for t in range(78))
    worst_sd = max(worst_sd, (1 - np.exp(-t1)) - sd)
    worst_cv = max(worst_cv, (1 - np.exp(-2 * t1)) - cv)
    ratio_sd.append(sd); ratio_cv.append(cv)
print("max violation of theta_SD = 1-e^-t1 : %.3e" % worst_sd)
print("max violation of theta_CV = 1-e^-2t1: %.3e" % worst_cv)
print("mean theta_SD=%.6f  mean theta_CV=%.6f" % (np.mean(ratio_sd), np.mean(ratio_cv)))

# ================= Part 3: full-space vs channel theta* =================
print("\n=== Part 3: full mass gap vs plaquette-channel gap ===")
print("T = diag(1, 1-eps, e^-t1); Q in the e^-t1 channel")
t1 = 0.5
for eps in [1e-3, 1e-6, 1e-9, 1e-12]:
    guard()
    theta_full = 1 - (1 - eps) ** 2
    theta_Q = 1 - np.exp(-2 * t1)
    print("eps=%.0e  theta*_full=%.12e  theta*_Q=%.12e  ratio=%.3e" %
          (eps, theta_full, theta_Q, theta_full / theta_Q))

print("\n--- MEM-GUARD: peak<1MB limit=512MB elapsed=%.1fs verdict=OK ---" % (time.time() - t0))
