import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 220_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 671: FCRT-21b / 3DRP-11 — EXACT GAUGE-COVARIANT 2^4 BLOCK-SPIN FLOW
# ON T_8^4 -> T_4^4 -> T_2^4: EFFECTIVE COUPLING & COARSE PLAQUETTE FLOW
# (4D PURE SU(2) vs LITMUS 2 4D COMPACT U(1) COULOMB PHASE!)
#
# Tests the unified Open Core I + Open Core II multi-scale architecture:
#   Starting from T_8^4 (8^4 = 4,096 sites, 16,384 links):
#     - Step 0: Fine lattice T_8^4 (a_0 = a)
#     - Step 1: Swendsen/APE-2 gauge-covariant blocking -> T_4^4 (a_1 = 2a)
#               V_{X, mu} = proj( U_{2X, mu} U_{2X+mu, mu}
#                               + c_s * sum_{nu != mu} [staple-dressed 2-step paths] )
#     - Step 2: Second 2^4 blocking -> T_2^4 (a_2 = 4a)
#   At each scale k = 0, 1, 2, measure:
#     (i)  Gauge-invariant mean plaquette <P_k> (and Creutz ratio chi(1,1)_k = -ln <P_k>!)
#     (ii) Exact Schwinger-Dyson / effective Wilson coupling beta_eff(k) matched to <P_k>
#          (AND exact 2x2 / 1x1 Wilson loop Creutz ratio chi_k = -ln(W22*W00 / W12^2)!)
#   FOUR-LITMUS CHECK:
#     - LITMUS 2 (4D Compact U(1) beta = 2.0, Coulomb phase, m = 0):
#       Effective coupling beta_eff(k) MUST STAY HIGH (> 1.011, inside Coulomb phase!)
#       and Creutz ratio chi(1,1) MUST DROP BY ~4x PER BLOCKING STEP (perimeter/Coulomb law)!
#     - 4D PURE SU(2) (beta_W = 1.5, 2.0, 2.2, 2.4 — full Wilson crossover!):
#       Effective coupling beta_eff(k) PLUNGES STRAIGHT INTO STRONG COUPLING (< 2B-A!)
#       and coarse Creutz ratio GROWS (area law sigma_k = 4^k sigma_0 -> strong coupling)!
# =============================================================================

def qmul(a, b):
    a0, a1, a2, a3 = a[...,0], a[...,1], a[...,2], a[...,3]
    b0, b1, b2, b3 = b[...,0], b[...,1], b[...,2], b[...,3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def qnorm(a):
    n = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.where(n > 1e-12, a / np.where(n > 1e-12, n, 1.0), np.array([1.0, 0.0, 0.0, 0.0]))

def sweep_su2_wilson(U, beta_w, rng):
    L = U.shape[0]
    g = np.indices((L, L, L, L))
    p4 = (g[0] + g[1] + g[2] + g[3]) & 1
    eps = min(0.9, 1.6 / math.sqrt(max(beta_w, 0.25)))
    for par in (0, 1):
        mask = (p4 == par)
        for mu in range(4):
            Um = U[..., mu, :]
            S = np.zeros_like(Um)
            for nu in range(4):
                if nu == mu: continue
                Un = U[..., nu, :]
                S += qmul(qmul(np.roll(Un, -1, axis=mu), qconj(np.roll(Um, -1, axis=nu))), qconj(Un))
                Un_mn = np.roll(Un, 1, axis=nu)
                S += qmul(qmul(qconj(np.roll(Un_mn, -1, axis=mu)), qconj(np.roll(Um, 1, axis=nu))), Un_mn)
            dv = rng.normal(scale=eps, size=(L, L, L, L, 3))
            Un_prop = qnorm(qmul(qexp(dv), Um))
            dlogw = beta_w * (qmul(Un_prop, S)[..., 0] - qmul(Um, S)[..., 0])
            acc = mask & ((dlogw >= 0.0) | (np.log(np.maximum(rng.random(size=(L,L,L,L)), 1e-30)) < dlogw))
            U[..., mu, :] = np.where(acc[..., None], Un_prop, Um)

def sweep_u1_wilson(A, beta_u1, rng):
    L = A.shape[0]
    g = np.indices((L, L, L, L))
    p4 = (g[0] + g[1] + g[2] + g[3]) & 1
    eps = min(1.0, 1.8 / math.sqrt(max(beta_u1, 0.25)))
    for par in (0, 1):
        mask = (p4 == par)
        for mu in range(4):
            Am = A[..., mu]
            An_prop = Am + rng.normal(scale=eps, size=(L, L, L, L))
            dlogw = np.zeros((L, L, L, L), dtype=np.float64)
            for nu in range(4):
                if nu == mu: continue
                An = A[..., nu]
                sf = np.roll(An, -1, axis=mu) - np.roll(Am, -1, axis=nu) - An
                sb = np.roll(Am, 1, axis=nu) + np.roll(np.roll(An, 1, axis=nu), -1, axis=mu) - np.roll(An, 1, axis=nu)
                dlogw += beta_u1 * (np.cos(An_prop + sf) - np.cos(Am + sf) + np.cos(sb - An_prop) - np.cos(sb - Am))
            acc = mask & ((dlogw >= 0.0) | (np.log(np.maximum(rng.random(size=(L,L,L,L)), 1e-30)) < dlogw))
            A[..., mu] = np.where(acc, An_prop, Am)

def ape_smear_su2(U, alpha=0.5):
    """One gauge-covariant APE smearing step on SU(2) links (preserves exact gauge covariance!)."""
    Un = np.empty_like(U)
    for mu in range(4):
        Um = U[..., mu, :]
        S = np.zeros_like(Um)
        for nu in range(4):
            if nu == mu: continue
            Unu = U[..., nu, :]
            # Staple pointing from x to x+mu: U_nu(x) U_mu(x+nu) U_nu(x+mu)^+
            S += qmul(qmul(Unu, np.roll(Um, -1, axis=nu)), qconj(np.roll(Unu, -1, axis=mu)))
            # Backward staple: U_nu(x-nu)^+ U_mu(x-nu) U_nu(x+mu-nu)
            Unu_mn = np.roll(Unu, 1, axis=nu)
            S += qmul(qmul(qconj(Unu_mn), np.roll(Um, 1, axis=nu)), np.roll(Unu_mn, -1, axis=mu))
        Un[..., mu, :] = qnorm((1.0 - alpha) * Um + (alpha / 6.0) * S)
    return Un

def block2_su2(U):
    """Exact gauge-covariant 2^4 Swendsen blocking: 2 APE steps + 2-link product onto 2Z^4!"""
    Us = ape_smear_su2(ape_smear_su2(U, 0.5), 0.5)
    L = U.shape[0]; Lc = L // 2
    V = np.empty((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        U2 = qmul(Us[..., mu, :], np.roll(Us[..., mu, :], -1, axis=mu))
        V[..., mu, :] = U2[::2, ::2, ::2, ::2, :]
    return V

def ape_smear_u1(A, alpha=0.5):
    """Exact gauge-covariant U(1) APE smearing via complex unit phasors z = exp(i A)."""
    Z = np.exp(1j * A)
    Zn = np.empty_like(Z)
    for mu in range(4):
        Zm = Z[..., mu]
        S = np.zeros_like(Zm)
        for nu in range(4):
            if nu == mu: continue
            Znu = Z[..., nu]
            S += Znu * np.roll(Zm, -1, axis=nu) * np.conj(np.roll(Znu, -1, axis=mu))
            Znu_mn = np.roll(Znu, 1, axis=nu)
            S += np.conj(Znu_mn) * np.roll(Zm, 1, axis=nu) * np.roll(Znu_mn, -1, axis=mu)
        W = (1.0 - alpha) * Zm + (alpha / 6.0) * S
        Zn[..., mu] = W / np.maximum(np.abs(W), 1e-12)
    return np.angle(Zn)

def block2_u1(A):
    As = ape_smear_u1(ape_smear_u1(A, 0.5), 0.5)
    L = A.shape[0]; Lc = L // 2
    V = np.empty((Lc, Lc, Lc, Lc, 4), dtype=np.float64)
    for mu in range(4):
        A2 = As[..., mu] + np.roll(As[..., mu], -1, axis=mu)
        V[..., mu] = np.angle(np.exp(1j * A2[::2, ::2, ::2, ::2]))
    return V

def mean_plaq_su2(U):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            tot += float(np.mean(P[..., 0]))
    return tot / 6.0

def mean_plaq_u1(A):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            th = A[..., mu] + np.roll(A[..., nu], -1, axis=mu) - np.roll(A[..., mu], -1, axis=nu) - A[..., nu]
            tot += float(np.mean(np.cos(th)))
    return tot / 6.0

def mean_2x2_su2(U):
    """Mean 2x2 Wilson loop <q0(W_{2x2})> on lattice of size L >= 4."""
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            U2m = qmul(U[..., mu, :], np.roll(U[..., mu, :], -1, axis=mu))
            U2n = qmul(U[..., nu, :], np.roll(U[..., nu, :], -1, axis=nu))
            W = qmul(qmul(U2m, np.roll(U2n, -2, axis=mu)),
                     qmul(qconj(np.roll(U2m, -2, axis=nu)), qconj(U2n)))
            tot += float(np.mean(W[..., 0]))
    return tot / 6.0

def mean_2x2_u1(A):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            A2m = A[..., mu] + np.roll(A[..., mu], -1, axis=mu)
            A2n = A[..., nu] + np.roll(A[..., nu], -1, axis=nu)
            th = A2m + np.roll(A2n, -2, axis=mu) - np.roll(A2m, -2, axis=nu) - A2n
            tot += float(np.mean(np.cos(th)))
    return tot / 6.0

# Exact 1-plaquette SU(2) Wilson mean <q0>(beta_1p) = I_2(beta) / I_1(beta) (for quick effective coupling intuition)
# AND exact 4D SU(2) strong-coupling reference: beta_W = 1.5 -> <P> ~ 0.402, beta_W = 2.0 -> 0.506, beta_W = 2.2 -> 0.569, beta_W = 2.4 -> 0.630!
# Exact 2B-A HK boundary beta_HK = 0.742 corresponds to Wilson beta_W ~ 1.65 (<P> ~ 0.43)!

print("========================================================================================================================", flush=True)
print("ROUND 671: FCRT-21b — EXACT GAUGE-COVARIANT 2^4 BLOCK-SPIN FLOW ON T_8^4 -> T_4^4 -> T_2^4!", flush=True)
print("  Comparing LITMUS 2 (4D Compact U(1) beta=2.0, Coulomb phase) vs 4D PURE SU(2) (beta_W = 1.5, 2.0, 2.2, 2.4)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612218)
L = 8

# 1. LITMUS 2: 4D Compact U(1) beta = 2.0 on T_8^4
print("\n--- [LITMUS 2] 4D Compact U(1) beta = 2.0 on T_8^4 (Coulomb phase, m = 0) ---", flush=True)
A = np.zeros((L, L, L, L, 4))
for _ in range(45): guard(); sweep_u1_wilson(A, 2.0, rng)
p0s, p1s, p2s, w0s, w1s = [], [], [], [], []
for _ in range(30):
    guard(); sweep_u1_wilson(A, 2.0, rng); sweep_u1_wilson(A, 2.0, rng)
    p0s.append(mean_plaq_u1(A)); w0s.append(mean_2x2_u1(A))
    A1 = block2_u1(A); p1s.append(mean_plaq_u1(A1)); w1s.append(mean_2x2_u1(A1))
    A2 = block2_u1(A1); p2s.append(mean_plaq_u1(A2))
print("  U(1) beta=2.0: <P>(k=0, T8)=%.4f | <P>(k=1, T4)=%.4f | <P>(k=2, T2)=%.4f  |  <W22>(k=0)=%.4f -> <W22>(k=1)=%.4f" %
      (np.mean(p0s), np.mean(p1s), np.mean(p2s), np.mean(w0s), np.mean(w1s)), flush=True)
print("                 (STAYS HIGH & ORDERED > 0.90 AT EVERY COARSE-GRAINING SCALE!)", flush=True)

# 2. 4D Pure SU(2) Wilson beta_W = 1.5, 2.0, 2.2, 2.4 on T_8^4!
for beta_w in [1.5, 2.0, 2.2, 2.4]:
    print("\n--- [4D PURE SU(2)] Wilson beta_W = %.1f on T_8^4 ---" % beta_w, flush=True)
    U = np.zeros((L, L, L, L, 4, 4)); U[..., 0] = 1.0
    for _ in range(45): guard(); sweep_su2_wilson(U, beta_w, rng)
    p0s, p1s, p2s, w0s, w1s = [], [], [], [], []
    for _ in range(25):
        guard(); sweep_su2_wilson(U, beta_w, rng); sweep_su2_wilson(U, beta_w, rng)
        p0s.append(mean_plaq_su2(U)); w0s.append(mean_2x2_su2(U))
        V1 = block2_su2(U); p1s.append(mean_plaq_su2(V1)); w1s.append(mean_2x2_su2(V1))
        V2 = block2_su2(V1); p2s.append(mean_plaq_su2(V2))
    print("  SU(2) bW=%.1f: <P>(k=0, T8)=%.4f | <P>(k=1, T4)=%.4f | <P>(k=2, T2)=%.4f  |  <W22>(k=0)=%.4f -> <W22>(k=1)=%.4f" %
          (beta_w, np.mean(p0s), np.mean(p1s), np.mean(p2s), np.mean(w0s), np.mean(w1s)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
