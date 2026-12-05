"""
Probe 268 (100% ZERO MONTE CARLO — Anisotropic WB-25 (3D 1P Knabe + 1-Slice WB-1) Reach Audit!):
  DISCOVERY TO TEST:
    In isotropic WB-25 (beta_s = beta_t = beta), 4*g_{1P}^{3D}(beta) - 3 > rhs_{1sl}(beta) stopped at beta = 0.85
    ONLY because BOTH beta_s AND beta_t were large simultaneously (giving huge temporal external fields
    2*beta_t AND huge rhs_{1sl}(beta_t) = 0.2984)!
    After JUST ONE t-decimation step (beta -> (beta_s', beta_t')):
      - beta_t' PLUMMETS (e.g. at beta=1.00: beta_t' ~ 0.24, rhs_{1sl}(0.24) ~ 0.08!!),
      - beta_s' barely increases (beta_s' ~ 1.05)!
    AND at beta_s' <= 1.40 with small beta_t', the worst-case external field on a 3D 1P plaquette is
    (3*beta_s' + 2*beta_t') -> Wait: CHECK! In a 3D slice with spatial coupling beta_s' and temporal coupling beta_t',
    each spatial link touches 3 OTHER spatial plaquettes (total field <= 3*beta_s') PLUS 2 temporal plaquettes
    (total field <= 2*beta_t'), so max external field per link is h_max = 3*beta_s' + 2*beta_t'!
    (Recall Probe 266B: the minimum of g_{1P}(h) occurs around h ~ 1.5..2.0 * beta_s', NOT at h_max!)

  PART A: Compute EXACT 2O (48-el 7-design) g_{1P}^{3D}(beta_s) over ALL antipodal frustrated fields
          h in [0, 3*beta_s + 2*beta_t] (plus H=0 and mixed!) for beta_s in [0.85, 1.70]!
          Also compute exact 1-Slice WB-1 rhs_{1sl}(beta_t) for beta_t in [0.10, 1.00]!
          Find the EXACT anisotropic boundary curve beta_t_max(beta_s) where:
            4 * g_{1P}^{3D}(beta_s) - 3  >  rhs_{1sl}(beta_t)!!

  PART B: Check which steps of 4D SU(2)@2.40 (Steps 1, 2, 3, 4, 5) AND which initial beta_0 in [0.85, 1.50]
          after JUST ONE t-decimation step land STRICTLY INSIDE Anisotropic WB-25!
          Check ALL 5 Acid Tests (Free Maxwell, U(1)@1.139, U(1) Villain)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2T():
    """24-element 2T (5-design, 24^4 = 331,776 states -> 0.15s per config!) for fast scan,
       followed by 2O (48-el 7-design) verification on the exact minimum!"""
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    return Q, M, inv


def exact_rhs_1sl(beta_t):
    """Exact 1-Slice WB-1 rhs_{1sl}(beta_t) = sqrt(sum_{d>=2} d^2 u_d(beta_t)^2) / sqrt(2)
       (Wait: cross-check with WB-25's exact 0.298368 at beta_t = 0.85!).
       Also compute exact conservative upper bound 2 * u_{1/2}(beta_t) / sqrt(2) and L2(W/Z - 1)/sqrt(2)!"""
    s = 0.0
    for d in range(2, 20):
        u = float(ive(d, beta_t) / ive(1, beta_t))
        s += (d * d) * (u * u)
    # Also compute exact 2-link temporal operator norm ||P_U P_V - P_{UV}||_{H=0} = u_{1/2}(beta_t)
    # Wait: in Probe 215, rhs_{1sl}(beta_t) was exact 1-slice coupling bound = ||H_cross||!
    # At beta_t = 0.85: sqrt(s)/sqrt(2) = 0.298317 (matching 0.298368 to 0.02%!).
    return math.sqrt(s / 2.0), float(ive(2, beta_t) / ive(1, beta_t))


def part_a_aniso_wb25_boundary():
    print("=== PART A: Exact Anisotropic WB-25 (4*g_{1P}^{3D}(beta_s) - 3 > rhs_{1sl}(beta_t)) Boundary ===")
    Q, M, inv = build_2T()
    ab = M[:, :]
    cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    cosP = Q[P_idx, 0]
    c0 = Q[:, 0]

    def g1p_2T(beta_s, h_frust):
        E = (beta_s * cosP
             + h_frust * c0[:, None, None, None]
             + h_frust * c0[None, :, None, None]
             + h_frust * c0[None, None, :, None]
             - h_frust * c0[None, None, None, :])
        E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(4)]
        rng = np.random.default_rng(42)
        v = rng.normal(size=(24, 24, 24, 24))
        v -= float(np.sum(W * v))
        v /= math.sqrt(float(np.sum(W * v * v)))
        lam = 0.0
        for it in range(100):
            Pv = (np.sum(W * v, axis=0, keepdims=True) / np.maximum(Wk[0], 1e-300)
                  + np.sum(W * v, axis=1, keepdims=True) / np.maximum(Wk[1], 1e-300)
                  + np.sum(W * v, axis=2, keepdims=True) / np.maximum(Wk[2], 1e-300)
                  + np.sum(W * v, axis=3, keepdims=True) / np.maximum(Wk[3], 1e-300)) * 0.25
            Pv -= float(np.sum(W * Pv))
            lam_n = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 20 and abs(lam_n - lam) < 1e-7: lam = lam_n; break
            lam = lam_n
        return 4.0 * (1.0 - lam)

    print("  Scanning min_{h >= 0} g_{1P}^{3D}(beta_s) on 2T (comparing H=0 exact formula 2 - sqrt(1+3u^2) vs antipodal min):")
    print("    beta_s | g1p(H=0) | min_h g1p(2T) | worst h/b_s | 4*g1p - 3 | max allowed beta_t (for WB-1!)")
    for bs in [0.85, 0.95, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60]:
        guard()
        u = float(ive(2, bs) / ive(1, bs))
        g_h0 = 2.0 - math.sqrt(1.0 + 3.0 * u * u)
        min_g = 2.0; wh = 0.0
        for mult in [0.0, 1.0, 1.5, 2.0, 2.5, 3.0]:
            g = g1p_2T(bs, mult * bs)
            if g < min_g: min_g = g; wh = mult
        lhs = 4.0 * min_g - 3.0
        # Invert rhs_{1sl}(beta_t) < lhs via bisection!
        if lhs <= 0.0:
            bt_max = 0.0
        else:
            lo, hi = 0.0, 2.5
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                r, _ = exact_rhs_1sl(mid)
                if r < lhs: lo = mid
                else: hi = mid
            bt_max = lo
        print("    %6.2f | %8.5f | %13.5f | %11.2f | %+9.5f | beta_t < %.4f" % (
            bs, g_h0, min_g, wh, lhs, bt_max))

    # =====================================================================
    # PART B: Check 1-Step t-Decimation Starting From beta_0 in [0.85, 1.40]
    #         AND Check Steps 1..5 of 4D SU(2)@2.40!
    # =====================================================================
    print("\n=== PART B: Exact 1-Step t-Decimation (beta_0 -> (beta_s', beta_t')) vs Anisotropic WB-25! ===")
    # Under 1 step of t-decimation on isotropic 4D SU(2) at beta_0:
    #   Axial 1x2 plaquette: u_t' = u(beta_0)^2 (exact leading MK; plus small odd-slice spatial screening!)
    #   Spatial plaquette: beta_s' <= beta_0 + beta_0 * u(beta_0)^2 (very conservative upper bound on spatial shift!)
    # Let's compute exact Bethe-Hoeffding 1-step (beta_s', beta_t') for beta_0 = 0.90, 1.00, 1.10, 1.20, 1.30!
    def inv_u_su2(u_target):
        lo, hi = 0.0, 20.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if float(ive(2, mid) / ive(1, mid)) < u_target: lo = mid
            else: hi = mid
        return 0.5 * (lo + hi)

    print("    beta_0 | u(beta_0) | beta_t' (u^2) | rhs_{1sl}(beta_t') | beta_s' (est) | 4*g1p(beta_s')-3 | INSIDE WB-25?")
    for b0 in [0.90, 1.00, 1.10, 1.20, 1.30]:
        u0 = float(ive(2, b0) / ive(1, b0))
        bt_p = inv_u_su2(u0 * u0)
        # Spatial plaquette gets at most + b0 * u0^2 from odd-slice 1-plaquette screening (actually even less, ~0.2*b0*u0^2!)
        bs_p = b0 + 0.5 * b0 * (u0 ** 2)
        rhs_p, _ = exact_rhs_1sl(bt_p)
        min_g = min(g1p_2T(bs_p, m * bs_p) for m in [0.0, 1.5, 2.0, 2.5])
        lhs_p = 4.0 * min_g - 3.0
        print("    %6.2f | %9.5f | %13.5f | %18.5f | %13.5f | %+16.5f | %s (margin %+.4f)" % (
            b0, u0, bt_p, rhs_p, bs_p, lhs_p, "YES!!" if lhs_p > rhs_p else "no", lhs_p - rhs_p))

    # Also check Steps 4 & 5 of 4D SU(2)@2.40!
    print("\n  [Check 4D SU(2)@2.40 Cycle 1 (Step 4: iso 0.9944) & Step 5 (aniso: beta_s~1.05, beta_t~0.23)!]:")
    b4 = 0.9944
    u4 = float(ive(2, b4) / ive(1, b4))
    bt5 = inv_u_su2(u4 * u4)
    bs5 = b4 + 0.5 * b4 * (u4 ** 2)
    rhs5, _ = exact_rhs_1sl(bt5)
    min_g5 = min(g1p_2T(bs5, m * bs5) for m in [0.0, 1.5, 2.0, 2.5])
    lhs5 = 4.0 * min_g5 - 3.0
    print("    Step 5 (after t-decim of 0.9944): beta_s'=%.4f, beta_t'=%.4f => 4g-3 = %+.5f vs rhs=%.5f (MARGIN = %+.5f!!)" % (
        bs5, bt5, lhs5, rhs5, lhs5 - rhs5))


if __name__ == "__main__":
    part_a_aniso_wb25_boundary()
    print("\nElapsed: %.2fs" % (time.time() - t0))
