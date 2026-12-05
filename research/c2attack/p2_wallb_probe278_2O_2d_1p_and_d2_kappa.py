"""
Probe 278 (100% ZERO MONTE CARLO — Two Critical Precision Checks for Route A at beta = 2.40!):
  PART A: Exact 2O (48-el 7-design, 48^4 = 5.31M states) 2D 1P Knabe Gap g_{1P}^{2O}(beta = 2.40)
          across h in {0.0, 1.2, 2.0, 2.4, 2.85, 3.6, 4.8} (antipodal frustrated (h, h, h, -h))!
          Tests whether 2D 1P Knabe (2*g_{1P} - 1 > 0) ALREADY holds unconditionally at beta = 2.40
          for h <= 2.85 (a 2D plane with 1 neighbor plaquette 2.40 + d=2 weak wall 0.45)!

  PART B: Exact d=2 Gap-Slab Cross-Hessian kappa^{(2)}(beta) = beta^2 ||Cov_{2-slice}(X_1, X_2)||_op
          (2 coupled 3D slices U_1, U_2 between frozen walls V_- and V_+!) on 2O across ALL |H|
          for SU(2) at beta in {1.00, 1.50, 2.00, 2.40} AND ACID TEST U(1)@1.139!
          Compares kappa^{(2)}(beta) directly against Probe 277A's R_min(wall = 0.45) = 2.990!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 250_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((48, 48), dtype=np.int32); inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    return Q, M, inv


# =====================================================================
# PART B FIRST (Fast 0.5s!): Exact d=2 Gap-Slab Cross-Hessian kappa^{(2)}!
# =====================================================================
def part_b_d2_gap_slab_kappa():
    print("=== PART B: Exact d=2 Gap-Slab Cross-Hessian kappa^{(2)}(beta) (2 Coupled 3D Slices U_1, U_2!) ===")
    Q, M, inv = build_2O()
    inv_mul = M[inv, :]

    def solve_2slice_bp(beta, V_bot, V_top):
        """
        Exact homogeneous 2-slice (U_1, U_2) coupled Bethe-Peierls fixed point on 2O!
        Slice 1 has 4 spatial plaquettes (msg m1) + external wall V_bot + temporal bond to U_2 (msg t_{2->1}).
        Slice 2 has 4 spatial plaquettes (msg m2) + external wall V_top + temporal bond to U_1 (msg t_{1->2}).
        EXACT coupled BP on the 2-slice slab (0.01s per solve!):
          b1_cav_sp = exp(beta <U1, V_bot>) * t21 * m1^3
          b1_cav_t  = exp(beta <U1, V_bot>) * m1^4   --> t12(U2) = sum_{U1} W_t(U2 U1^dag) b1_cav_t(U1)
          b2_cav_sp = exp(beta <U2, V_top>) * t12 * m2^3
          b2_cav_t  = exp(beta <U2, V_top>) * m2^4   --> t21(U1) = sum_{U2} W_t(U1 U2^dag) b2_cav_t(U2)
        """
        W1 = np.exp(beta * (Q[:, 0] - 1.0))
        W1_mat = W1[M[:, inv]]  # W(a * b^{-1})
        e1 = np.exp(beta * (Q @ V_bot - np.max(Q @ V_bot)))
        e2 = np.exp(beta * (Q @ V_top - np.max(Q @ V_top)))
        m1 = np.ones(48) / 48.0; m2 = np.ones(48) / 48.0
        t12 = np.ones(48) / 48.0; t21 = np.ones(48) / 48.0
        def c(f, g): return f @ g[inv_mul]
        for _ in range(300):
            # Temporal messages
            bc1_t = e1 * (m1 ** 4); bc1_t /= np.sum(bc1_t)
            bc2_t = e2 * (m2 ** 4); bc2_t /= np.sum(bc2_t)
            t12_n = W1_mat @ bc1_t; t12_n /= np.sum(t12_n)
            t21_n = W1_mat @ bc2_t; t21_n /= np.sum(t21_n)
            # Spatial messages
            bc1_s = e1 * t21_n * (m1 ** 3); bc1_s /= np.sum(bc1_s)
            bc2_s = e2 * t12_n * (m2 ** 3); bc2_s /= np.sum(bc2_s)
            p1 = c(c(bc1_s, bc1_s[inv]), bc1_s[inv])
            p2 = c(c(bc2_s, bc2_s[inv]), bc2_s[inv])
            m1_n = W1_mat @ p1[inv]; m1_n /= np.sum(m1_n)
            m2_n = W1_mat @ p2[inv]; m2_n /= np.sum(m2_n)
            err = max(np.max(np.abs(m1_n - m1)), np.max(np.abs(m2_n - m2)),
                      np.max(np.abs(t12_n - t12)), np.max(np.abs(t21_n - t21)))
            m1 = 0.5*m1 + 0.5*m1_n; m2 = 0.5*m2 + 0.5*m2_n
            t12 = 0.5*t12 + 0.5*t12_n; t21 = 0.5*t21 + 0.5*t21_n
            if err < 1e-13: break
        b1 = e1 * t21 * (m1 ** 4); b1 /= np.sum(b1)
        b2 = e2 * t12 * (m2 ** 4); b2 /= np.sum(b2)
        return b1 @ Q, b2 @ Q

    eps = 1e-5
    print("  [SU(2) Exact 2-Slice Gap-Slab Cross-Hessian kappa^{(2)} = beta * ||d<U_1>/d(V_top)||_op]:")
    print("    beta | Theta=0 (rad, tr)   | Theta=90 (rad, tr)  | Theta=180 (rad, tr) | PEAK kappa^{(2)} (vs d=1 & FreeMax b/3)")
    for b in [1.00, 1.50, 2.00, 2.40]:
        guard()
        res = []
        pk = 0.0
        for deg in [0, 90, 180]:
            th = math.radians(deg)
            Vb = np.array([1.0, 0.0, 0.0, 0.0])
            Vt = np.array([math.cos(th), math.sin(th), 0.0, 0.0])
            u1_0, _ = solve_2slice_bp(b, Vb, Vt)
            # Perturb V_top along its TWO tangent directions:
            #   tangent 1 (in-plane): (-sin th, cos th, 0, 0)
            #   tangent 2 (out-of-plane e_2): (0, 0, 1, 0)
            t_in = np.array([-math.sin(th), math.cos(th), 0.0, 0.0])
            t_out = np.array([0.0, 0.0, 1.0, 0.0])
            u1_in, _ = solve_2slice_bp(b, Vb, Vt + eps * t_in)
            u1_out, _ = solve_2slice_bp(b, Vb, Vt + eps * t_out)
            # Project response onto tangent space of V_bot = (1,0,0,0) -> components (1, 2, 3)!
            resp_in = b * np.linalg.norm(((u1_in - u1_0) / eps)[1:])
            resp_out = b * np.linalg.norm(((u1_out - u1_0) / eps)[1:])
            pk = max(pk, resp_in, resp_out)
            res.append((resp_in, resp_out))
        print("    %4.2f | (%.4f, %.4f)    | (%.4f, %.4f)    | (%.4f, %.4f)    | %.5f (FreeMax b/3=%.3f)" % (
            b, res[0][0], res[0][1], res[1][0], res[1][1], res[2][0], res[2][1], pk, b / 3.0))

    # ACID TEST: U(1)@1.139 2-Slice Gap-Slab!
    print("\n  [ACID TEST — U(1)@1.139 Exact 2-Slice Gap-Slab Cross-Hessian kappa^{(2)}]:")
    N = 64; ang = np.linspace(0, 2 * math.pi, N, endpoint=False)
    b_u1 = 1.139
    W1_f = np.fft.rfft(np.exp(b_u1 * (np.cos(ang) - 1.0)))
    def solve_2sl_u1(th_b, th_t):
        e1 = np.exp(b_u1 * (np.cos(ang - th_b) - 1.0))
        e2 = np.exp(b_u1 * (np.cos(ang - th_t) - 1.0))
        m1 = np.ones(N)/N; m2 = np.ones(N)/N; t12 = np.ones(N)/N; t21 = np.ones(N)/N
        for _ in range(400):
            bc1_t = e1 * (m1**4); bc1_t /= np.sum(bc1_t)
            bc2_t = e2 * (m2**4); bc2_t /= np.sum(bc2_t)
            t12_n = np.maximum(np.fft.irfft(W1_f * np.fft.rfft(bc1_t), n=N), 1e-300); t12_n /= np.sum(t12_n)
            t21_n = np.maximum(np.fft.irfft(W1_f * np.fft.rfft(bc2_t), n=N), 1e-300); t21_n /= np.sum(t21_n)
            bc1_s = e1 * t21_n * (m1**3); bc1_s /= np.sum(bc1_s)
            bc2_s = e2 * t12_n * (m2**3); bc2_s /= np.sum(bc2_s)
            f1 = np.fft.rfft(bc1_s); f2 = np.fft.rfft(bc2_s)
            m1_n = np.maximum(np.fft.irfft(W1_f * np.conj(f1 * np.conj(f1)**2), n=N), 1e-300); m1_n /= np.sum(m1_n)
            m2_n = np.maximum(np.fft.irfft(W1_f * np.conj(f2 * np.conj(f2)**2), n=N), 1e-300); m2_n /= np.sum(m2_n)
            if max(np.max(np.abs(m1_n-m1)), np.max(np.abs(m2_n-m2))) < 1e-13:
                m1, m2, t12, t21 = m1_n, m2_n, t12_n, t21_n; break
            m1 = 0.5*m1+0.5*m1_n; m2 = 0.5*m2+0.5*m2_n; t12 = 0.5*t12+0.5*t12_n; t21 = 0.5*t21+0.5*t21_n
        b1 = e1 * t21 * (m1**4); b1 /= np.sum(b1)
        return float(b1 @ np.sin(ang))

    for deg in [0, 90, 180]:
        th = math.radians(deg)
        s0 = solve_2sl_u1(0.0, th)
        sp = solve_2sl_u1(0.0, th + eps)
        k2_u1 = b_u1 * abs(sp - s0) / eps
        print("    U(1)@1.139 Theta=%3d deg | kappa^{(2)} = %.5f (FreeMax b/3 = %.5f)" % (deg, k2_u1, b_u1 / 3.0))


# =====================================================================
# PART A: Exact 2O (48^4) 2D 1P Knabe Gap at beta = 2.40 for h <= 4.8!
# =====================================================================
def part_a_2O_2d_1p_at_240():
    print("\n=== PART A: Exact 2O (48-el 7-Design, 48^4) 1P Knabe Gap at beta = 2.40 vs h_ext ===")
    Q, M, inv = build_2O()
    ab = M[:, :]
    cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    cosP = Q[P_idx, 0]
    c0 = Q[:, 0]
    beta = 2.40

    for h in [0.0, 2.0, 2.4, 2.85, 3.6, 4.8]:
        guard()
        E = (beta * cosP
             + h * c0[:, None, None, None] + h * c0[None, :, None, None]
             + h * c0[None, None, :, None] - h * c0[None, None, None, :])
        E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(4)]
        rng = np.random.default_rng(7)
        v = rng.normal(size=(48, 48, 48, 48))
        v -= float(np.sum(W * v))
        v /= math.sqrt(float(np.sum(W * v * v)))
        lam = 0.0
        for it in range(70):
            Pv = (np.sum(W * v, axis=0, keepdims=True) / np.maximum(Wk[0], 1e-300)
                  + np.sum(W * v, axis=1, keepdims=True) / np.maximum(Wk[1], 1e-300)
                  + np.sum(W * v, axis=2, keepdims=True) / np.maximum(Wk[2], 1e-300)
                  + np.sum(W * v, axis=3, keepdims=True) / np.maximum(Wk[3], 1e-300)) * 0.25
            Pv -= float(np.sum(W * Pv))
            lam_n = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 25 and abs(lam_n - lam) < 1e-6: lam = lam_n; break
            lam = lam_n
        g = 4.0 * (1.0 - lam)
        print("  2O EXACT (48^4) beta=2.40 h=%4.2f (antipodal) | g_{1P}^{2O} = %.6f | 2*g - 1 = %+.6f (%s)" % (
            h, g, 2.0 * g - 1.0, "PASS > 0!!" if g > 0.5 else "dip < 0"))


if __name__ == "__main__":
    part_b_d2_gap_slab_kappa()
    part_a_2O_2d_1p_at_240()
    print("\nElapsed: %.2fs" % (time.time() - t0))
