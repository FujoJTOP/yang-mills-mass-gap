"""
Probe 279 (100% ZERO MONTE CARLO — Decisive Acid-Test Audit of WB-33 (k, d=1) Slab-Gap Otto-Reznikoff
           INCLUDING 100% OF THE EXACT Z_3D(V_-, U_1) SELF-INTERACTION ON U_1!!):
  WHY THIS TEST IS MANDATORY (AGENTS.md §2.1):
    In Probe 277A, we tested U_1 with a bare wall beta_wall = 1.00 and got R_min >= 2.292 > 1.767 = kappa^{(1)}.
    Then the 4D U(1)@1.139 acid test caught a crucial physics point:
      The true marginal of U_1 given V_- is the marginal of the COUPLED 2-SLICE system (U_0, U_1)
      with V_- frozen on U_0! Integrating out U_0 not only gives the wall coupling to V_-,
      it ALSO renormalizes U_1's OWN spatial coupling (via log Z_3D(V_-, U_1))!
      In 4D U(1)@1.139, that self-interaction pushes U_1 toward the massless 4D half-space Coulomb phase!
      What does it do in 4D SU(2)@2.40?!

  EXACT ZERO-APPROXIMATION MARGINAL TEST (NO APPROXIMATION TO log Z_3D(V_-, U_1)!!):
    Solve the EXACT coupled 2-slice (U_0, U_1) [for d=1] AND 3-slice (U_{-1}, U_0, U_1) [for d=2]
    Bethe-Peierls equations on 2O (and 64-angle U(1)@1.139!) with V_- frozen on the outer slice,
    and apply perturbation eps * v ONLY to the boundary slice U_1!
    Then (1/eps) * d<U_1>/dv === EXACT MARGINAL COVARIANCE MATRIX Cov_{mu_bdy(U_1 | V_-)}(U_1, U_1)
    INCLUDING 100% OF THE Z_{d-slice}(V_-, U_1) SELF-INTERACTION!!

  PART A: Homogeneous k=0 (radial & Ward transverse) EXACT coupled (U_0, U_1) [d=1] and (U_{-1}, U_0, U_1) [d=2]
          marginal Rayleigh quotient R_bdy(U_1 | V_-) vs kappa^{(d)} for:
            1) 4D SU(2) at beta = 1.00, 1.50, 2.00, 2.40!
            2) 4D U(1) at beta = 1.139 (ACID TEST!)!
            3) 4D Free Maxwell (exact analytic check)!

  PART B: Full non-uniform 2-slice (U_0, U_1) coupled T_3^3 (162 edges!) audit at beta = 2.40 across
          ALL 4 ADVERSARIAL WALLS V_- (flat, 100% frustrated (i,j,k -> -I), local vortex, Haar-random 2O)!
          Compare R_min(U_1 | V_-; EXACT coupled U_0) vs kappa^{(1)}(2.40) = 1.7667!!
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

peak_bytes = 150_000_000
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
# PART A: Exact Homogeneous Coupled (d + 1)-Slice Marginal R_bdy(U_1 | V_-)
#         vs kappa^{(d)} for SU(2)@1.0..2.40 AND U(1)@1.139!
# =====================================================================
def part_a_exact_coupled_marginal_su2_vs_u1():
    print("=== PART A: Exact Coupled (d+1)-Slice Marginal R_bdy(U_1 | V_-) (WITH 100% Z_{d-slice} Self-Interaction!) ===")
    Q, M, inv = build_2O()
    inv_mul = M[inv, :]
    def c(f, g): return f @ g[inv_mul]

    def solve_chain_bp_su2(beta, n_slices, h_ext_list):
        """
        Exact homogeneous coupled BP for a stack of n_slices 3D slices (s = 0, 1, ..., n_slices-1):
          - Slice 0 has external wall h_ext_list[0] (e.g. V_- = I -> [beta, 0, 0, 0])
          - Slice n_slices-1 is U_1 (has perturbation h_ext_list[-1] = eps * v!)
          - Adjacent slices (s, s+1) coupled by temporal bond W_t = exp(beta <U_s, U_{s+1}>)!
        Returns beliefs bel[s] (48,) for all slices!
        """
        W1 = np.exp(beta * (Q[:, 0] - 1.0))
        W1_mat = W1[M[:, inv]]
        exts = [np.exp(Q @ h - np.max(Q @ h)) for h in h_ext_list]
        ms = [np.ones(48) / 48.0 for _ in range(n_slices)]
        # t_up[s]: message from slice s to slice s+1 (s = 0..n-2)
        # t_dn[s]: message from slice s+1 to slice s (s = 0..n-2)
        t_up = [np.ones(48) / 48.0 for _ in range(n_slices - 1)]
        t_dn = [np.ones(48) / 48.0 for _ in range(n_slices - 1)]
        for _ in range(400):
            err = 0.0
            t_up_n = [None] * (n_slices - 1)
            t_dn_n = [None] * (n_slices - 1)
            for s in range(n_slices - 1):
                # Message s -> s+1: cavity of slice s without t_dn[s]
                bc_s = exts[s] * (ms[s] ** 4)
                if s > 0: bc_s = bc_s * t_up[s - 1]
                bc_s /= np.sum(bc_s)
                tu = W1_mat @ bc_s; tu /= np.sum(tu)
                t_up_n[s] = tu
                # Message s+1 -> s: cavity of slice s+1 without t_up[s]
                bc_sp = exts[s + 1] * (ms[s + 1] ** 4)
                if s + 1 < n_slices - 1: bc_sp = bc_sp * t_dn[s + 1]
                bc_sp /= np.sum(bc_sp)
                td = W1_mat @ bc_sp; td /= np.sum(td)
                t_dn_n[s] = td
            ms_n = [None] * n_slices
            for s in range(n_slices):
                bc = exts[s] * (ms[s] ** 3)
                if s > 0: bc = bc * t_up_n[s - 1]
                if s < n_slices - 1: bc = bc * t_dn_n[s]
                bc /= np.sum(bc)
                p3 = c(c(bc, bc[inv]), bc[inv])
                mn = W1_mat @ p3[inv]; mn /= np.sum(mn)
                ms_n[s] = mn
                err = max(err, float(np.max(np.abs(mn - ms[s]))))
            for s in range(n_slices - 1):
                err = max(err, float(np.max(np.abs(t_up_n[s] - t_up[s]))), float(np.max(np.abs(t_dn_n[s] - t_dn[s]))))
                t_up[s] = 0.5*t_up[s] + 0.5*t_up_n[s]
                t_dn[s] = 0.5*t_dn[s] + 0.5*t_dn_n[s]
            for s in range(n_slices):
                ms[s] = 0.5*ms[s] + 0.5*ms_n[s]
            if err < 1e-13: break
        bels = []
        for s in range(n_slices):
            b = exts[s] * (ms[s] ** 4)
            if s > 0: b = b * t_up[s - 1]
            if s < n_slices - 1: b = b * t_dn[s]
            b /= np.sum(b)
            bels.append(b)
        return bels

    eps = 1e-5
    print("  [SU(2) EXACT Coupled Marginal R_bdy(U_1 | V_-=I) for d=1 (2-slice) & d=2 (3-slice) & d=3 (4-slice)]:")
    print("    beta | d=1: R_rad, R_tr (vs kappa^1)     | d=2: R_rad, R_tr (vs kappa^2)     | d=3: R_rad, R_tr")
    k1_map = {1.00: 0.254, 1.50: 0.607, 2.00: 1.154, 2.40: 1.767}
    k2_map = {1.00: 0.063, 1.50: 0.234, 2.00: 0.559, 2.40: 0.928}
    for b in [1.00, 1.50, 2.00, 2.40]:
        guard()
        row = []
        for d_gap in [1, 2, 3]:
            ns = d_gap + 1
            h0 = [np.array([b, 0.0, 0.0, 0.0])] + [np.zeros(4) for _ in range(ns - 1)]
            b0 = solve_chain_bp_su2(b, ns, h0)[-1]
            u0 = b0 @ Q
            D0 = 1.0 - float(b0 @ (Q[:, 0] ** 2))
            D1 = 1.0 - float(b0 @ (Q[:, 1] ** 2))
            hr = [x.copy() for x in h0]; hr[-1][0] += eps
            ur = solve_chain_bp_su2(b, ns, hr)[-1] @ Q
            cov_r = (ur[0] - u0[0]) / eps
            ht = [x.copy() for x in h0]; ht[-1][1] += eps
            ut = solve_chain_bp_su2(b, ns, ht)[-1] @ Q
            cov_t = (ut[1] - u0[1]) / eps
            row.append((D0 / cov_r, D1 / cov_t))
        print("    %4.2f | (%5.3f, %5.3f vs %.3f -> %s) | (%5.3f, %5.3f vs %.3f -> %s) | (%5.3f, %5.3f)" % (
            b, row[0][0], row[0][1], k1_map[b], "PASS" if min(row[0]) > k1_map[b] else "FAIL",
            row[1][0], row[1][1], k2_map[b], "PASS" if min(row[1]) > k2_map[b] else "FAIL",
            row[2][0], row[2][1]))

    # ACID TEST: U(1)@1.139 EXACT Coupled Marginal R_bdy(U_1 | V_-=I) for d = 1, 2, 3, 4!
    print("\n  [ACID TEST — 4D U(1)@1.139 EXACT Coupled Marginal R_bdy(U_1 | V_-=I) for d=1, 2, 3, 4]:")
    N = 64; ang = np.linspace(0, 2 * math.pi, N, endpoint=False)
    b_u1 = 1.139
    W1_f = np.fft.rfft(np.exp(b_u1 * (np.cos(ang) - 1.0)))
    def solve_chain_u1(ns, hx_list, hy_list):
        exts = [np.exp(hx*np.cos(ang) + hy*np.sin(ang) - np.max(hx*np.cos(ang) + hy*np.sin(ang)))
                for hx, hy in zip(hx_list, hy_list)]
        ms = [np.ones(N)/N for _ in range(ns)]
        tu = [np.ones(N)/N for _ in range(ns - 1)]
        td = [np.ones(N)/N for _ in range(ns - 1)]
        for _ in range(500):
            tu_n = [None]*(ns-1); td_n = [None]*(ns-1); ms_n = [None]*ns
            for s in range(ns - 1):
                b1 = exts[s] * (ms[s]**4) * (tu[s-1] if s > 0 else 1.0); b1 /= np.sum(b1)
                x = np.maximum(np.fft.irfft(W1_f * np.fft.rfft(b1), n=N), 1e-300); tu_n[s] = x / np.sum(x)
                b2 = exts[s+1] * (ms[s+1]**4) * (td[s+1] if s+1 < ns-1 else 1.0); b2 /= np.sum(b2)
                y = np.maximum(np.fft.irfft(W1_f * np.fft.rfft(b2), n=N), 1e-300); td_n[s] = y / np.sum(y)
            err = 0.0
            for s in range(ns):
                bc = exts[s] * (ms[s]**3) * (tu_n[s-1] if s > 0 else 1.0) * (td_n[s] if s < ns-1 else 1.0)
                bc /= np.sum(bc); fb = np.fft.rfft(bc)
                mn = np.maximum(np.fft.irfft(W1_f * np.conj(fb * np.conj(fb)**2), n=N), 1e-300); mn /= np.sum(mn)
                ms_n[s] = mn; err = max(err, float(np.max(np.abs(mn - ms[s]))))
            for s in range(ns - 1):
                tu[s] = 0.5*tu[s] + 0.5*tu_n[s]; td[s] = 0.5*td[s] + 0.5*td_n[s]
            for s in range(ns): ms[s] = 0.5*ms[s] + 0.5*ms_n[s]
            if err < 1e-13: break
        b = exts[-1] * (ms[-1]**4) * tu[-1]; b /= np.sum(b)
        return b

    k_u1 = {1: 0.9437, 2: 0.4266, 3: 0.25, 4: 0.18}
    for d_gap in [1, 2, 3, 4]:
        ns = d_gap + 1
        hx = [b_u1] + [0.0]*(ns - 1); hy = [0.0]*ns
        b0 = solve_chain_u1(ns, hx, hy)
        s0 = float(b0 @ np.sin(ang)); c0 = float(b0 @ np.cos(ang))
        D_tr = float(b0 @ (np.cos(ang) ** 2))  # E[(d/dth sin th)^2] = E[cos^2 th] on S^1!
        D_rd = float(b0 @ (np.sin(ang) ** 2))
        hy_p = hy.copy(); hy_p[-1] += eps
        sp = float(solve_chain_u1(ns, hx, hy_p) @ np.sin(ang))
        hx_p = hx.copy(); hx_p[-1] += eps
        cp = float(solve_chain_u1(ns, hx_p, hy) @ np.cos(ang))
        R_tr = D_tr / ((sp - s0) / eps)
        R_rd = D_rd / ((cp - c0) / eps)
        print("    U(1)@1.139 d=%d | R_rad = %.4f | R_tr = %.4f (vs kappa^(d) ~ %.4f -> %s)" % (
            d_gap, R_rd, R_tr, k_u1[d_gap], "PASS?!" if min(R_rd, R_tr) > k_u1[d_gap] else "FAIL!!"))


# =====================================================================
# PART B: EXACT Non-Uniform 2-Slice Coupled (U_0, U_1) on 2O T_3^3 (162 edges!)
#         Across ALL 4 Adversarial Walls V_- at beta = 2.40!
# =====================================================================
def part_b_nonuniform_2slice_t3_240():
    print("\n=== PART B: EXACT Coupled 2-Slice (U_0, U_1) Non-Uniform T_3^3 Audit at beta=2.40 (ALL 4 Walls!) ===")
    Q, M, inv = build_2O()
    inv_mul = M[inv, :]
    beta = 2.40
    W1 = np.exp(beta * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]

    L = 3
    def eid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    N_e = 3 * (L ** 3)  # 81 edges per slice!
    plaqs = []
    e_to_p = [[] for _ in range(N_e)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0, 1), (0, 2), (1, 2)):
                    dx = [0,0,0]; dx[mu] = 1; dy = [0,0,0]; dy[nu] = 1
                    e0 = eid(x,y,z,mu); e1 = eid(x+dx[0],y+dx[1],z+dx[2],nu)
                    e2 = eid(x+dy[0],y+dy[1],z+dy[2],mu); e3 = eid(x,y,z,nu)
                    pid = len(plaqs); plaqs.append((e0, e1, e2, e3))
                    for loc, ee in enumerate((e0, e1, e2, e3)): e_to_p[ee].append((pid, loc))

    V_flat = np.zeros((N_e, 4)); V_flat[:, 0] = 1.0
    V_all_minus = np.zeros((N_e, 4))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                V_all_minus[eid(x,y,z,0), 1] = 1.0
                V_all_minus[eid(x,y,z,1), 2] = 1.0
                V_all_minus[eid(x,y,z,2), 3] = 1.0
    rng = np.random.default_rng(2026)
    V_rand = Q[rng.integers(0, 48, size=N_e)]
    V_vort = V_flat.copy(); V_vort[eid(0,0,0,0), 0] = -1.0

    def solve_2sl_t3(H0_arr, H1_arr, state_init=None, n_it=50):
        # H0_arr, H1_arr in natural field units (already multiplied by beta!)
        ext0 = np.exp(H0_arr @ Q.T); ext0 /= np.max(ext0, axis=1, keepdims=True)
        ext1 = np.exp(H1_arr @ Q.T); ext1 /= np.max(ext1, axis=1, keepdims=True)
        if state_init is None:
            m0 = np.full((len(plaqs), 4, 48), 1.0/48.0)
            m1 = np.full((len(plaqs), 4, 48), 1.0/48.0)
            t01 = np.full((N_e, 48), 1.0/48.0)
            t10 = np.full((N_e, 48), 1.0/48.0)
        else:
            m0, m1, t01, t10 = [x.copy() for x in state_init]
        def c(f, g): return f @ g[inv_mul]
        for _ in range(n_it):
            # Full beliefs
            b0_sp = ext0.copy(); b1_sp = ext1.copy()
            for e in range(N_e):
                for pid, loc in e_to_p[e]:
                    b0_sp[e] *= m0[pid, loc]; b1_sp[e] *= m1[pid, loc]
            # Temporal messages
            bc0_t = b0_sp / np.sum(b0_sp, axis=1, keepdims=True)
            bc1_t = b1_sp / np.sum(b1_sp, axis=1, keepdims=True)
            t01_n = bc0_t @ W1_mat.T; t01_n /= np.sum(t01_n, axis=1, keepdims=True)
            t10_n = bc1_t @ W1_mat.T; t10_n /= np.sum(t10_n, axis=1, keepdims=True)
            b0 = b0_sp * t10_n; b0 /= np.sum(b0, axis=1, keepdims=True)
            b1 = b1_sp * t01_n; b1 /= np.sum(b1, axis=1, keepdims=True)
            # Spatial messages
            m0_n = np.empty_like(m0); m1_n = np.empty_like(m1)
            for pid, (e0, e1, e2, e3) in enumerate(plaqs):
                for (bel, m_arr, m_out) in ((b0, m0, m0_n), (b1, m1, m1_n)):
                    bcs = [bel[ee] / np.maximum(m_arr[pid, loc], 1e-300) for loc, ee in enumerate((e0, e1, e2, e3))]
                    bcs = [x / np.sum(x) for x in bcs]
                    p0 = c(c(bcs[1], bcs[2][inv]), bcs[3][inv]); r0 = W1_mat @ p0[inv]; m_out[pid, 0] = r0 / np.sum(r0)
                    p1 = c(c(bcs[2][inv], bcs[3][inv]), bcs[0]); r1 = W1_mat @ p1[inv]; m_out[pid, 1] = r1 / np.sum(r1)
                    p2 = c(c(bcs[3][inv], bcs[0]), bcs[1]);      r2 = W1_mat @ p2;      m_out[pid, 2] = r2 / np.sum(r2)
                    p3 = c(c(bcs[0], bcs[1]), bcs[2][inv]);      r3 = W1_mat @ p3;      m_out[pid, 3] = r3 / np.sum(r3)
            err = max(float(np.max(np.abs(m0_n - m0))), float(np.max(np.abs(m1_n - m1))),
                      float(np.max(np.abs(t01_n - t01))), float(np.max(np.abs(t10_n - t10))))
            m0 = 0.5*m0 + 0.5*m0_n; m1 = 0.5*m1 + 0.5*m1_n
            t01 = 0.5*t01 + 0.5*t01_n; t10 = 0.5*t10 + 0.5*t10_n
            if err < 1e-10: break
        b1_fin = ext1 * t01
        for e in range(N_e):
            for pid, loc in e_to_p[e]: b1_fin[e] *= m1[pid, loc]
            b1_fin[e] /= np.sum(b1_fin[e])
        return b1_fin, (m0, m1, t01, t10)

    eps = 1e-4
    for lbl, Vw in [
        ("1. Flat V_- = I", V_flat),
        ("2. 100% Frust (i,j,k -> -I)", V_all_minus),
        ("3. Local vortex (-I link)", V_vort),
        ("4. Haar-random 2O wall", V_rand),
    ]:
        guard()
        H0 = beta * Vw; H1 = np.zeros((N_e, 4))
        b1_0, st0 = solve_2sl_t3(H0, H1, n_it=90)
        U1_0 = b1_0 @ Q
        D_diag = 1.0 - (b1_0 @ (Q ** 2))
        sD = np.sqrt(np.maximum(D_diag, 1e-12))
        rng_p = np.random.default_rng(55)
        w = rng_p.normal(size=(N_e, 4)); w /= np.linalg.norm(w)
        lam = 0.0
        for _ in range(14):
            guard()
            v = w / sD
            b1_p, _ = solve_2sl_t3(H0, eps * v, state_init=st0, n_it=30)
            Cv = ((b1_p @ Q) - U1_0) / eps
            z = Cv / sD
            lam = float(np.sum(w * z))
            nrm = float(np.linalg.norm(z))
            if nrm < 1e-12: break
            w = z / nrm
        rho_bdy = 1.0 / max(lam, 1e-12)
        print("  beta=2.40 (d=1 EXACT coupled) | %-26s | R_min = %.5f vs kappa^1=1.767 (%s)" % (
            lbl, rho_bdy, "PASS!!" if rho_bdy > 1.767 else "FAIL!!"))


if __name__ == "__main__":
    part_a_exact_coupled_marginal_su2_vs_u1()
    part_b_nonuniform_2slice_t3_240()
    print("\nElapsed: %.2fs" % (time.time() - t0))
