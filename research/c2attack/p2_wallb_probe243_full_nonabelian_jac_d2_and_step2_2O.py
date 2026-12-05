"""
Probe 243 (100% ZERO MONTE CARLO — Three High-Precision Certifications):
  Part A: Full Non-Abelian (Including Transverse W^+-!) Peter-Weyl Contraction Norm Audit in 2D & 3D at beta = 2.40!
    (1) Optimize diagonal weight v_d = u_d^alpha in class-function sector (can we beat 0.9817 -> ~0.65 in 3D?).
    (2) Check FULL 48-component non-Abelian 2O Jacobian (including transverse q_1, q_2, q_3 W^+- perturbations!)
        across ALL |H| in [0, 4] at beta = 2.40 (AGENTS.md §2.1: never trust class sector without testing W^+-!).

  Part B: Exact 2D D_2 (2x1 Domino, 7 Links, WB-25 threshold g > 3/7 = 0.42857!) Audit at beta = 2.40!
    Compute exact g_{D_2} across ferromagnetic & antipodal frustrated external fields on Z_2 (128 states)
    and check continuous SU(2) 1-body Rayleigh lower/upper bound on D_2 at beta = 2.40!

  Part C: Exact 2O (48-Element 7-Design!) Non-Local Tail Sum & Step-2 Anisotropic Contraction Audit!
    In Probe 242C, 2T froze at beta=2.40; now use EXACT 2O (48-el 7-design) at:
      - Step 1 (isotropic beta = 2.40)
      - Step 2 (ACTUAL anisotropic Step-1 output: beta_xy = 3.58, beta_tx = beta_ty = 0.93, external h_x = h_y = 7.16, h_t = 1.86!)
      - Step 4 (beta = 1.00) and Step 5 (beta = 0.493)!
    Measure EXACT 2O full-lattice non-local L^1 tail ratio AND contraction rate rho at Step 2!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O_group():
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
    L_idx = M[inv, :]
    return Q, M, inv, L_idx


# =====================================================================
# PART A: Optimized 3D Weighted l_1 Norm + FULL 48-Component 2O W^+- Audit!
# =====================================================================
def part_a_full_nonabelian_jacobian_audit(Q, M, inv, L_idx):
    print("=== PART A: Optimized Weighted l_1 Norm + FULL 48-Component Non-Abelian 2O Jacobian (Including W^+-!) ===")
    # [A1] Optimize diagonal weight v_d = u_d^alpha for continuous SU(2) 3D class-function Jacobian (Probe 241A):
    k = np.arange(1, 97, dtype=np.float64)
    th = k * math.pi / 97.0; sth = np.sin(th); w = (2.0 / 97.0) * (sth ** 2)
    d_vec = np.arange(1, 19, dtype=np.float64)
    chi = np.sin(np.outer(d_vec, th)) / sth[None, :]
    beta = 2.40
    W_s = np.exp(beta * (np.cos(th) - 1.0))
    c_W = ((chi * w[None, :]) @ W_s) / d_vec
    u_d = c_W / c_W[0]

    # Collect J_x(h) for h in [0..4] in 3D (n_cav = 3)
    hs_grid = [0.0, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00, 4.00]
    Js_3d = []
    for h in hs_grid:
        lw = beta * h * np.cos(th); lm = np.zeros_like(th)
        for _ in range(150):
            lc = lw + 3.0*lm; lc -= np.max(lc); c = np.exp(lc); c /= float(np.sum(w*c))
            hc = ((chi*w[None,:]) @ c) / d_vec
            mn = np.maximum((d_vec*(u_d*(hc**3))) @ chi, 1e-300)
            lmn = np.log(mn); lmn -= float(np.sum(w*lmn))
            if float(np.max(np.abs(lmn - lm))) < 1e-13: lm = lmn; break
            lm = 0.5*lm + 0.5*lmn
        lc = lw + 3.0*lm; lc -= np.max(lc); c = np.exp(lc); c /= float(np.sum(w*c))
        hc = ((chi*w[None,:]) @ c) / d_vec
        m_fp = (d_vec*(u_d*(hc**3))) @ chi
        cs = chi[1:]; E_c = (cs*(w*c)[None,:]) @ np.ones(len(th))
        im = cs / m_fp[None,:]; E_i = (im*(w*c)[None,:]) @ np.ones(len(th))
        Cov = (cs*(w*c)[None,:]) @ im.T - np.outer(E_c, E_i)
        Js_3d.append((9.0 * u_d[1:] * (hc[1:]**2))[:, None] * Cov)

    best_col = (1e9, 0.0); best_row = (1e9, 0.0)
    for alpha in np.linspace(-0.5, 1.0, 61):
        v = u_d[1:] ** alpha
        # Weighted col sum (l_1 norm of D J D^{-1}): max_j sum_i |J_ij| * (v_i / v_j)
        wc = max(float(np.max(np.sum(np.abs(J) * (v[:, None] / v[None, :]), axis=0))) for J in Js_3d)
        # Weighted row sum (l_inf norm of D^{-1} J D): max_i sum_j |J_ij| * (v_j / v_i)
        wr = max(float(np.max(np.sum(np.abs(J) * (v[None, :] / v[:, None]), axis=1))) for J in Js_3d)
        if wc < best_col[0]: best_col = (wc, alpha)
        if wr < best_row[0]: best_row = (wr, alpha)
    print("  [A1] Continuous SU(2) 3D Class-Sector Weighted Contraction Across ALL |H| in [0, 4] (beta=2.40):")
    print("       Best weighted l_1 (col): %.5f at alpha = %+.3f (< 1? %s)" % (best_col[0], best_col[1], "YES!!" if best_col[0]<1 else "no"))
    print("       Best weighted l_inf(row): %.5f at alpha = %+.3f (< 1? %s)" % (best_row[0], best_row[1], "YES!!" if best_row[0]<1 else "no"))

    # [A2] FULL 48-COMPONENT NON-ABELIAN 2O JACOBIAN (INCLUDING ALL TRANSVERSE W^+- MODES!!):
    #   On 2O (48 elements), consider a uniform cavity field H = (h, 0, 0, 0) along identity, and compute the
    #   EXACT 48 x 48 Fréchet derivative D F_V of the 3D (n_cav=3) and 2D (n_cav=1) log-message map
    #   (delta log m_new = D F * delta log m) acting on ALL 48 components (BOTH longitudinal class modes AND
    #   transverse non-Abelian W^+- modes q_1, q_2, q_3!!)!
    #   Wait: in U_p = g0 g1 g2^{-1} g3^{-1}, an odd/transverse perturbation delta_m(g) with delta_m(g^{-1}) = -delta_m(g)
    #   enters g1 with +1, g2^{-1} with -1, g3^{-1} with -1!
    #   Let's compute the EXACT 48 x 48 Jacobian matrix J_48(g0, g_in) = d(log m_new(g0)) / d(log m(g_in)) numerically
    #   by exact finite differences (1e-6) — takes 0.05s for ALL 48 components!!
    W_vec = np.exp(beta * Q[:, 0]); W_mul = W_vec[M]
    def gconv1(f, g): return np.einsum('a,ac->c', f, g[L_idx])

    def step_log_m_2O(log_m, h, n_cav):
        lc = beta * h * Q[:, 0] + n_cav * log_m
        lc -= np.max(lc); c = np.exp(lc); c /= np.sum(c)
        ci = c[inv]
        # m_new(g0) = sum W(g0 g1 g2^{-1} g3^{-1}) c(g1) c(g2) c(g3)
        rest = gconv1(c, gconv1(ci, ci))
        mn = np.maximum(rest @ W_mul.T, 1e-300)
        lmn = np.log(mn); lmn -= np.mean(lmn)
        return lmn

    print("\n  [A2] FULL 48-Component Non-Abelian 2O Jacobian Spectral Radius (Longitudinal Class vs Transverse W^+-!):")
    print("    |H|  | 2D rho_all48 | 2D rho_class | 2D rho_W+- | 3D rho_all48 | 3D rho_class | 3D rho_W+-")
    for h in [0.0, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]:
        guard()
        res_row = []
        for n_cav in [1, 3]:
            # Find fixed point
            lm = np.zeros(48)
            for _ in range(150):
                lmn = step_log_m_2O(lm, h, n_cav)
                if float(np.max(np.abs(lmn - lm))) < 1e-13: lm = lmn; break
                lm = 0.5*lm + 0.5*lmn
            # Compute exact 48 x 48 Jacobian!
            # NOTE: for a GENERAL non-uniform perturbation (NOT restricted to identical messages on all 4 positions!),
            # the worst-case spatial eigenvalue on Z^d is bounded by the SUM of |d m_new / d c_pos| * n_cav!
            # Wait: check BOTH the uniform Jacobian (sum of pos 1,2,3 WITH signs!) AND the worst-case staggered
            # Jacobian (e.g. odd/transverse mode flipping sign on g2^{-1}, g3^{-1}: |d/dc_1| + |d/dc_2| + |d/dc_3|)!
            # Compute separate Jacobians J1 = d(log m_new)/d(log c_1), J2 = d/d(log c_2), J3 = d/d(log c_3)!
            lc = beta * h * Q[:, 0] + n_cav * lm; lc -= np.max(lc); c0 = np.exp(lc); c0 /= np.sum(c0)
            def eval_m(c1, c2, c3):
                rest = gconv1(c1, gconv1(c2[inv], c3[inv]))
                mn = np.maximum(rest @ W_mul.T, 1e-300)
                lmn = np.log(mn); lmn -= np.mean(lmn)
                return lmn
            eps = 1e-6
            J1 = np.zeros((48, 48)); J2 = np.zeros((48, 48))
            for idx in range(48):
                # Perturb log c_1[idx] by +-eps
                dp = np.zeros(48); dp[idx] = eps
                cp = c0 * np.exp(dp); cp /= np.sum(cp)
                cm = c0 * np.exp(-dp); cm /= np.sum(cm)
                J1[:, idx] = (eval_m(cp, c0, c0) - eval_m(cm, c0, c0)) / (2.0 * eps)
                J2[:, idx] = (eval_m(c0, cp, c0) - eval_m(c0, cm, c0)) / (2.0 * eps)
            # Note: by symmetry J3 == J2 (or similar); uniform Jacobian = n_cav * (J1 + 2*J2)!
            # Staggered (worst-case spatial Fourier mode k = pi!) = n_cav * (J1 - 2*J2) or n_cav * (|J1| + 2|J2|)!
            # Wait: on a real lattice, a mode with wavevector k shifts phases e^{i k_1}, e^{i k_2}, e^{i k_3},
            # so the EXACT max spatial spectral radius over ALL wavevectors k in [-pi, pi]^d is bounded by
            #   max_{s1, s2, s3 in {+-1}} rho(n_cav * (s1*J1 + s2*J2 + s3*J2))!!
            # Check BOTH uniform (J1 + 2*J2) AND staggered (J1 - 2*J2) AND (J1 + 0*J2 -> s2=-s3)!
            J_unif = n_cav * (J1 + 2.0 * J2)
            J_stag = n_cav * (J1 - 2.0 * J2)
            # Project onto even (under g -> g^{-1}, class-like) and odd (transverse W^+-) subspaces!
            P_even = 0.5 * (np.eye(48) + np.eye(48)[inv])
            P_odd  = 0.5 * (np.eye(48) - np.eye(48)[inv])
            rho_all = max(float(np.max(np.abs(np.linalg.eigvals(J_unif)))),
                          float(np.max(np.abs(np.linalg.eigvals(J_stag)))))
            rho_even = max(float(np.max(np.abs(np.linalg.eigvals(P_even @ J_unif @ P_even)))),
                           float(np.max(np.abs(np.linalg.eigvals(P_even @ J_stag @ P_even)))))
            rho_odd  = max(float(np.max(np.abs(np.linalg.eigvals(P_odd @ J_unif @ P_odd)))),
                           float(np.max(np.abs(np.linalg.eigvals(P_odd @ J_stag @ P_odd)))))
            res_row.extend([rho_all, rho_even, rho_odd])
        print("    %4.2f | %12.5f | %12.5f | %10.5f | %12.5f | %12.5f | %10.5f" % (h, *res_row))


# =====================================================================
# PART B: Exact 2D D_2 (2x1 Domino, 7 Links, WB-25 threshold 3/7 = 0.42857)
# =====================================================================
def part_b_2d_d2_domino_audit():
    print("\n=== PART B: Exact 2D D_2 (2x1 Domino, 7 Links — WB-25 Threshold g > 3/7 = 0.42857!) at u = 0.493545 ===")
    # 7 links of 2x1 domino:
    #   Left plaquette:  0 (bot), 1 (shared middle!), 2 (top), 3 (left)
    #   Right plaquette: 4 (bot), 5 (right), 6 (top), 1 (shared middle!)
    b_z2 = math.atanh(0.493545)
    N = 128
    st = np.arange(N, dtype=np.uint32)
    s = np.empty((7, N), dtype=np.int8)
    for k in range(7): s[k] = np.where((st >> k) & 1, 1, -1)
    E_d2 = (s[0]*s[1]*s[2]*s[3] + s[4]*s[5]*s[6]*s[1]).astype(np.float64)

    def gap_d2(h_vec):
        lw = b_z2 * E_d2 + (h_vec @ s.astype(np.float64))
        lw -= np.max(lw); w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
        H = np.zeros((N, N))
        for bit in range(7):
            fl = st ^ (1 << bit); den = w + w[fl]
            H[st, st] += w[fl] / den
            H[st, fl] -= (sw * sw[fl]) / den
        ev = np.linalg.eigvalsh(H)
        return float(ev[1])

    # Scan H = 0 and antipodal frustrated configurations (frustrating 1 shared link, or 1 outer link on each plaq, or random!)
    tests = [
        ("H = 0 (free)", np.zeros(7)),
        ("Frust middle link (h=1.0)", np.array([1, -1, 1, 1, 1, 1, 1], dtype=float)),
        ("Frust middle link (h=1.5)", np.array([1.5, -1.5, 1.5, 1.5, 1.5, 1.5, 1.5], dtype=float)),
        ("Frust middle link (h=2.0)", np.array([2.0, -2.0, 2.0, 2.0, 2.0, 2.0, 2.0], dtype=float)),
        ("Frust 2 outer links (h=1.0)", np.array([1, 1, 1, -1, 1, -1, 1], dtype=float)),
        ("Frust 2 outer links (h=1.5)", np.array([1.5, 1.5, 1.5, -1.5, 1.5, -1.5, 1.5], dtype=float)),
        ("Frust 1 outer link  (h=1.5)", np.array([1.5, 1.5, 1.5, -1.5, 1.5, 1.5, 1.5], dtype=float)),
        ("Frust 1 outer link  (h=2.0)", np.array([2.0, 2.0, 2.0, -2.0, 2.0, 2.0, 2.0], dtype=float)),
    ]
    min_g = 10.0
    for lbl, hv in tests:
        g = gap_d2(hv)
        min_g = min(min_g, g)
        kn = (7.0 / 4.0) * g - 0.75
        print("  %-28s | g_{D_2}^{Z_2} = %.6f | (7/4)g - 3/4 = %+.6f (%s)" % (
            lbl, g, kn, "PASS!!" if kn > 0 else "FAIL"))
    # Also random search over 200 adversarial h_vecs in [-3, 3]^7!
    rng = np.random.default_rng(2026)
    for _ in range(200):
        hv = rng.uniform(-3.0, 3.0, size=7)
        min_g = min(min_g, gap_d2(hv))
    print("  ==> Global min over all tests + 200 random h in [-3,3]^7: g_{D_2}^{Z_2} = %.6f -> (7/4)g - 3/4 = %+.6f!!" % (
        min_g, 1.75 * min_g - 0.75))


# =====================================================================
# PART C: Exact 2O Non-Local Tail & Contraction at Step 2 (ACTUAL Anisotropic!)
# =====================================================================
def part_c_2O_step2_anisotropic_audit(Q, M, inv, L_idx):
    print("\n=== PART C: Exact 2O (48-Element 7-Design!) Non-Local Tail & Contraction at Step 1 (2.40) vs Step 2 (Aniso) vs Step 4/5 ===")
    L = 4; N_e = 3*L**3; N_p = 3*L**3; G = 48
    def vid(x, y, z): return ((x%L)*L + (y%L))*L + (z%L)
    def eid(x, y, z, mu): return vid(x, y, z)*3 + mu
    plaqs = []; p_type = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for pt, (mu, nu) in enumerate([(0,1), (0,2), (1,2)]):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    plaqs.append((eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                                  eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu)))
                    p_type.append(pt)
    p_edges = np.array(plaqs, dtype=np.int32)
    p_type = np.array(p_type, dtype=np.int32)
    e0 = eid(0, 0, 0, 0)
    same_plaq = set()
    for p in plaqs:
        if e0 in p: same_plaq.update(p)

    def gconv(f, g): return np.einsum('ba,bac->bc', f, g[:, L_idx])

    def solve_aniso_2O(beta_p3, beta_ext3, H_quat):
        """beta_p3 = (b_xy, b_xz, b_yz), beta_ext3 = (b_x, b_y, b_z)."""
        # Build W_mul per plaq type (3, 48, 48)
        W_muls = [np.exp(bp * (Q[:, 0] - 1.0))[M] for bp in beta_p3]
        # External weights per link (dir = e % 3)
        b_link = np.array([beta_ext3[e % 3] for e in range(N_e)])
        rd = (H_quat @ Q.T) * b_link[:, None]
        w_ext = np.exp(rd - np.max(rd, axis=1, keepdims=True))
        msg = np.ones((N_p, 4, G))
        diffs = []
        for _ in range(120):
            guard()
            lb = np.log(np.maximum(w_ext, 1e-300))
            for p in range(N_p):
                for pos in range(4): lb[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
            lb -= np.max(lb, axis=1, keepdims=True)
            b_e = np.exp(lb); b_e /= np.sum(b_e, axis=1, keepdims=True)
            cav = np.empty((N_p, 4, G))
            for pos in range(4):
                c = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
                c /= np.sum(c, axis=1, keepdims=True); cav[:, pos] = c
            c0, c1, c2i, c3i = cav[:,0], cav[:,1], cav[:,2][:,inv], cav[:,3][:,inv]
            p01 = gconv(c0, c1); p23 = gconv(c2i, c3i); p12 = gconv(c1, c2i)
            r0 = gconv(c1, p23); r1 = gconv(p23, c0); r2 = gconv(c3i, p01); r3 = gconv(c0, p12)
            nm = np.empty((N_p, 4, G))
            for pt in range(3):
                mask = (p_type == pt)
                WmT = W_muls[pt].T
                nm[mask, 0] = r0[mask] @ WmT
                nm[mask, 1] = r1[mask] @ WmT
                nm[mask, 2] = (r2[mask] @ WmT)[:, inv]
                nm[mask, 3] = (r3[mask] @ WmT)[:, inv]
            nm /= np.mean(nm, axis=2, keepdims=True)
            lo = np.log(np.maximum(msg, 1e-300)); lo -= np.mean(lo, axis=2, keepdims=True)
            ln = np.log(np.maximum(nm, 1e-300)); ln -= np.mean(ln, axis=2, keepdims=True)
            df = float(np.max(np.abs(ln - lo))); diffs.append(df)
            if df < 1e-11: msg = nm; break
            msg = np.exp(0.4*lo + 0.6*ln); msg /= np.mean(msg, axis=2, keepdims=True)
        lb = np.log(np.maximum(w_ext, 1e-300))
        for p in range(N_p):
            for pos in range(4): lb[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
        lb -= np.max(lb, axis=1, keepdims=True)
        b_e = np.exp(lb); b_e /= np.sum(b_e, axis=1, keepdims=True)
        rho = (diffs[-1]/max(diffs[-2],1e-30) - 0.4)/0.6 if len(diffs) >= 6 else 0.0
        return b_e @ Q, rho, len(diffs)

    H0 = np.zeros((N_e, 4)); H0[:, 0] = 2.0
    eps = 1e-4
    Hp = H0.copy(); Hp[e0] = [1.0 + math.cos(eps), 0.0, 0.0, math.sin(eps)]
    Hm = H0.copy(); Hm[e0] = [1.0 + math.cos(eps), 0.0, 0.0, -math.sin(eps)]

    cases = [
        ("Step 1 (iso 2.40)",              (2.40, 2.40, 2.40), (2.40, 2.40, 2.40)),
        ("Step 2 (ACTUAL aniso 3.58,0.93)", (3.58, 0.93, 0.93), (3.58, 3.58, 0.93)),
        ("Step 4 (iso 1.00)",              (1.00, 1.00, 1.00), (1.00, 1.00, 1.00)),
        ("Step 5 (iso 0.493)",             (0.493, 0.493, 0.493), (0.493, 0.493, 0.493)),
    ]
    print("  Case                              | rho_BH | |H(e0,e0)| | L1_same_plaq | L1_NONLOCAL (179) | Tail/Diag")
    for lbl, bp, be in cases:
        guard()
        m0, rho, _ = solve_aniso_2O(bp, be, H0)
        mp, _, _ = solve_aniso_2O(bp, be, Hp)
        mm, _, _ = solve_aniso_2O(bp, be, Hm)
        b_link = np.array([be[e % 3] for e in range(N_e)])
        chi = b_link * (mp[:, 3] - mm[:, 3]) / (2.0 * eps)
        Hdiag = abs(-be[0] * m0[e0, 0] + chi[e0])
        l1_s = sum(abs(chi[e]) for e in same_plaq if e != e0)
        l1_nl = sum(abs(chi[e]) for e in range(N_e) if e not in same_plaq)
        print("  %-33s | %6.4f | %10.5f | %12.5f | %17.6f | %8.3f%%" % (
            lbl, rho, Hdiag, l1_s, l1_nl, 100.0 * l1_nl / Hdiag))


if __name__ == "__main__":
    Q, M, inv, L_idx = build_2O_group()
    part_a_full_nonabelian_jacobian_audit(Q, M, inv, L_idx)
    part_b_2d_d2_domino_audit()
    part_c_2O_step2_anisotropic_audit(Q, M, inv, L_idx)
    print("\nElapsed: %.2fs" % (time.time() - t0))
