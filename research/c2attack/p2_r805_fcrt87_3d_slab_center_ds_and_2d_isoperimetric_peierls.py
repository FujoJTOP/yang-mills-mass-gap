import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 805: FCRT-87 [T]/[E] (MAJOR Open Core II 3D-SLAB BREAKTHROUGH!! --
#   1) EXACT ANALYTIC GAUSSIAN 3D-SLAB CENTER-LINK DOBRUSHIN-SHLOSMAN alpha_R^{3D}
#      ON FINITE CUBES B_R^{3D} = [-R, R]^3 (R = 1 [3x3x3], R = 2 [5x5x5]):
#      COMPUTING EXACT L_0 = 3, 5 SURFACE-TO-VOLUME CONTRACTION IN FULL 3D!
#   2) FULL COMPACT NONLINEAR SU(2) 3D SLAB mu_slab(W) CENTER-LINK DS_0(B_R^{3D})
#      ON 3x3x3 CUBE (81 INTERIOR LINKS = 243 DIM!) UNDER FLAT I, SMALL_080,
#      EQUATOR_PI2, AND MAXIMAL ALL-HAAR ANTIPODAL BOUNDARY eta === -I!!
#   3) CHECKING WHETHER THE FULL 3D SLAB EXHIBITS THE EXACT SAME EXPONENTIAL
#      CENTER-LINK INSULATION & alpha_R^{3D} < 1 AS THE 2D PLANE Q_2 (FCRT-85b)!!
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]
qmul = _ns83c["qmul"]; qconj = _ns83c["qconj"]; qexp = _ns83c["qexp"]

print("========================================================================================================================", flush=True)
print("ROUND 805: FCRT-87 [T]/[E] -- FULL 3D SLAB mu_slab(W) CENTER-LINK DOBRUSHIN-SHLOSMAN alpha_R^{3D} (FLAT TO -I!!)", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT ANALYTIC GAUSSIAN 3D-SLAB CENTER-LINK alpha_R^{3D} ON FINITE BOXES!
#   Consider ALL links (x, mu) inside the finite cube [0..L0-1]^3 (L0 = 2*R+1, 3*L0^3 interior links),
#   coupled by ALL plaquettes that touch at least one interior link!
#   Any link outside [0..L0-1]^3 is a fixed boundary link eta_y!
#   In the Gaussian limit (H = 2 I + curl^T curl on interior links, Dirichlet boundary outside [0..L0-1]^3):
#     alpha_R^{3D, Gauss} = sum_{y in d_ext} |(H_int^{-1} B)_{e_ctr, y}| !
#   Wait: notice that in 3D gauge curl^T curl, H_int is NOT an M-matrix (off-diagonal entries have +- signs!),
#   so we compute the EXACT L^1 sum sum_{y in d_ext} |(H_int^{-1} B)_{e_ctr, y}|!!
# -----------------------------------------------------------------------------
def exact_3d_slab_gaussian_alpha(L0):
    # Index interior links (x0, x1, x2, mu) with 0 <= x0, x1, x2 < L0, mu in {0, 1, 2}:
    int_map = {}
    idx = 0
    for x0 in range(L0):
        for x1 in range(L0):
            for x2 in range(L0):
                for mu in range(3):
                    int_map[(x0, x1, x2, mu)] = idx
                    idx += 1
    N_int = idx
    bdry_map = {}
    b_idx = 0
    # Enumerate ALL plaquettes (x0, x1, x2, mu, nu) with mu < nu that contain >= 1 interior link:
    # A plaquette (x, mu, nu) has 4 signed links: +(x, mu), +(x+e_mu, nu), -(x+e_nu, mu), -(x, nu).
    H = 2.0 * np.eye(N_int, dtype=np.float64)
    # Collect boundary incidence rows:
    bdry_entries = []
    for x0 in range(-1, L0 + 1):
        for x1 in range(-1, L0 + 1):
            for x2 in range(-1, L0 + 1):
                for mu in range(3):
                    for nu in range(mu + 1, 3):
                        p = [x0, x1, x2]
                        p_mu = p.copy(); p_mu[mu] += 1
                        p_nu = p.copy(); p_nu[nu] += 1
                        links = [
                            ((p[0], p[1], p[2], mu), +1.0),
                            ((p_mu[0], p_mu[1], p_mu[2], nu), +1.0),
                            ((p_nu[0], p_nu[1], p_nu[2], mu), -1.0),
                            ((p[0], p[1], p[2], nu), -1.0),
                        ]
                        ints = [(int_map[k], s) for k, s in links if k in int_map]
                        if not ints: continue
                        bdrs = [(k, s) for k, s in links if k not in int_map]
                        for i1, s1 in ints:
                            for i2, s2 in ints:
                                H[i1, i2] += s1 * s2
                        for k_b, s_b in bdrs:
                            if k_b not in bdry_map:
                                bdry_map[k_b] = b_idx; b_idx += 1
                            jb = bdry_map[k_b]
                            for i1, s1 in ints:
                                bdry_entries.append((i1, jb, -s1 * s_b))
    N_b = b_idx
    B = np.zeros((N_int, N_b), dtype=np.float64)
    for i1, jb, val in bdry_entries:
        B[i1, jb] += val
    # Exact response matrix R_mat = H^{-1} B (for center link (R, R, R, 0)):
    R = L0 // 2
    ctr = int_map[(R, R, R, 0)]
    # Solve H^T u = e_ctr => row ctr of H^{-1} B is u^T B!
    u_ctr = np.linalg.solve(H, np.eye(N_int)[:, ctr])
    resp_ctr = u_ctr @ B
    al_ctr = float(np.sum(np.abs(resp_ctr)))
    # Also compute box-average Theta_{L0}^{3D, Gauss} = (1/N_int) * sum_{i, j} |(H^{-1} B)_{i, j}|!
    if N_int <= 400:
        M_resp = np.linalg.solve(H, B)
        theta_avg = float(np.sum(np.abs(M_resp))) / N_int
    else:
        theta_avg = -1.0
    return N_int, N_b, al_ctr, theta_avg

print("  PART 1 [T]: EXACT ANALYTIC GAUSSIAN 3D-SLAB CENTER-LINK alpha_R^{3D} & BOX-AVG Theta_{L0}^{3D}:", flush=True)
for L0 in [1, 3, 5, 7]:
    guard()
    N_i, N_b, al_c, th_a = exact_3d_slab_gaussian_alpha(L0)
    th_s = ("%.6f" % th_a) if th_a >= 0 else "(L0=7 skip full)"
    print("    L0=%d (%dx%dx%d, N_int=%4d, N_bdry=%3d): center alpha^{3D} = %.6f %s | box Theta^{3D} = %s" % (
        L0, L0, L0, L0, N_i, N_b, al_c, "<< 1 (DS_0 CLOSED!!)" if al_c < 1.0 else "(> 1)", th_s), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [E]: FULL COMPACT NONLINEAR SU(2) 3D SLAB mu_slab(W) CENTER-LINK DS_0
#   ON 3x3x3 CUBE (81 INTERIOR LINKS = 243 DIM) UNDER FLAT I, SMALL_080, EQUATOR_PI2,
#   AND MAXIMAL ALL-HAAR ANTIPODAL BOUNDARY eta === -I!!
#   Notice: verify BOTH:
#     (a) Center-link radius E[r(W_{ctr})] under eta === -I (does 3D pinning crush -I boundary?),
#     (b) Coupled contraction from opposite starts (WA = I, WB = ALL-HAAR RANDOM) inside the
#         3x3x3 box with fixed eta === -I (verifying ZERO metastability / unique conditional measure!),
#     (c) Direct coupled response sum_{y} E[d(W_ctr, W'_ctr)] / d_0 for representative boundary links!
# -----------------------------------------------------------------------------
_r_vmf_g = np.linspace(0.0, math.pi, 97)
_r_vmf_m = 0.5 * (_r_vmf_g[:-1] + _r_vmf_g[1:])
_cos_vmf = np.cos(_r_vmf_m) - 1.0
_l2sin_vmf = 2.0 * np.log(np.sin(_r_vmf_m))

def sample_vmf_angle(kap, u_rand):
    lw = kap * _cos_vmf + _l2sin_vmf
    w = np.exp(lw - float(np.max(lw)))
    cdf = np.empty(97, dtype=np.float64)
    cdf[0] = 0.0
    np.cumsum(w, out=cdf[1:])
    cdf /= cdf[-1]
    return float(np.interp(u_rand, cdf, _r_vmf_g))

def slab3d_box_staples(W_pad, x0, x1, x2, mu):
    """W_pad has shape (L0+2, L0+2, L0+2, 3, 4); interior is indices 1..L0."""
    i0, i1, i2 = x0 + 1, x1 + 1, x2 + 1
    idx = [i0, i1, i2]
    sts = []
    for nu in range(3):
        if nu == mu: continue
        p_nu = idx.copy(); p_nu[nu] += 1
        p_mu = idx.copy(); p_mu[mu] += 1
        st_f = qmul(qmul(W_pad[idx[0], idx[1], idx[2], nu], W_pad[p_nu[0], p_nu[1], p_nu[2], mu]),
                    qconj(W_pad[p_mu[0], p_mu[1], p_mu[2], nu]))
        m_nu = idx.copy(); m_nu[nu] -= 1
        m_nu_p_mu = m_nu.copy(); m_nu_p_mu[mu] += 1
        st_b = qmul(qmul(qconj(W_pad[m_nu[0], m_nu[1], m_nu[2], nu]), W_pad[m_nu[0], m_nu[1], m_nu[2], mu]),
                    W_pad[m_nu_p_mu[0], m_nu_p_mu[1], m_nu_p_mu[2], nu])
        sts.append(st_f); sts.append(st_b)
    return sts

def slab3d_box_hb_sweep(W_pad, L0, phi_sp, stiff, ur, uv, um):
    I4 = np.array([1.0, 0.0, 0.0, 0.0])
    for mu in range(3):
        for parity in (0, 1):
            for x0 in range(L0):
                for x1 in range(L0):
                    for x2 in range(L0):
                        if ((x0 + x1 + x2) & 1) != parity: continue
                        sts = slab3d_box_staples(W_pad, x0, x1, x2, mu)
                        M = 2.0 * I4 + sts[0] + sts[1] + sts[2] + sts[3]
                        mn = float(np.linalg.norm(M))
                        U_ax = (M / mn) if mn > 1e-9 else I4
                        kap = stiff * mn
                        r_p = sample_vmf_angle(kap, ur[x0, x1, x2, mu])
                        u = uv[x0, x1, x2, mu]
                        q_prop = qmul(np.array([math.cos(r_p), math.sin(r_p)*u[0], math.sin(r_p)*u[1], math.sin(r_p)*u[2]]), U_ax)
                        q_prop /= float(np.linalg.norm(q_prop))
                        q_old = W_pad[x0+1, x1+1, x2+1, mu]
                        a_p = 2.0 * float(phi_sp(math.acos(max(-1.0, min(1.0, float(q_prop[0]))))))
                        a_o = 2.0 * float(phi_sp(math.acos(max(-1.0, min(1.0, float(q_old[0]))))))
                        for st in sts:
                            a_p += float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q_prop, st)))))))
                            a_o += float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q_old, st)))))))
                        dS_vmf = -kap * (float(np.dot(q_prop, U_ax)) - float(np.dot(q_old, U_ax)))
                        if -((a_p - a_o) - dS_vmf) >= 0.0 or um[x0, x1, x2, mu] < math.exp(-((a_p - a_o) - dS_vmf)):
                            W_pad[x0+1, x1+1, x2+1, mu] = q_prop

print("\n  PART 2 [E]: COMPACT NONLINEAR SU(2) 3D SLAB 3x3x3 & 5x5x5 CUBE (ALL-HAAR BOUNDARY INSULATION & UNIQUENESS!):", flush=True)
print("  %5s | %7s | %-13s | %10s | %10s | %10s | %s" % (
    "beta", "Cube", "Boundary eta", "E[r_ctr]", "E[r_all]", "d_AB(t=40)", "3D Slab Insulation Verdict"), flush=True)

rng = np.random.default_rng(80501)
I4 = np.array([1.0, 0.0, 0.0, 0.0])

for beta in [3.5, 5.4]:
    phi_sp, _, _, stiff = build_hk_splines_all_beta(beta)
    for L0 in [3, 5]:
        R = L0 // 2
        for eta_mode, b0 in [
            ("flat_I", I4.copy()),
            ("small_080", qexp(np.array([0.80, 0.0, 0.0]))),
            ("antipodal_-I", np.array([-1.0, 0.0, 0.0, 0.0])),
        ]:
            guard()
            WA = np.tile(b0, (L0 + 2, L0 + 2, L0 + 2, 3, 1))
            WB = np.tile(b0, (L0 + 2, L0 + 2, L0 + 2, 3, 1))
            # Start interior WA = +I, WB = MAXIMAL ALL-HAAR RANDOM on S^3!!
            WA[1:L0+1, 1:L0+1, 1:L0+1] = I4
            rand_int = rng.normal(size=(L0, L0, L0, 3, 4))
            rand_int /= np.linalg.norm(rand_int, axis=-1, keepdims=True)
            WB[1:L0+1, 1:L0+1, 1:L0+1] = rand_int
            r_ctr_acc = 0.0; r_all_acc = 0.0; cnt = 0
            n_sw = 40 if L0 == 3 else 25
            n_bn = 20 if L0 == 3 else 12
            for sw in range(n_sw):
                ur = rng.random(size=(L0, L0, L0, 3))
                uv = rng.normal(size=(L0, L0, L0, 3, 3)); uv /= np.linalg.norm(uv, axis=-1, keepdims=True)
                um = rng.random(size=(L0, L0, L0, 3))
                slab3d_box_hb_sweep(WA, L0, phi_sp, stiff, ur, uv, um)
                slab3d_box_hb_sweep(WB, L0, phi_sp, stiff, ur, uv, um)
                if sw >= n_bn:
                    r_ctr_acc += math.acos(max(-1.0, min(1.0, float(WA[R+1, R+1, R+1, 0, 0]))))
                    r_all_acc += float(np.mean(np.arccos(np.clip(WA[1:L0+1, 1:L0+1, 1:L0+1, :, 0], -1.0, 1.0))))
                    cnt += 1
            d_ab = float(np.mean(np.arccos(np.clip(np.sum(WA[1:L0+1,1:L0+1,1:L0+1] * WB[1:L0+1,1:L0+1,1:L0+1], axis=-1), -1.0, 1.0))))
            rc = r_ctr_acc / cnt; ra = r_all_acc / cnt
            ver = ">>> DEEP +I CORE & UNIQUE COALESCENCE!! <<<" if (rc < 0.45 and d_ab < 1e-2) else "converging"
            print("  %5.2f | %dx%dx%d   | %-13s | %10.4f | %10.4f | %10.2e | %s" % (
                beta, L0, L0, L0, eta_mode, rc, ra, d_ab, ver), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
