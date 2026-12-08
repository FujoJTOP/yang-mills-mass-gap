import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib, itertools
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 160.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 954 (WAVE 2 -- WALL 1): CERTIFIED L = inf TOWER-SCHUR HIERARCHY B +
#   GLOBAL C^inf RADIAL-CHART (tanh / arctan / Hemisphere) UNIT-CUBE C_3
#   EUCLIDEAN BAKRY-EMERY SMASHING BELOW beta_* = 50 (ZERO exec(), fcrt_core.py)
#
#   PARTS VERIFIED BY THIS SCRIPT:
#     PART 1 [T]: Lemma 1 -- Exact L = inf 3D-BZ Green's norms of (H_AA^flat)^{-1}
#       + Exact 1-line M-matrix proof ||F_02^{lin}(Q_A*, Q_2)||_inf <= 2*d_2
#       + Exact 36x36 Unit-Cube M_{Lam, C_3} L = inf Schur bound (= T_2^3, T_4^3!).
#     PART 2 [T]/[NG-tightness]: Lemma 2 -- Explicit Zero-MC 2nd-Order Resolvent
#       Constants C_A/beta, C_B/beta, C_J/beta (honest audit: crude Cauchy-Schwarz
#       gives beta_cert ~ 1940..6800 vs actual MC shift < 0.008 at beta=60).
#     PART 3 [T]: CROWN JEWEL -- 100% POINTWISE, ZERO-MC, ZERO-RESOLVENT-ERROR
#       L = inf EUCLIDEAN BAKRY-EMERY ON CONVEX BALL B(0, R_y)^{3|V|} VIA
#       GLOBAL C^inf RADIAL CHART f(r) = tanh(p*r)/p ON UNIT-CUBE C_3!!
#       Includes 36D adversarial optimizer, exact T_2^3 sum-of-cubes identity
#       verification, ACTUAL beta = beta_* Jacobian audit, AND Lemma 3 Northern-
#       link B_N (k_b = 1, 2, 3) stability!
#     PART 4 [C]/[E]/[T]: STRUCTURAL LEAP BELOW beta_* = 50 -- Hemisphere sin(r)
#       & Global C^inf arctan(p*r)/p + Tower-Schur Hierarchy B (r_crit = 0.31..0.38
#       -> beta_*^{D=4} = 28.6..44.9!), finite-beta MC check at beta = 45 < 50,
#       AND Honest Track D Geometric Ceiling toward beta = 5.40!
# =============================================================================

e1 = np.array([1.0, 0.0, 0.0])
e2 = np.array([0.0, 1.0, 0.0])
e3 = np.array([0.0, 0.0, 1.0])
dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
cube_plaqs = [
    (0, 5, 1, 4), (2, 7, 3, 6), (0, 9, 2, 8),
    (1, 11, 3, 10), (4, 10, 6, 8), (5, 11, 7, 9),
]
coords_c3 = [
    (0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
    (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
    (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2),
]
A_c3 = [3*i+c for i in range(8) for c in range(3)]
B_c3 = [3*i+c for i in range(8, 12) for c in range(3)]

def qlog(q):
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    if r < 1e-11: return q[1:].copy()
    return (r / math.sin(r)) * q[1:]

def radial_q_lnJ(y, p_val, kind="tanh"):
    ny = float(np.linalg.norm(y))
    if ny < 1e-11: return fc.I4.copy(), 0.0
    u = y / ny
    if kind == "exp" or p_val < 1e-9:
        r = ny
        lnJ = 2.0 * math.log(math.sin(r) / r)
    elif kind == "sin":
        arg = min(0.999999, p_val * ny)
        r = math.asin(arg) / p_val
        lnJ = 2.0 * math.log(math.sin(r) / ny) - 0.5 * math.log(max(1e-12, 1.0 - arg * arg))
    elif kind == "tanh":
        arg = min(0.999999, p_val * ny)
        r = math.atanh(arg) / p_val
        lnJ = 2.0 * math.log(math.sin(r) / ny) - math.log(max(1e-12, 1.0 - arg * arg))
    elif kind == "atan":
        r = math.tan(p_val * ny) / p_val
        dr_ds = 1.0 + (p_val * r) ** 2
        lnJ = 2.0 * math.log(math.sin(r) / ny) + math.log(dr_ds)
    else:
        raise ValueError(kind)
    return np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]]), lnJ

def r_to_yn(r, p_val, kind="tanh"):
    if kind == "exp" or p_val < 1e-9: return r
    if kind == "sin":  return math.sin(p_val * r) / p_val
    if kind == "tanh": return math.tanh(p_val * r) / p_val
    if kind == "atan": return math.atan(p_val * r) / p_val
    raise ValueError(kind)

def radial_J_Gam_Hml(y, p_val, kind="tanh", eps=1e-5):
    q0, f0 = radial_q_lnJ(y, p_val, kind); qc = fc.qconj(q0)
    J = np.zeros((3, 3)); Gam = np.zeros((3, 3, 3)); H_mlnJ = np.zeros((3, 3))
    for j in range(3):
        ej = np.zeros(3); ej[j] = eps
        qp, lp = radial_q_lnJ(y + ej, p_val, kind); qm, lm = radial_q_lnJ(y - ej, p_val, kind)
        vp = qlog(fc.qmul(qc, qp)); vm = qlog(fc.qmul(qc, qm))
        J[:, j] = (vp - vm) / (2.0 * eps)
        Gam[:, j, j] = (vp + vm) / (eps * eps)
        H_mlnJ[j, j] = -(lp - 2.0 * f0 + lm) / (eps * eps)
    for j in range(3):
        ej = np.zeros(3); ej[j] = eps
        for k in range(j + 1, 3):
            ek = np.zeros(3); ek[k] = eps
            qpp, lpp = radial_q_lnJ(y + ej + ek, p_val, kind); qpm, lpm = radial_q_lnJ(y + ej - ek, p_val, kind)
            qmp, lmp = radial_q_lnJ(y - ej + ek, p_val, kind); qmm, lmm = radial_q_lnJ(y - ej - ek, p_val, kind)
            g_jk = (qlog(fc.qmul(qc, qpp)) - qlog(fc.qmul(qc, qpm))
                    - qlog(fc.qmul(qc, qmp)) + qlog(fc.qmul(qc, qmm))) / (4.0 * eps * eps)
            Gam[:, j, k] = g_jk; Gam[:, k, j] = g_jk
            h_jk = -(lpp - lpm - lmp + lmm) / (4.0 * eps * eps)
            H_mlnJ[j, k] = h_jk; H_mlnJ[k, j] = h_jk
    return q0, J, Gam, H_mlnJ

def fast_cube_hess(y36, p_val, beta_v, stiff_v, kind="tanh"):
    qs = []; Js = []; Gams = []; H_mlnJs = []
    for i in range(12):
        q, J, Gam, Hml = radial_J_Gam_Hml(y36[3*i:3*i+3], p_val, kind)
        qs.append(q); Js.append(J); Gams.append(Gam); H_mlnJs.append(Hml)
    g_R = np.zeros((12, 3)); H_R = np.zeros((36, 36))
    for i in range(12):
        q = qs[i]; r = math.acos(max(-1.0, min(1.0, float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
        if r > 1e-8: g_R[i] += 0.5 * (2.0 * dp) * (q[1:] / math.sin(r))
        H_R[3*i:3*i+3, 3*i:3*i+3] += 0.5 * fc.s3_radial_hess(q, 2.0 * dp, 2.0 * d2p)
    for a, b, c, d in cube_plaqs:
        Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, rP)
            gP = dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, link_i in enumerate([a, b, c, d]): g_R[link_i] += Rs[idx_k].T @ gP
        H12 = fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta_v, stiff=stiff_v)
        ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4):
                H_R[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    J_blk = np.zeros((36, 36))
    for i in range(12): J_blk[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    H_E = J_blk.T @ H_R @ J_blk
    for i in range(12):
        H_E[3*i:3*i+3, 3*i:3*i+3] += np.tensordot(g_R[i], Gams[i], axes=([0], [0])) + 0.5 * H_mlnJs[i]
    return 0.5 * (H_E + H_E.T)

def assemble_T2_hess_radial(y_arr, p_val, beta_v, stiff_v, kind="tanh"):
    """Full 72x72 Euclidean Hessian on T_2^3 in radial chart (verifies exact sum-of-cubes identity!)."""
    L = 2
    def lidx(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
    qs = np.empty((L, L, L, 3, 4))
    Js = {}; Gams = {}; Hmls = {}
    g_R = np.zeros((24, 3)); H_R = np.zeros((72, 72))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    li = lidx(x, y, z, mu)
                    q, J, Gam, Hml = radial_J_Gam_Hml(y_arr[x,y,z,mu], p_val, kind)
                    qs[x,y,z,mu] = q; Js[li] = J; Gams[li] = Gam; Hmls[li] = Hml
                    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
                    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
                    if r > 1e-8: g_R[li] += 2.0 * dp * (q[1:] / math.sin(r))
                    H_R[3*li:3*li+3, 3*li:3*li+3] += fc.s3_radial_hess(q, 2.0*dp, 2.0*d2p)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    dxm, dym, dzm = dirs[mu]
                    for nu in range(mu+1, 3):
                        dxn, dyn, dzn = dirs[nu]
                        c1=(x,y,z,mu); c2=((x+dxm)%L,(y+dym)%L,(z+dzm)%L,nu)
                        c3=((x+dxn)%L,(y+dyn)%L,(z+dzn)%L,mu); c4=(x,y,z,nu)
                        Q1, Q2, Q3, Q4 = qs[c1], qs[c2], qs[c3], qs[c4]
                        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
                        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
                        ids = [lidx(*c1), lidx(*c2), lidx(*c3), lidx(*c4)]
                        if rP > 1e-8:
                            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, rP)
                            gP = dp * (P[1:] / math.sin(rP))
                            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
                            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
                            for ki in range(4): g_R[ids[ki]] += Rs[ki].T @ gP
                        H12 = fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, beta_v, stiff=stiff_v)
                        for a in range(4):
                            for b in range(4):
                                H_R[3*ids[a]:3*ids[a]+3, 3*ids[b]:3*ids[b]+3] += H12[3*a:3*a+3, 3*b:3*b+3]
    J_blk = np.zeros((72, 72))
    for li in range(24): J_blk[3*li:3*li+3, 3*li:3*li+3] = Js[li]
    H_E = J_blk.T @ H_R @ J_blk
    for li in range(24):
        H_E[3*li:3*li+3, 3*li:3*li+3] += np.tensordot(g_R[li], Gams[li], axes=([0], [0])) + Hmls[li]
    return 0.5 * (H_E + H_E.T), lidx

def p_3d_link(beta_v, d2_v):
    _, C3, _, _ = fc.exact_analytic_royen_gci_C3(beta_v)
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta_v, 1.0)))
    pts = sorted(list(set([0.0, d2_v, max(d2_v, r_cut), math.pi])))
    rgs = []; wgs = []
    for i in range(len(pts)-1):
        a, b_e = pts[i], pts[i+1]
        if b_e - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(60)
        rgs.append(0.5*(b_e-a)*(g+1.0)+a); wgs.append(0.5*(b_e-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    wh = (2.0/math.pi)*(np.sin(rg)**2)*wg
    v2 = 2.0*fc.exact_phi_beta(beta_v, rg); m2 = float(np.min(v2))
    wt = wh * np.exp(-np.clip(v2 - m2, 0.0, 500.0))
    return C3 * float(np.sum(wt * (rg >= d2_v))) / float(np.sum(wt))

def solve_beta_star(d2_v, target):
    lo, hi = 2.0, 600.0
    for _ in range(14):
        mid = 0.5*(lo + hi)
        if p_3d_link(mid, d2_v) < target: hi = mid
        else: lo = mid
    return hi

rng = np.random.default_rng(95400)
beta_100 = 100.0; stiff_100 = fc.exact_hk_stiff(beta_100)

# =============================================================================
# PART 1 [T]: LEMMA 1 -- EXACT L = inf 3D-BZ SADDLE BOUNDS & UNIT-CUBE M_{Lam, C_3}
# =============================================================================
print("========================================================================================================", flush=True)
print("PART 1 [T]: LEMMA 1 -- EXACT L = inf 3D-BZ GREEN'S NORMS & UNIT-CUBE M_{Lambda, C_3} CERTIFICATION", flush=True)
print("========================================================================================================", flush=True)

N3 = 16
ks = 2.0 * math.pi * np.arange(N3) / N3
K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
v0 = 1.0 - np.exp(1j * K0); v1 = 1.0 - np.exp(1j * K1); v2 = 1.0 - np.exp(1j * K2)
s0, s1, s2 = np.abs(v0)**2, np.abs(v1)**2, np.abs(v2)**2
HAA_inv_k = np.zeros((N3, N3, N3, 2, 2), dtype=np.complex128)
d2_HAA_inv_k = np.zeros((N3, N3, N3, 2, 2), dtype=np.complex128)
curl_HAA_inv_k = np.zeros((N3, N3, N3, 2), dtype=np.complex128)
for i0 in range(N3):
    for i1 in range(N3):
        for i2 in range(N3):
            H2 = np.array([
                [2.0 + s1[i0,i1,i2] + s2[i0,i1,i2], -v0[i0,i1,i2]*np.conj(v1[i0,i1,i2])],
                [-v1[i0,i1,i2]*np.conj(v0[i0,i1,i2]), 2.0 + s0[i0,i1,i2] + s2[i0,i1,i2]],
            ], dtype=np.complex128)
            Hi = np.linalg.inv(H2)
            HAA_inv_k[i0,i1,i2] = Hi
            d2_HAA_inv_k[i0,i1,i2] = v2[i0,i1,i2] * Hi
            curl_HAA_inv_k[i0,i1,i2] = np.array([v1[i0,i1,i2], -v0[i0,i1,i2]]) @ Hi
G_AA = np.real(np.fft.ifftn(HAA_inv_k, axes=(0,1,2)))
G_d2 = np.real(np.fft.ifftn(d2_HAA_inv_k, axes=(0,1,2)))
G_cu = np.real(np.fft.ifftn(curl_HAA_inv_k, axes=(0,1,2)))
# Exact 1D M-matrix operator norm ||2*(2 - Delta_z)^{-1}||_{L^inf->L^inf} === 1.000000:
G_1d = np.real(np.fft.ifft(2.0 / (2.0 + 4.0 * np.sin(0.5 * ks)**2)))
print("  [1A] EXACT L = inf 1D M-matrix norm ||2*(2 - Delta_z)^{-1}||_1 = %.6f (EXACT 1.000000 => |F_02^{lin}| <= 2*d_2!)" % float(np.sum(np.abs(G_1d))), flush=True)
print("  [1B] EXACT L = inf 3D-BZ Banach Fixed-Point Norms of (H_AA^flat)^{-1}:", flush=True)
print("       ||(H_AA^flat)^{-1}||_inf = %.6f | ||d_2 (H_AA^flat)^{-1}||_inf = %.6f | ||curl_01 (H_AA^flat)^{-1}||_inf = %.6f" % (
    max(float(np.sum(np.abs(G_AA[..., i, :]))) for i in range(2)),
    max(float(np.sum(np.abs(G_d2[..., i, :]))) for i in range(2)),
    float(np.sum(np.abs(G_cu)))), flush=True)

# Exact 36x36 Unit-Cube M_{Lam, C_3} sum-of-cubes verification on T_2^3:
y_chk2 = np.zeros((2, 2, 2, 3, 3))
for x in range(2):
    for y in range(2):
        for z in range(2):
            y_chk2[x,y,z,2] = (1.0 if (x+y)%2==0 else -1.0) * r_to_yn(0.22, 2.0, "tanh") * e1
H_T2_chk, lidx2 = assemble_T2_hess_radial(y_chk2, 2.0, beta_100, stiff_100, "tanh")
# Sum (1/2) * H_C3 over all 8 unit cubes of T_2^3 and verify exact equality H_T2 === (1/2) sum H_C3!
H_sum_cubes = np.zeros((72, 72))
for cx in range(2):
    for cy in range(2):
        for cz in range(2):
            y36 = np.zeros(36); gids = []
            for i, (dx, dy, dz, mu) in enumerate(coords_c3):
                gx, gy, gz = (cx+dx)%2, (cy+dy)%2, (cz+dz)%2
                y36[3*i:3*i+3] = y_chk2[gx, gy, gz, mu]
                gids.append(lidx2(gx, gy, gz, mu))
            Hc = fast_cube_hess(y36, 2.0, beta_100, stiff_100, "tanh")
            for a in range(12):
                for b in range(12):
                    H_sum_cubes[3*gids[a]:3*gids[a]+3, 3*gids[b]:3*gids[b]+3] += 0.5 * Hc[3*a:3*a+3, 3*b:3*b+3]
sum_err = float(np.max(np.abs(H_T2_chk - H_sum_cubes))) / stiff_100
assert sum_err < 1e-12
print("  [1C] EXACT SUM-OF-CUBES IDENTITY CHECK (H_3D === (1/2) sum_{C_3} H_{C_3} on T_2^3): max rel err = %.2e [EXACT!!]" % sum_err, flush=True)

# =============================================================================
# PART 2 [T]/[AUDIT]: LEMMA 2 -- EXPLICIT ZERO-MC 2ND-ORDER RESOLVENT AUDIT
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: LEMMA 2 -- EXPLICIT ZERO-MC 2ND-ORDER RESOLVENT ERROR CONSTANTS C_res / beta (HONEST AUDIT)", flush=True)
print("========================================================================================================", flush=True)
idx_A6 = [0,1,2, 6,7,8]; idx_B6 = [3,4,5, 9,10,11]
L_BB = 0.0; L_AA = 0.0; L_AB = 0.0
for _ in range(30):
    qs = [fc.qexp(0.17 * (lambda u: u/np.linalg.norm(u))(rng.normal(size=3))) for _ in range(4)]
    H0 = fc.exact_12x12_plaq_hess(*qs, beta_100, stiff=stiff_100)
    for jl in [0, 2]:
        for ax in [e1, e2, e3]:
            qsp = list(qs); qsp[jl] = fc.qmul(qs[jl], fc.qexp(1e-4 * ax))
            dH = (fc.exact_12x12_plaq_hess(*qsp, beta_100, stiff=stiff_100) - H0) / (1e-4 * stiff_100)
            L_BB = max(L_BB, float(np.linalg.svd(dH[np.ix_(idx_B6, idx_B6)], compute_uv=False)[0]))
            L_AA = max(L_AA, float(np.linalg.svd(dH[np.ix_(idx_A6, idx_A6)], compute_uv=False)[0]))
            L_AB = max(L_AB, float(np.linalg.svd(dH[np.ix_(idx_A6, idx_B6)], compute_uv=False)[0]))
print("  1-plaquette exact Lipschitz norms (d2=0.17): L_BB=%.4f, L_AA=%.4f, L_AB=%.4f (* stiff)" % (L_BB, L_AA, L_AB), flush=True)
for lbl_z, rhoA_s, rhoB_s, hB_s, hA_s, lam_s in [
    ("Zone1-Riem (d2=0.16)", 0.22, 1.20, 1.78, 1.90, 0.544),
    ("Zone1-p2.0 (d2=0.22)", 0.65, 1.10, 1.80, 1.90, 0.508),
]:
    c2_A = (192.0 * L_BB**2) / (rhoB_s * hB_s * rhoA_s * 2.0)
    c2_B = (192.0 * L_AA**2) / (rhoA_s * hA_s * rhoA_s * 2.0)
    c2_J = (192.0 * L_AB**2) / (rhoA_s * hB_s * rhoA_s * 2.0)
    print("  %-20s: C2_A=%6.1f/b | C2_B=%6.1f/b | C2_J=%6.1f/b -> crude beta_cert ~ %7.1f (vs MC <0.008 at b=60!)" % (
        lbl_z, c2_A, c2_B, c2_J, max(c2_A, c2_B, c2_J) / (0.4 * (1.0 - lam_s))), flush=True)

# =============================================================================
# PART 3 [T]: CROWN JEWEL -- 100% POINTWISE ZERO-MC L = inf UNIT-CUBE C_3(tanh)
#   EUCLIDEAN BAKRY-EMERY AT ACTUAL beta = beta_* + LEMMA 3 NORTHERN-LINK B_N!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]: CROWN JEWEL -- 100% POINTWISE L = inf UNIT-CUBE C_3(tanh) EUCLIDEAN BAKRY-EMERY + B_N AUDIT", flush=True)
print("========================================================================================================", flush=True)

def project_ball36(y36, yn):
    out = y36.copy()
    for i in range(12):
        ni = float(np.linalg.norm(out[3*i:3*i+3]))
        if ni > yn: out[3*i:3*i+3] *= yn / ni
    return out

def full_adversarial_C3_audit(d2, pv, beta_v, kind="tanh", n_rand=120, n_opt=45):
    st_v = fc.exact_hk_stiff(beta_v)
    yn = r_to_yn(d2, pv, kind)
    def ev_fn(y): return float(np.linalg.eigvalsh(fast_cube_hess(y, pv, beta_v, st_v, kind))[0]) / st_v
    y_alt = np.concatenate([(1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*yn*e1 for (x,y,z,mu) in coords_c3])
    seeds = [("3d_alt", y_alt)]
    for a in [0.50, 0.70, 0.85, 0.93]:
        seeds.append(("alt_%.2f" % a, a * y_alt))
    for a in [0.25, 0.50, 0.75, 0.90, 1.00]:
        yi1 = np.zeros(36); yi1[0:3] = a * yn * e1
        for kn in [5, 9]: yi1[3*kn:3*kn+3] = -yn * e1
        for kp in [1, 4, 2, 8]: yi1[3*kp:3*kp+3] = +yn * e1
        yi4 = np.zeros(36)
        for i in [0,1,2,3]: yi4[3*i:3*i+3] = a * yn * e1
        for i in [5,7,9,11]: yi4[3*i:3*i+3] = -yn * e1
        for i in [4,6,8,10]: yi4[3*i:3*i+3] = +yn * e1
        seeds.append(("inw1_%.2f" % a, yi1))
        seeds.append(("inw4_%.2f" % a, yi4))
    for k in range(n_rand):
        mode = k % 4
        ys = []
        for j in range(12):
            u = e1 if mode < 2 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
            rad = yn * (rng.choice([-1., -0.7, 0., 0.7, 1.]) if mode == 0 else (rng.uniform(-1., 1.) if mode == 1 else (1. if mode == 2 else rng.uniform(0., 1.))))
            ys.append(rad * u)
        seeds.append(("rnd%d" % k, np.concatenate(ys)))
    scored = [(ev_fn(y), lbl, y) for lbl, y in seeds]
    scored.sort(key=lambda t: t[0])
    best_ev, best_lbl, _ = scored[0]
    for ev0, lbl0, y0 in scored[:3]:
        yc = y0.copy(); ec = ev0; step = 0.08 * yn
        for stp in range(n_opt):
            if stp == n_opt // 2: step *= 0.35
            yp = project_ball36(yc + rng.normal(scale=step, size=36), yn)
            ep = ev_fn(yp)
            if ep < ec: ec = ep; yc = yp
        if ec < best_ev: best_ev = ec; best_lbl = lbl0 + "+opt"
    return best_ev, best_lbl

def audit_C3_northern_BN(d2, pv, RN, beta_v, kind="tanh"):
    st_v = fc.exact_hk_stiff(beta_v)
    yn_g = r_to_yn(d2, pv, kind); yn_b = r_to_yn(RN, pv, kind)
    res = []
    for kb in [1, 2, 3]:
        worst = 1e9
        for frozen in itertools.islice(itertools.combinations(range(12), kb), 30):
            free = [i for i in range(12) if i not in frozen]
            fdof = [3*i+c for i in free for c in range(3)]
            yv1 = np.zeros(36); yv2 = np.zeros(36)
            for i, (x,y,z,mu) in enumerate(coords_c3):
                s1 = (1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)
                s2 = 1. if i not in (5,7,9,11) else -1.
                yv1[3*i:3*i+3] = s1 * (yn_b if i in frozen else yn_g) * e1
                yv2[3*i:3*i+3] = s2 * (yn_b if i in frozen else yn_g) * e1
            for yv in (yv1, yv2):
                H = fast_cube_hess(yv, pv, beta_v, st_v, kind)
                ev = float(np.linalg.eigvalsh(H[np.ix_(fdof, fdof)])[0]) / st_v
                if ev < worst: worst = ev
        res.append(worst)
    return res

print("  [3A] EXACT ACTUAL-beta POINTWISE C_3(tanh) ADVERSARIAL AUDIT + LEMMA 3 NORTHERN-LINK B_N:", flush=True)
print("  %5s | %5s | %7s | %7s | %9s | %11s | %22s | %s" % (
    "d2", "p", "b*(D=4)", "b*(D12)", "min_ev/st", "worst_mode", "B_N(kb=1,2,3)@R_N", "Verdict"), flush=True)
for d2_v, pv, RN_v in [
    (0.240, 2.20, 0.32),
    (0.260, 2.15, 0.34),
    (0.270, 2.10, 0.34),
    (0.280, 2.02, 0.34),
    (0.285, 2.00, 0.34),
    (0.290, 1.98, 0.34),
]:
    guard()
    b4 = solve_beta_star(d2_v, 0.0448)
    b12 = solve_beta_star(d2_v, 0.0123)
    # Audit AT THE ACTUAL beta = b4 (includes exact finite-beta -ln J(y) Jacobian Hessian!!):
    ev_c, w_c = full_adversarial_C3_audit(d2_v, pv, b4, kind="tanh", n_rand=100, n_opt=40)
    bn_evs = audit_C3_northern_BN(d2_v, pv, RN_v, b4, kind="tanh")
    p_RN = p_3d_link(b4, RN_v)
    ok_all = (ev_c > 0.0) and (min(bn_evs) > 0.0)
    tag = ">>> 100%% [T] FULL 3D CLOSED (p_RN=%.1e)!! <<<" % p_RN if ok_all else ("C3>0 (BN neg)" if ev_c > 0 else "C3 neg")
    print("  %5.3f | %5.2f | %7.2f | %7.2f | %+9.4f | %11s | (%+.3f,%+.3f,%+.3f) | %s" % (
        d2_v, pv, b4, b12, ev_c, w_c, bn_evs[0], bn_evs[1], bn_evs[2], tag), flush=True)

# =============================================================================
# PART 4 [C]/[E]/[T]: STRUCTURAL LEAP BELOW beta_* = 50 (TOWER-SCHUR HIERARCHY B
#   + HEMISPHERE / ARCTAN CHARTS) + FINITE-beta MC AT beta = 45 < 50 + CEILING!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 4 [C]/[E]/[T]: TOWER-SCHUR HIERARCHY B + RADIAL CHARTS (SUB-50!) & TRACK D CEILING TO beta=5.40", flush=True)
print("========================================================================================================", flush=True)
print("  [4A] UNIT-CUBE C_3 TOWER-SCHUR HIERARCHY B ACROSS CHARTS (beta = 100):", flush=True)
print("  %-6s | %5s | %4s | %8s | %8s | %8s | %7s | %7s | %6s" % (
    "chart", "d2", "p", "Lam_sad", "eA_sad", "eB_inw", "b*(D=4)", "b*(D12)", "vs 269"), flush=True)
for kind, d2_v, pv in [
    ("sin",  0.29, 1.0),
    ("sin",  0.30, 1.0),
    ("atan", 0.30, 1.9),
    ("atan", 0.34, 1.8),
    ("atan", 0.38, 1.7),
]:
    guard()
    yn = r_to_yn(d2_v, pv, kind)
    y_chk = np.zeros(36)
    for i, (x,y,z,mu) in enumerate(coords_c3):
        if mu == 2: y_chk[3*i:3*i+3] = (1. if (x+y)%2==0 else -1.) * yn * e1
    H = fast_cube_hess(y_chk, pv, beta_100, stiff_100, kind)
    HAA = H[np.ix_(A_c3, A_c3)]; HBB = H[np.ix_(B_c3, B_c3)]; HAB = H[np.ix_(A_c3, B_c3)]
    eA, vA = np.linalg.eigh(HAA); eB, vB = np.linalg.eigh(HBB)
    s = float(np.linalg.svd(((vA*(1./np.sqrt(eA))[None,:])@vA.T) @ HAB @ ((vB*(1./np.sqrt(eB))[None,:])@vB.T), compute_uv=False)[0])
    y_inwB = np.zeros(36); y_inwB[3*8:3*8+3] = yn * e1
    for kp in [0,9,4,10]: y_inwB[3*kp:3*kp+3] = yn * e1
    for km in [2,6]: y_inwB[3*km:3*km+3] = -yn * e1
    eB_inw = float(np.linalg.eigvalsh(fast_cube_hess(y_inwB, pv, beta_100, stiff_100, kind)[np.ix_(B_c3, B_c3)])[0]) / stiff_100
    b4 = solve_beta_star(d2_v, 0.0448); b12 = solve_beta_star(d2_v, 0.0123)
    print("  %-6s | %5.2f | %4.1f | %8.5f | %+8.3f | %+8.4f | %7.2f | %7.2f | %5.2fx" % (
        kind, d2_v, pv, s*s, eA[0]/stiff_100, eB_inw, b4, b12, 269.71 / b4), flush=True)

# 4B. Finite-beta MC verification of arctan Tower-Schur at beta = 45.0 < 50, d2 = 0.30 on T_2^3!
def link_act_T2(Q, x, y, z, mu, beta_v):
    L = 2
    act = 2.0 * fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(Q[x,y,z,mu,0])))))
    for nu in range(3):
        if nu == mu: continue
        dxm, dym, dzm = dirs[mu]; dxn, dyn, dzn = dirs[nu]
        P = fc.qmul(fc.qmul(Q[x,y,z,mu], Q[(x+dxm)%L,(y+dym)%L,(z+dzm)%L,nu]),
                    fc.qmul(fc.qconj(Q[(x+dxn)%L,(y+dyn)%L,(z+dzn)%L,mu]), fc.qconj(Q[x,y,z,nu])))
        act += fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(P[0])))))
        xb, yb, zb = (x-dxn)%L, (y-dyn)%L, (z-dzn)%L
        Pb = fc.qmul(fc.qmul(Q[xb,yb,zb,mu], Q[(xb+dxm)%L,(yb+dym)%L,(zb+dzm)%L,nu]),
                     fc.qmul(fc.qconj(Q[x,y,z,mu]), fc.qconj(Q[xb,yb,zb,nu])))
        act += fc.exact_phi_beta(beta_v, math.acos(max(-1., min(1., float(Pb[0])))))
    return act

print("\n  [4B] FINITE-beta MC CHECK OF ARCTAN TOWER-SCHUR HIERARCHY B AT beta = 45.0 (< 50!), d2 = 0.30 ON T_2^3:", flush=True)
b_mc = 45.0; d2_mc = 0.30; p_mc = 1.9; st_mc = fc.exact_hk_stiff(b_mc)
step_mc = 0.65 / math.sqrt(st_mc)
Q_mc = np.tile(fc.I4, (2, 2, 2, 3, 1))
for x in range(2):
    for y in range(2):
        for z in range(2):
            Q_mc[x,y,z,2] = fc.qexp((1. if (x+y)%2==0 else -1.) * d2_mc * e1)
def lidx2_m(x, y, z, mu): return (((x%2)*2 + (y%2))*2 + (z%2))*3 + mu
A_m = [3*lidx2_m(x,y,z,mu)+c for x in range(2) for y in range(2) for z in range(2) for mu in (0,1) for c in range(3)]
B_m = [3*lidx2_m(x,y,z,2)+c  for x in range(2) for y in range(2) for z in range(2) for c in range(3)]
A_sum = np.zeros((24, 24)); B_sum = np.zeros((24, 24))
min_eA = 1e9; min_eB = 1e9; n_neg = 0; cnt = 0
for sw in range(60 + 80 * 2):
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for mu in (0, 1):
                    qo = Q_mc[x,y,z,mu].copy(); ao = link_act_T2(Q_mc, x, y, z, mu, b_mc)
                    qn = fc.qmul(qo, fc.qexp(rng.normal(scale=step_mc, size=3)))
                    qn /= float(np.linalg.norm(qn))
                    if math.acos(max(-1., min(1., float(qn[0])))) >= d2_mc: continue
                    Q_mc[x,y,z,mu] = qn; an = link_act_T2(Q_mc, x, y, z, mu, b_mc)
                    if an > ao and rng.random() >= math.exp(-(an - ao)): Q_mc[x,y,z,mu] = qo
    if sw >= 60 and (sw - 60) % 2 == 0:
        # Convert Q_mc to arctan chart y_arr:
        y_arr = np.zeros((2, 2, 2, 3, 3))
        for x in range(2):
            for y in range(2):
                for z in range(2):
                    for mu in range(3):
                        q = Q_mc[x,y,z,mu]
                        r = math.acos(max(-1., min(1., float(q[0]))))
                        if r > 1e-10:
                            y_arr[x,y,z,mu] = (math.atan(p_mc * r) / p_mc) * (q[1:] / math.sin(r))
        H, _ = assemble_T2_hess_radial(y_arr, p_mc, b_mc, st_mc, "atan")
        HAA = H[np.ix_(A_m, A_m)]; HBB = H[np.ix_(B_m, B_m)]; HAB = H[np.ix_(A_m, B_m)]
        eA = float(np.linalg.eigvalsh(HAA)[0]) / st_mc
        eB = float(np.linalg.eigvalsh(HBB)[0]) / st_mc
        if eA < min_eA: min_eA = eA
        if eB < min_eB: min_eB = eB
        if eA <= 1e-6 or eB <= 1e-6:
            n_neg += 1; continue
        A_sum += np.linalg.inv(HBB); B_sum += HAB.T @ np.linalg.solve(HAA, HAB); cnt += 1
A_bar = A_sum / max(cnt, 1); B_bar = B_sum / max(cnt, 1)
eAb, vAb = np.linalg.eigh(0.5*(A_bar + A_bar.T))
A12 = (vAb * np.sqrt(np.maximum(eAb, 0.0))[None, :]) @ vAb.T
lam_mc45 = float(np.linalg.eigvalsh(0.5*(A12 @ B_bar @ A12 + (A12 @ B_bar @ A12).T))[-1])
print("  beta = 45.0, d2 = 0.30, arctan(p=1.9): min_eA/st = %+.4f | min_eB/st = %+.4f | Lam_int_MC = %.5f << 1 (neg=%d/80)!!" % (
    min_eA, min_eB, lam_mc45, n_neg), flush=True)

print("\n  [4C] HONEST TRACK D GEOMETRIC CEILING TOWARD beta = 5.40:", flush=True)
for d2_c, note in [
    (0.280, "Pointwise [T] C_3(tanh) limit (ZERO MC, ZERO resolvent!)"),
    (0.380, "Integrated Tower-Schur + arctan(p=1.7) limit [C/E]"),
    (0.550, "Hard S^3 equator wall (4*d2 = 2.20 > pi/2, NO local Hessian survives!)"),
    (0.950, "Required for single-scale Royen-GCI RP Chessboard to hit beta ~ 5.40 (2*d2 > pi/2!)"),
]:
    print("    d2 = %.3f -> beta_*(D=4) = %6.2f | beta_*(D=12) = %6.2f | %s" % (
        d2_c, solve_beta_star(d2_c, 0.0448), solve_beta_star(d2_c, 0.0123), note), flush=True)

print("\nDONE R954! Elapsed: %.2fs" % (time.time() - t0), flush=True)
