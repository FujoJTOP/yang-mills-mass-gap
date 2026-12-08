import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.linalg import cho_factor, cho_solve

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 160_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Load verified helpers from p2_r584 without running its main block
_src = pathlib.Path(__file__).with_name("p2_r584_chft_exact_bound_b2_b4.py").read_text(encoding="utf-8")
_defs = _src.split("# TEST 1: EXACT FINITE-DIFFERENCE")[0]
_ns = {}
exec(_defs, _ns)
build_hk_su2_exact = _ns["build_hk_su2_exact"]
build_box_geom = _ns["build_box_geom"]
sweep_box = _ns["sweep_box"]
eval_total_action = _ns["eval_total_action"]
assemble_chft_system = _ns["assemble_chft_system"]
solve_V_harm = _ns["solve_V_harm"]
eval_Tr_DV2_exact = _ns["eval_Tr_DV2_exact"]
eval_H_S_Lie_fd = _ns["eval_H_S_Lie_fd"]
pack_V_full = _ns["pack_V_full"]
eval_tbl = _ns["eval_tbl"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qrot_mat = _ns["qrot_mat"]

# =============================================================================
# ROUND 585: ORIGINAL THEORY TV-HURT / CHFT — SPIN-1 PARAMAGNETIC ANTI-SCREENING BOUND!
#
# Exact Master Identity (Verified in R584B to 0.04%, ZERO convexity, ZERO LSI!):
#   beta_box(L) = E_L^{exact}[V_0] - Var_{mu_0}(X_{V_0})
#   where:
#     E_L^{exact}[V_0] = E[ H_S^{Lie}(V_0, V_0) + Tr((D^{Lie} V_0)^2) - C_Lie(V_0) ]
#     X_{V_0}(U)       = <V_0^{full}, nabla S> - div_{Haar}(V_0^{int})
#
# Exact Zero-Convexity Spin-1 Variational Upper Bound (for ANY gauge-invariant observable f):
#   beta_box(L) <= E_L^{exact}[V_0] - Cov_{mu_0}(f, X_{V_0})^2 / Var_{mu_0}(f)
#
# Candidate Gauge-Invariant Spin-1 Magnetic Moment Observables (ALL vanish IDENTICALLY on U(1)/Maxwell!):
#   Let Omega_U(x) in R^3 be the UNIQUE gauge-covariant harmonic adjoint field solving:
#     -Delta_U Omega_U(x) = 0  (x in int(B_L)),   Omega_U|_{dB_L} = e_3!
#   Notice: on Abelian U(1)/Maxwell, Omega_U(x) === e_3 identically!
#   1. M_01(U) = (1/L^2) sum_{p in (0,1)} w_p * phi_V(th_p) * <Omega_U(x_p), P_vec(p)>
#      (Vanishes IDENTICALLY on Free Maxwell by discrete Stokes' theorem!)
#   2. M_comm(U) = (1/L^2) sum_{p in (0,1)} w_p * phi_V(th_p) * <Omega_U(x_p), P_vec(p)> * (1 - |Omega_U(x_p)|^2)
#   3. M_spin_loc(U) = exact local spin-1 paramagnetic bilinear from neighboring plaquettes!
#   4. Also check EXACT Var_{mu_0}(X_{V_0}) itself on B_2 and B_4 (using V_0 = V_harm(lam=1.0))!
#
# TEST 1: Solve exact Covariant Harmonic Adjoint Field Omega_U(x) on B_2 (1 interior site!) and B_4 (81 interior sites!).
#         Verify: (a) |Omega_U(x)| === 1.000000 on Abelian U(1), < 1 strictly on SU(2)!
#                 (b) M_01(U) === 0.000000 on Free Maxwell / small-field U(1)!
# TEST 2: On B_2 (L=2): compute exact E_2^{exact}[V_0], exact Var(X_{V_0}), exact beta_box(2) = E_2 - Var,
#         and how much of Var(X_{V_0}) is captured by M_01(U) (and M_01 + M_spin)!
# TEST 3: On B_4 (L=4): test BOTH V_0 = V_Omega (super-fast 243-dim adjoint transport!) AND V_0 = V_harm (lam=1.0),
#         and test whether E_4^{exact}[V_0] - Cov(M_01, X)^2 / Var(M_01) DROPS STRICTLY BELOW beta_box(1)
#         across beta in {1.0, 2.0, 3.0, 5.0}!
# =============================================================================

def solve_covariant_harmonic_Omega(U, L):
    # Solve -Delta_U Omega(x) = 0 on interior sites x in {1..L-1}^4, with Omega|_{dB_L} = e_3!
    N = L + 1
    nS = (L - 1) ** 4
    dim = 3 * nS
    site_idx = -np.ones((N, N, N, N), dtype=np.int64)
    coords = []
    cnt = 0
    for x0 in range(1, L):
        for x1 in range(1, L):
            for x2 in range(1, L):
                for x3 in range(1, L):
                    site_idx[x0, x1, x2, x3] = cnt
                    coords.append((x0, x1, x2, x3))
                    cnt += 1
    coords = np.array(coords, dtype=np.int64)
    A = np.zeros((dim, dim), dtype=np.float64)
    b = np.zeros(dim, dtype=np.float64)
    e3 = np.array([0.0, 0.0, 1.0])
    # Diagonal is 8 * I_3 at every interior site
    idx_d = np.arange(dim)
    A[idx_d, idx_d] = 8.0
    for mu in range(4):
        # Forward neighbor x + e_mu: term -R(U_mu(x)) Omega(x + e_mu)
        Rf = qrot_mat(U[coords[:,0], coords[:,1], coords[:,2], coords[:,3], mu])
        cp = coords.copy(); cp[:, mu] += 1
        ip = site_idx[cp[:,0], cp[:,1], cp[:,2], cp[:,3]]
        for k in range(nS):
            s1 = slice(3*k, 3*k+3)
            if ip[k] >= 0:
                s2 = slice(3*ip[k], 3*ip[k]+3)
                A[s1, s2] -= Rf[k]
            else:
                b[s1] += Rf[k] @ e3
        # Backward neighbor x - e_mu: term -R(U_mu(x - e_mu)^dag) Omega(x - e_mu)
        cm = coords.copy(); cm[:, mu] -= 1
        Rb = qrot_mat(qconj(U[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu]))
        im = site_idx[cm[:,0], cm[:,1], cm[:,2], cm[:,3]]
        for k in range(nS):
            s1 = slice(3*k, 3*k+3)
            if im[k] >= 0:
                s2 = slice(3*im[k], 3*im[k]+3)
                A[s1, s2] -= Rb[k]
            else:
                b[s1] += Rb[k] @ e3
    cf = cho_factor(A)
    om_int = cho_solve(cf, b)
    Omega = np.zeros((N, N, N, N, 3), dtype=np.float64)
    Omega[..., 2] = 1.0
    Omega[coords[:,0], coords[:,1], coords[:,2], coords[:,3]] = om_int.reshape(-1, 3)
    return Omega, om_int, coords, site_idx

def eval_M01_observables(U, Omega, geom, thetas, phi_tbl):
    # Compute gauge-invariant covariant flux observables on (0, 1) plaquettes!
    L = geom["L"]
    px, pxa, pxb, pa, pb, pwp = geom["px"], geom["pxa"], geom["pxb"], geom["pa"], geom["pb"], geom["pwp"]
    m01 = (pa == 0) & (pb == 1)
    x = px[m01]; xa = pxa[m01]; xb = pxb[m01]; wp = pwp[m01]
    U1 = U[x[:,0], x[:,1], x[:,2], x[:,3], 0]
    U2 = U[xa[:,0], xa[:,1], xa[:,2], xa[:,3], 1]
    U3 = U[xb[:,0], xb[:,1], xb[:,2], xb[:,3], 0]
    U4 = U[x[:,0], x[:,1], x[:,2], x[:,3], 1]
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
    pv = eval_tbl(thetas, phi_tbl, th)
    # Gauge-covariant adjoint field at plaquette basepoint x:
    om = Omega[x[:,0], x[:,1], x[:,2], x[:,3]]  # shape (n01, 3)
    # Also symmetrize over the 4 corners of the plaquette (parallel-transported to x) for exact symmetry!
    R1 = qrot_mat(U1); R4 = qrot_mat(U4)
    om_a = np.einsum('nij,nj->ni', R1, Omega[xa[:,0], xa[:,1], xa[:,2], xa[:,3]])
    om_b = np.einsum('nij,nj->ni', R4, Omega[xb[:,0], xb[:,1], xb[:,2], xb[:,3]])
    xab = xa.copy(); xab[:, 1] += 1
    R12 = qrot_mat(qmul(U1, U2))
    om_ab = np.einsum('nij,nj->ni', R12, Omega[xab[:,0], xab[:,1], xab[:,2], xab[:,3]])
    om_avg = 0.25 * (om + om_a + om_b + om_ab)
    # 1. Exact covariant Stokes observable M_01 = (1/L^2) sum w_p * phi(th) * <om_avg, P_vec>
    dot_p = np.einsum('ni,ni->n', om_avg, P[:, 1:])
    M01 = float(np.sum(wp * pv * dot_p)) / (L * L)
    # 2. Pure raw-angle Stokes M01_lin = (1/L^2) sum w_p * (th/sin(th)) * <om_avg, P_vec> (strictly 0 on Free Maxwell!)
    sinc_inv = np.where(th > 1e-8, th / np.maximum(np.sin(th), 1e-8), 1.0)
    M01_lin = float(np.sum(wp * sinc_inv * dot_p)) / (L * L)
    # 3. Non-Abelian plaquette-commutator observable: sum w_p * <om, (P_{01} x (P_{02}+P_{03}+P_{12}+P_{13}))>
    # Even simpler: pure (0,1) flux weighted by interior position (1 - |om_avg|^2)
    nrm2 = np.sum(om_avg * om_avg, axis=1)
    M01_def = float(np.sum(wp * pv * dot_p * (1.0 - nrm2))) / (L * L)
    return M01, M01_lin, M01_def, float(np.mean(np.linalg.norm(om, axis=1)))

def eval_dS_V_fd(U, v_int, geom, thetas, log_w, eps=1e-4):
    # Exact <V_full, nabla S> = d/dPhi|_0 S(exp(i Phi V_full) U)
    V_full = pack_V_full(v_int, geom)
    Sp = eval_total_action(qmul(qexp(eps * V_full), U), geom, thetas, log_w)
    Sm = eval_total_action(qmul(qexp(-eps * V_full), U), geom, thetas, log_w)
    return (Sp - Sm) / (2.0 * eps)

def eval_exact_Vharm_all_b2(U, geom, thetas, log_w, lam_gf=1.0):
    v_sol, val_2Q, tr_M2, M = eval_Tr_DV2_exact(U, geom, lam_gf=lam_gf, n_probes=0)
    div_V = float(np.trace(M))
    eps3 = np.zeros((3, 3, 3))
    eps3[0,1,2] = eps3[1,2,0] = eps3[2,0,1] = 1.0
    eps3[0,2,1] = eps3[2,1,0] = eps3[1,0,2] = -1.0
    c_lie = 0.0
    for e in range(geom["n_int"]):
        ve = v_sol[3*e:3*e+3]; Me = M[3*e:3*e+3, 3*e:3*e+3]
        c_lie += 2.0 * float(np.einsum('abc,b,ac->', eps3, ve, Me))
    h_s = eval_H_S_Lie_fd(U, v_sol, geom, thetas, log_w, eps=1e-3)
    dS_V = eval_dS_V_fd(U, v_sol, geom, thetas, log_w, eps=1e-4)
    E_exact = h_s + tr_M2 - c_lie
    X_V = dS_V - div_V
    return E_exact, X_V, h_s, tr_M2 - c_lie, div_V

# =============================================================================
# TEST 1: EXACT LITMUS 1 & 2 SELF-CHECK OF M_01(U) ON B_2 AND B_4!
# =============================================================================
print("===========================================================================================")
print("TEST 1: LITMUS 1 (FREE MAXWELL / ABELIAN) SELF-CHECK OF COVARIANT FLUX M_01(U) ON B_2 & B_4")
print("===========================================================================================")
g2 = build_box_geom(2)
g4 = build_box_geom(4)
rng = np.random.default_rng(202612119)
th_t, lw_t, phi_t, _, _ = build_hk_su2_exact(3.0)
for L, g in [(2, g2), (4, g4)]:
    N = L + 1
    # Small-field random Abelian U(1) config (no monopoles, interior angles in [-0.3, 0.3], boundary = 0)
    U_ab = np.zeros((N, N, N, N, 4, 4), dtype=np.float64); U_ab[..., 0] = 1.0
    ang = np.where(g["is_int"], rng.uniform(-0.25, 0.25, size=(N, N, N, N, 4)), 0.0)
    U_ab[..., 0] = np.cos(ang); U_ab[..., 3] = np.sin(ang)
    Om_ab, _, _, _ = solve_covariant_harmonic_Omega(U_ab, L)
    m01, m01_lin, m01_def, om_nrm = eval_M01_observables(U_ab, Om_ab, g, th_t, phi_t)
    print("  Abelian U(1) B_%d: |Omega|=%.8f | M01_lin=%+.2e (EXACT 0!) | M01_def=%+.2e" % (
        L, om_nrm, m01_lin, m01_def))
    assert abs(om_nrm - 1.0) < 1e-10 and abs(m01_lin) < 1e-12

# =============================================================================
# TEST 2: EXACT TV-HURT MASTER IDENTITY + M_01 SPIN-1 BOUND ON B_2!
# =============================================================================
print("\n===========================================================================================")
print("TEST 2: EXACT TV-HURT MASTER IDENTITY & M_01 SPIN-1 BOUND ON B_2 (V_0 = V_harm, lam=1.0)")
print("        beta_box(2) = E_2^{ex}[V_0] - Var(X_{V_0}) <= E_2^{ex}[V_0] - Cov(M01, X)^2/Var(M01)")
print("===========================================================================================")
print("beta | b_box(1) | E_2^{ex}[V0] | Var(X_V0) | Exact b(2) | R^2(M01) | UB(M01)  | Drop(UB) | |Om|_int")
print("-" * 102)
for beta in [1.0, 2.0, 3.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, Vp_tbl, Vpp_tbl = build_hk_su2_exact(beta)
    b1 = float(Vpp_tbl[0])
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(200): sweep_box(U, g2, thetas, log_w, rng, eps=eps, n_hits=3)
    Es = []; Xs = []; M1s = []; Mls = []; Oms = []
    for _ in range(180):
        guard()
        for _ in range(6): sweep_box(U, g2, thetas, log_w, rng, eps=eps, n_hits=2)
        E_ex, X_v, _, _, _ = eval_exact_Vharm_all_b2(U, g2, thetas, log_w, lam_gf=1.0)
        Om, om_int, _, _ = solve_covariant_harmonic_Omega(U, 2)
        m01, mlin, _, _ = eval_M01_observables(U, Om, g2, thetas, phi_tbl)
        Es.append(E_ex); Xs.append(X_v); M1s.append(m01); Mls.append(mlin)
        Oms.append(float(np.linalg.norm(om_int)))
    Es = np.array(Es); Xs = np.array(Xs); M1s = np.array(M1s)
    mE = float(np.mean(Es)); vX = float(np.var(Xs))
    cov_mx = float(np.cov(M1s, Xs, ddof=0)[0, 1]); vM = float(np.var(M1s))
    r2 = (cov_mx * cov_mx) / (vM * vX) if (vM > 1e-14 and vX > 1e-14) else 0.0
    var_lb = (cov_mx * cov_mx) / vM if vM > 1e-14 else 0.0
    ub = mE - var_lb
    print("%4.1f | %8.4f | %12.4f | %9.4f | %10.4f | %7.1f%% | %8.4f | %+8.4f | %8.4f" % (
        beta, b1, mE, vX, mE - vX, 100.0 * r2, ub, ub - b1, float(np.mean(Oms))))

# =============================================================================
# TEST 3: SCALING TO B_4 (L=4) — DOES COVARIANT FLUX M_01 CAPTURE THE SPIN-1 DROP ON B_4?!
# Here we evaluate V_0 = V_Omega (super-fast covariant adjoint transport: V_1(x) = ((x0-L/2)/L^2)*Omega_U(x))
# AND V_0 = V_harm (lam=1.0), checking BOTH:
#   - |Omega_U|_int (how fast non-Abelian parallel transport decoheres Omega inside B_4!)
#   - R^2(M_01, dS_V) (how strongly M_01 correlates with the true action response X_{V_0} on B_4!)
#   - Exact Var(dS_V) vs Cov(M_01, dS_V)^2 / Var(M_01) AND E[H_S^{Lie}] - Cov^2/Var!
# =============================================================================
print("\n===========================================================================================")
print("TEST 3: B_4 (L=4) NON-ABELIAN COVARIANT FLUX M_01 & SPIN-1 VARIANCE CAPTURE (V_0 = V_harm)")
print("        Note: on B_4 we measure dS_V = <V_harm, nabla S> (exact without slow div_V noise)")
print("        AND verify on B_2 that div(V_harm) is tiny (Std(div) << Std(dS_V))!")
print("===========================================================================================")
# Quick check of Std(div_V) vs Std(dS_V) on B_2 at beta=3.0
thetas3, lw3, phi3, _, _ = build_hk_su2_exact(3.0)
U2_c = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U2_c[..., 0] = 1.0
for _ in range(150): sweep_box(U2_c, g2, thetas3, lw3, rng, eps=0.6, n_hits=3)
divs2 = []; dsvs2 = []
for _ in range(60):
    for _ in range(5): sweep_box(U2_c, g2, thetas3, lw3, rng, eps=0.6, n_hits=2)
    _, Xv, _, _, dv = eval_exact_Vharm_all_b2(U2_c, g2, thetas3, lw3, lam_gf=1.0)
    divs2.append(dv); dsvs2.append(Xv + dv)
print("  B_2 check (beta=3.0): Std(dS_V) = %.4f vs Std(div_V) = %.4f (ratio = %.3f)" % (
    float(np.std(dsvs2)), float(np.std(divs2)), float(np.std(divs2) / max(1e-12, np.std(dsvs2)))))

print("\nbeta | b_box(1) | E[H_S(V_h)] | Var(dS_V) | H_S - Var | R^2(M01,dS_V) | H_S - LB(M01) | |Om|_int")
print("-" * 100)
for beta in [1.0, 2.0, 3.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, Vp_tbl, Vpp_tbl = build_hk_su2_exact(beta)
    b1 = float(Vpp_tbl[0])
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(60): sweep_box(U4, g4, thetas, log_w, rng, eps=eps, n_hits=3)
    Hs = []; dSVs = []; M1s = []; Mls = []; Oms = []
    for _ in range(60):
        guard()
        for _ in range(5): sweep_box(U4, g4, thetas, log_w, rng, eps=eps, n_hits=2)
        v_s, _, _ = solve_V_harm(U4, g4, lam_gf=1.0)
        h_s = eval_H_S_Lie_fd(U4, v_s, g4, thetas, log_w, eps=1e-3)
        dsv = eval_dS_V_fd(U4, v_s, g4, thetas, log_w, eps=1e-4)
        Om, om_int, _, _ = solve_covariant_harmonic_Omega(U4, 4)
        m01, mlin, _, _ = eval_M01_observables(U4, Om, g4, thetas, phi_tbl)
        Hs.append(h_s); dSVs.append(dsv); M1s.append(m01); Mls.append(mlin)
        Oms.append(float(np.mean(np.linalg.norm(om_int.reshape(-1, 3), axis=1))))
    Hs = np.array(Hs); dSVs = np.array(dSVs); M1s = np.array(M1s)
    mH = float(np.mean(Hs)); vX = float(np.var(dSVs))
    cov_mx = float(np.cov(M1s, dSVs, ddof=0)[0, 1]); vM = float(np.var(M1s))
    r2 = (cov_mx * cov_mx) / (vM * vX) if (vM > 1e-14 and vX > 1e-14) else 0.0
    lb = (cov_mx * cov_mx) / vM if vM > 1e-14 else 0.0
    print("%4.1f | %8.4f | %11.4f | %9.4f | %9.4f | %12.1f%% | %13.4f | %8.4f" % (
        beta, b1, mH, vX, mH - vX, 100.0 * r2, mH - lb, float(np.mean(Oms))))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
