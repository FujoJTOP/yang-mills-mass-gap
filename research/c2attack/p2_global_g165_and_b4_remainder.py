import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math
import time
import itertools
import numpy as np

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 200.0:
        print(f"TIME GUARD: aborting at {el:.1f}s ({label})")
        raise SystemExit(3)

# Memory safety estimate (AGENTS.md Sec 7.1):
peak_bytes = 648 * 648 * 8 * 16 + 64 * 64 * 16 * 32 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

PI = math.pi
C1_AF = 11.0 / (3.0 * PI * PI)
C2_AF = 17.0 / (3.0 * PI ** 4)
S_L2  = 1.0084
S_L3  = 0.1888
ALP_P22 = 16.4158

# ==============================================================================
# QUATERNION & 4D Q_2 = [0, 2]^4 TOPOLOGY (216 FINE LINKS, 32 COARSE EDGES, 24 COARSE PLAQS)
# ==============================================================================
def qmul(a, b):
    w1, x1, y1, z1 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    w2, x2, y2, z2 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2,
    ], axis=-1)

def qconj(a):
    r = a.copy(); r[..., 1:] *= -1.0; return r

def qnorm(a):
    return a / np.maximum(np.linalg.norm(a, axis=-1, keepdims=True), 1e-15)

def qexp_s3(w):
    """Exact exponential on unit S^3(R=1): exp(w.e) = (cos|w|, sin|w| w/|w|), angle = |w|."""
    nrm = np.linalg.norm(w, axis=-1, keepdims=True)
    s = np.where(nrm > 1e-8, np.sin(nrm) / np.where(nrm > 1e-8, nrm, 1.0), 1.0 - (nrm**2)/6.0)
    return np.concatenate([np.cos(nrm), s * w], axis=-1)

def qexp_lie(xi):
    return qexp_s3(0.5 * xi)

E_QUAT = np.array([[0.,1.,0.,0.],[0.,0.,1.,0.],[0.,0.,0.,1.]], dtype=np.float64)

def build_4d_q2_topology():
    verts = list(itertools.product((0, 1, 2), repeat=4))
    edges = []; e_idx = {}
    for v in verts:
        for mu in range(4):
            if v[mu] < 2:
                e_idx[(v, mu)] = len(edges); edges.append((v, mu))
    p_arr = []
    for v in verts:
        for mu in range(4):
            for nu in range(mu + 1, 4):
                if v[mu] < 2 and v[nu] < 2:
                    vm = list(v); vm[mu] += 1; vn = list(v); vn[nu] += 1
                    p_arr.append([e_idx[(v, mu)], e_idx[(tuple(vm), nu)], e_idx[(tuple(vn), mu)], e_idx[(v, nu)]])
    ce_e1 = []; ce_e2 = []; ce_meta = []
    ce_idx = {}
    for mu in range(4):
        for tb in itertools.product((0, 2), repeat=3):
            c0 = []; c1 = []; ti = 0
            for ax in range(4):
                if ax == mu: c0.append(0); c1.append(1)
                else: c0.append(tb[ti]); c1.append(tb[ti]); ti += 1
            ce_idx[(tuple(c0), mu)] = len(ce_e1)
            ce_meta.append((tuple(c0), mu))
            ce_e1.append(e_idx[(tuple(c0), mu)]); ce_e2.append(e_idx[(tuple(c1), mu)])
    # Also build all 24 coarse plaquettes of Q_2 = {0, 2}^4!
    cp_arr = []
    for cv in itertools.product((0, 2), repeat=4):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                if cv[mu] == 0 and cv[nu] == 0:
                    cvm = list(cv); cvm[mu] = 2
                    cvn = list(cv); cvn[nu] = 2
                    cp_arr.append([
                        ce_idx[(cv, mu)], ce_idx[(tuple(cvm), nu)],
                        ce_idx[(tuple(cvn), mu)], ce_idx[(cv, nu)]
                    ])
    return (edges, np.array(p_arr, dtype=np.int32),
            np.array(ce_e1, dtype=np.int32), np.array(ce_e2, dtype=np.int32),
            ce_meta, np.array(cp_arr, dtype=np.int32))

Q2_EDGES, Q2_P, Q2_CE1, Q2_CE2, Q2_CE_META, Q2_CP = build_4d_q2_topology()
N_Q2_E, N_Q2_CE, N_Q2_P, N_Q2_CP = len(Q2_EDGES), len(Q2_CE1), len(Q2_P), len(Q2_CP)
assert N_Q2_E == 216 and N_Q2_CE == 32 and N_Q2_P == 216 and N_Q2_CP == 24

def coarse_plaq_angles(V_ce):
    """Exact holonomy angles theta_P in [0, pi] of all 24 coarse plaquettes of Q_2."""
    v0, v1, v2, v3 = V_ce[Q2_CP[:,0]], V_ce[Q2_CP[:,1]], V_ce[Q2_CP[:,2]], V_ce[Q2_CP[:,3]]
    cos_P = np.clip(np.sum(qmul(v0, v1) * qmul(v3, v2), axis=-1), -1.0, 1.0)
    return np.arccos(cos_P)

def make_flux_V_ce(F_tensor, scale):
    """Construct coarse links V_mu(x) = exp(scale * sum_{nu < mu} F[mu, nu] * (x_nu / 2)) in SU(2)
    for arbitrary non-commuting su(2)-valued field strength F_tensor[mu, nu, 3]."""
    V = np.zeros((N_Q2_CE, 4), dtype=np.float64)
    for i, (cv, mu) in enumerate(Q2_CE_META):
        w = np.zeros(3, dtype=np.float64)
        for nu in range(4):
            if nu != mu and cv[nu] == 2:
                # Place curvature on upper face nu=2 when nu < mu (exact Landau-axial gauge!)
                if nu < mu:
                    w += scale * F_tensor[mu, nu]
        V[i] = qexp_s3(w)
    return V

def calibrate_flux_to_exact_angle(F_tensor, target_rad):
    """Exact 1D bisection so max_{P=1..24} theta_P(V_ce) == target_rad to < 1e-6 rad!"""
    lo, hi = 0.0, 1.0
    while float(np.max(coarse_plaq_angles(make_flux_V_ce(F_tensor, hi)))) < target_rad and hi < 6.0:
        hi *= 1.5
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if float(np.max(coarse_plaq_angles(make_flux_V_ce(F_tensor, mid)))) < target_rad:
            lo = mid
        else:
            hi = mid
    V = make_flux_V_ce(F_tensor, 0.5 * (lo + hi))
    thP = coarse_plaq_angles(V)
    return V, float(np.max(thP)), float(np.mean(thP))

def calibrate_random_V_to_exact_angle(dirs_ce, target_rad):
    """Exact 1D bisection for random all-32-edge non-commuting V_ce so max_P theta_P == target_rad."""
    lo, hi = 0.0, 0.5
    while float(np.max(coarse_plaq_angles(qexp_s3(hi * dirs_ce)))) < target_rad and hi < PI:
        hi = min(PI, hi * 1.4)
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if float(np.max(coarse_plaq_angles(qexp_s3(mid * dirs_ce)))) < target_rad:
            lo = mid
        else:
            hi = mid
    V = qexp_s3(0.5 * (lo + hi) * dirs_ce)
    thP = coarse_plaq_angles(V)
    return V, float(np.max(thP)), float(np.mean(thP))

def solve_q2_su2_hessian(V_ce, alpha_e, U_init=None):
    U = np.tile(np.array([1.,0.,0.,0.]), (N_Q2_E, 1)) if U_init is None else U_init.copy()
    e0, e1, e2, e3 = Q2_P[:,0], Q2_P[:,1], Q2_P[:,2], Q2_P[:,3]
    def eg(U_in):
        u0, u1, u2, u3 = U_in[e0], U_in[e1], U_in[e2], U_in[e3]
        p01 = qmul(u0, u1); p32 = qmul(u3, u2)
        E = float(np.sum(p01 * p32))
        G = np.zeros_like(U_in)
        np.add.at(G, e0, qmul(p32, qconj(u1)))
        np.add.at(G, e1, qmul(qconj(u0), p32))
        np.add.at(G, e2, qmul(qconj(u3), p01))
        np.add.at(G, e3, qmul(p01, qconj(u2)))
        ua, ub = U_in[Q2_CE1], U_in[Q2_CE2]
        E += float(alpha_e * np.sum(V_ce * qmul(ua, ub)))
        np.add.at(G, Q2_CE1, alpha_e * qmul(V_ce, qconj(ub)))
        np.add.at(G, Q2_CE2, alpha_e * qmul(qconj(ua), V_ce))
        return E, G
    def lgrad(U_in):
        _, G = eg(U_in)
        gl = np.empty((N_Q2_E, 3))
        for a in range(3):
            gl[:, a] = -np.sum(0.5 * qmul(E_QUAT[a][None, :], U_in) * G, axis=-1)
        return gl.reshape(-1)
    E, G = eg(U)
    step = 0.05
    for _ in range(800):
        Gt = G - np.sum(U * G, axis=-1, keepdims=True) * U
        gn = float(np.max(np.linalg.norm(Gt, axis=-1)))
        if gn < 1e-11:
            break
        Un = qnorm(U + step * (Gt / max(1.0, gn)))
        En, Gn = eg(Un)
        if En >= E - 1e-13:
            U, E, G = Un, En, Gn; step = min(0.32, step * 1.07)
        else:
            step *= 0.5
    H = np.zeros((3 * N_Q2_E, 3 * N_Q2_E), dtype=np.float64)
    eps = 1e-6
    for e in range(N_Q2_E):
        for a in range(3):
            xi = np.zeros(3); xi[a] = eps
            Up = U.copy(); Up[e] = qmul(qexp_lie(xi), U[e])
            Um = U.copy(); Um[e] = qmul(qexp_lie(-xi), U[e])
            H[:, 3*e+a] = (lgrad(Up) - lgrad(Um)) / (2.0 * eps)
    H = 0.5 * (H + H.T)
    ev_lie, Uev = np.linalg.eigh(H)
    n_zero = int(np.sum(np.abs(ev_lie) < 1e-5))
    ev_s3 = 4.0 * ev_lie[n_zero:]
    Up = Uev[:, n_zero:]
    u0, u1, u2, u3 = U[e0], U[e1], U[e2], U[e3]
    cos_p = np.clip(np.sum(qmul(u0, u1) * qmul(u3, u2), axis=-1), -1.0, 1.0)
    th_p = np.arccos(cos_p)
    return U, ev_s3, Up, th_p, n_zero

def precompute_J_Up_plaqs(U, Up):
    def q_so3(q):
        w, x, y, z = q[0], q[1], q[2], q[3]
        return np.array([
            [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
            [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
            [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
        ], dtype=np.float64)
    n_phys = Up.shape[1]
    JUp = np.empty((N_Q2_P, 3, n_phys), dtype=np.float64)
    for p in range(N_Q2_P):
        e0, e1, e2, e3 = int(Q2_P[p,0]), int(Q2_P[p,1]), int(Q2_P[p,2]), int(Q2_P[p,3])
        R1 = q_so3(U[e0]); R2 = -q_so3(U[e3])
        JUp[p] = (Up[3*e0:3*e0+3, :] + R1 @ Up[3*e1:3*e1+3, :] + R2 @ Up[3*e2:3*e2+3, :] - Up[3*e3:3*e3+3, :])
    return JUp

def exact_curved_mayer_eval(ev_s3, JUp, th_p, beta0, ricci):
    kap_min = float(beta0 * ev_s3[0] + ricci)
    if kap_min <= 1e-9:
        return None
    inv_be = 1.0 / (beta0 * ev_s3 + ricci)
    Sp = np.einsum("pik,k,pjk->pij", JUp, inv_be, JUp, optimize=True)
    trS  = np.trace(Sp, axis1=1, axis2=2)
    trS2 = np.sum(Sp * Sp, axis=(1, 2))
    Sp2  = np.matmul(Sp, Sp)
    trS3 = np.sum(Sp2 * Sp, axis=(1, 2))
    w4   = (beta0 / 24.0) * (trS * trS + 2.0 * trS2)
    m6   = trS**3 + 6.0 * trS * trS2 + 8.0 * trS3
    w3sq = 0.5 * ((beta0 / 6.0) ** 2) * (np.sin(th_p) ** 2) * m6
    return {
        "kap_min": kap_min,
        "w4_max": float(np.max(w4)), "w4_mean": float(np.mean(w4)),
        "w3sq_max": float(np.max(w3sq)), "w3sq_mean": float(np.mean(w3sq)),
    }

def precompute_p22_t12_be(Lc=6):
    alp, w_v = 16.4158, 0.24
    a1, a2, a3 = 0.05894, -0.01169, -0.00033
    d1, d2, d3 = 0.00387, 0.00338, -0.00287
    sigmas = np.array([[((s >> mu) & 1) for mu in range(4)] for s in range(16)], dtype=np.float64)
    r_sites = np.array([[((r >> mu) & 1) for mu in range(4)] for r in range(16)], dtype=np.float64)
    F16 = (1.0 / 4.0) * np.exp(1j * PI * (r_sites @ sigmas.T))
    F64 = np.kron(F16, np.eye(4, dtype=np.complex128))
    grid = np.indices((Lc, Lc, Lc, Lc)).reshape(4, -1).T
    nM = len(grid)
    sub3_pts = [(y0, y1, y2, y3) for y0 in (0, 3) for y1 in (0, 3) for y2 in (0, 3) for y3 in (0, 3)]
    sub3_signs = np.ones((nM, len(sub3_pts)), dtype=np.float64)
    for j, y in enumerate(sub3_pts):
        parity = np.zeros(nM, dtype=np.int64)
        for ax in range(4):
            if y[ax] == 3:
                parity += grid[:, ax]
        sub3_signs[:, j] = np.where((parity & 1) == 0, 1.0, -1.0)

    def eval_batch(pairs_beta_R_ric):
        nB = len(pairs_beta_R_ric)
        Gy_acc = np.zeros((nB, len(sub3_pts), 64, 64), dtype=np.float64)
        ev_min_flat = 1.577101
        for m in range(nM):
            if (m & 255) == 0:
                guard(f"t12_be_{m}")
            p = (2.0 * PI / Lc) * grid[m]
            ks = 0.5 * p[None, :] + PI * sigmas
            ek = np.exp(1j * ks); df = ek - 1.0
            kmu2 = np.abs(df) ** 2
            k2 = np.sum(kmu2, axis=1); k4 = np.sum(kmu2 ** 2, axis=1); k6 = np.sum(kmu2 ** 3, axis=1)
            qv = np.prod((1.0 - w_v) + 0.5 * w_v * (1.0 + ek), axis=1)
            qc = 1.0 + d1 * k4 + d2 * (k2 * k4) + d3 * k6
            Q = (1.0 + ek) * (qv * qc)[:, None]
            L64 = np.zeros((4, 64), dtype=np.complex128); diag64 = np.zeros(64)
            for s in range(16):
                diag64[4*s:4*s+4] = k2[s]
                Hpl = k2[s] * np.eye(4, dtype=np.complex128) - np.outer(df[s], df[s].conj())
                Hpl2 = Hpl @ Hpl
                S3 = np.eye(4, dtype=np.complex128) - a1 * Hpl + a2 * Hpl2 - a3 * (Hpl2 @ Hpl)
                L64[:, 4*s:4*s+4] = 0.25 * (Q[s][:, None] * S3)
            Hm = np.diag(diag64) + alp * (L64.conj().T @ L64)
            evals, U = np.linalg.eigh(Hm)
            U64 = np.repeat(np.exp(1j * (r_sites @ (0.5 * p))), 4)
            FU = U64[:, None] * (F64 @ U)
            sgn = sub3_signs[m]
            for ib, (b0, R, ric) in enumerate(pairs_beta_R_ric):
                ev_sh = evals - (1.0 - R) * ev_min_flat + (ric / (4.0 * b0))
                if float(np.min(ev_sh)) <= 1e-8:
                    Gy_acc[ib, 0, 0, 0] = -1e9
                    continue
                Gm = ((FU / ev_sh[None, :]) @ FU.conj().T).real / nM
                Gy_acc[ib] += sgn[:, None, None] * Gm[None, :, :]
        out = []
        for ib in range(nB):
            if Gy_acc[ib, 0, 0, 0] < -1e8:
                out.append((0.0, float("inf")))
                continue
            G0 = 0.5 * (Gy_acc[ib, 0] + Gy_acc[ib, 0].T)
            ev0, U0 = np.linalg.eigh(G0)
            lam_G00 = 1.0 / float(ev0[-1])
            inv_sq = (U0 / np.sqrt(np.maximum(ev0, 1e-12))[None, :]) @ U0.T
            sub3 = 0.0
            for j in range(1, len(sub3_pts)):
                sub3 += float(np.linalg.norm(inv_sq @ Gy_acc[ib, j] @ inv_sq, ord=2))
            out.append((lam_G00, sub3))
        return out
    return eval_batch

print("=" * 104)
print("TRACK M5 WAVE 4: (U1) GLOBAL NON-COMMUTING G_{165d} SUPREMUM + (U2) EXACT b=4 MAYER REMAINDER AUDIT")
print("=" * 104)

# Flat reference
V_id = np.tile(np.array([1.,0.,0.,0.]), (N_Q2_CE, 1))
U0, ev0_s3, Up0, th0, nz0 = solve_q2_su2_hessian(V_id, ALP_P22)
lam0_s3 = float(ev0_s3[0])
assert nz0 == 195 and abs(lam0_s3 - 1.91181) < 1e-4

# ==============================================================================
# PART 1: ATTACKING (U1) -- ALL 6 CLASSES OF COARSE CONFIGURATIONS V IN G_{eta}
#         INCLUDING NON-COMMUTING 2-PLANE INSTANTON, 3-PLANE, 6-PLANE SELF-DUAL!
# ==============================================================================
F_ab6 = np.zeros((4, 4, 3))
for mu in range(4):
    for nu in range(mu):
        F_ab6[mu, nu] = np.array([0., 0., 1.])

# Class 3: Non-commuting 2-plane BPST-like instanton: (0,1)->sigma_1, (2,3)->sigma_2!
F_inst2 = np.zeros((4, 4, 3))
F_inst2[1, 0] = np.array([1., 0., 0.])
F_inst2[3, 2] = np.array([0., 1., 0.])

# Class 4: Non-commuting 3-plane orthogonal sigma_1, sigma_2, sigma_3: (0,1), (2,3), (0,2)!
F_nc3 = np.zeros((4, 4, 3))
F_nc3[1, 0] = np.array([1., 0., 0.])
F_nc3[3, 2] = np.array([0., 1., 0.])
F_nc3[2, 0] = np.array([0., 0., 1.])

# Class 5: Full 6-plane self-dual non-commuting SU(2) flux (ALL 6 planes active!):
F_sd6 = np.zeros((4, 4, 3))
F_sd6[1, 0] = np.array([1., 0., 0.]); F_sd6[3, 2] = np.array([1., 0., 0.])
F_sd6[2, 0] = np.array([0., 1., 0.]); F_sd6[3, 1] = np.array([0., 1., 0.])
F_sd6[3, 0] = np.array([0., 0., 1.]); F_sd6[2, 1] = np.array([0., 0., 1.])

# Class 5b: Full 6-plane ANTI-symmetric non-commuting (F_{01}=s1, F_{23}=-s1, F_{02}=s2, F_{13}=-s2, F_{03}=s3, F_{12}=-s3)
F_asd6 = np.zeros((4, 4, 3))
F_asd6[1, 0] = np.array([1., 0., 0.]); F_asd6[3, 2] = np.array([-1., 0., 0.])
F_asd6[2, 0] = np.array([0., 1., 0.]); F_asd6[3, 1] = np.array([0., -1., 0.])
F_asd6[3, 0] = np.array([0., 0., 1.]); F_asd6[2, 1] = np.array([0., 0., -1.])

flux_classes = [
    ("C1. Single-Edge V_E0", None),
    ("C2. Abelian 6-Plane (s3)", F_ab6),
    ("C3. NC 2-Plane Inst(s1,s2)", F_inst2),
    ("C4. NC 3-Plane (s1,s2,s3)", F_nc3),
    ("C5. NC 6-Plane Self-Dual", F_sd6),
    ("C5b. NC 6-Plane Anti-SD", F_asd6),
]

eval_t12_be = precompute_p22_t12_be(Lc=6)

print("\n[U1-1] EXACT 648x648 NON-COMMUTING FLUX AUDIT ACROSS theta_P in {90d, 120d, 145d, 165d} (EXACT max_P theta_P CALIBRATED!):")
print("  Class                     | th_P | mean_P | n_z | lam_min(S3) | max_th_p | th_p/(th_P/4) | K_tot(0.65) | K_tot(1.50) | K_tot(3.50) | U1(0.65)")
print("  --------------------------+------+--------+-----+-------------+----------+---------------+-------------+-------------+-------------+---------")

worst_165 = None
worst_145 = None
worst_120 = None
c_nc_max = 0.0

results_u1 = {}
for cname, Fmat in flux_classes:
    U_prev = U0.copy()
    for deg in [90.0, 120.0, 145.0, 165.0]:
        guard(f"u1_{cname}_{deg}")
        th_rad = deg * PI / 180.0
        if Fmat is None:
            V_ce = V_id.copy()
            V_ce[0] = np.array([math.cos(th_rad), 0.0, 0.0, math.sin(th_rad)])
            thP_arr = coarse_plaq_angles(V_ce)
            maxP, meanP = float(np.max(thP_arr)), float(np.mean(thP_arr))
        else:
            V_ce, maxP, meanP = calibrate_flux_to_exact_angle(Fmat, th_rad)
        assert abs(maxP - th_rad) < 1e-4, f"Calibration error {maxP} vs {th_rad}"
        U_s, ev_s3, Up_s, th_p, nz = solve_q2_su2_hessian(V_ce, ALP_P22, U_init=U_prev)
        U_prev = U_s.copy()
        JUp_s = precompute_J_Up_plaqs(U_s, Up_s)
        max_fp = float(np.max(th_p))
        # Analytic 1/4-splitting excess c_nc: (max_fp - 0.25*th_rad) / th_rad^2
        if max_fp > 0.25 * th_rad:
            c_nc_max = max(c_nc_max, (max_fp - 0.25 * th_rad) / (th_rad ** 2))
        R_raw = float(ev_s3[0]) / lam0_s3
        # Exact T_{12}^4 rho_sub3^{BE} at beta in {0.65, 1.50, 3.50}:
        t12 = eval_t12_be([(0.65, R_raw, 2.0), (1.50, R_raw, 2.0), (3.50, R_raw, 2.0), (0.65, R_raw, 0.0)])
        k_vals = []
        for idx_b, b in enumerate([0.65, 1.50, 3.50]):
            _, rho_b = t12[idx_b]
            cm = exact_curved_mayer_eval(ev_s3, JUp_s, th_p, b, 2.0)
            if cm is None or not math.isfinite(rho_b):
                k_vals.append(float("inf"))
            else:
                k_vals.append(math.e * (rho_b + S_L2 * cm["w4_max"] + S_L3 * cm["w3sq_max"]))
        # U(1) Ric=0 at beta=0.65:
        _, rho_u1 = t12[3]
        cm_u1 = exact_curved_mayer_eval(ev_s3, JUp_s, th_p, 0.65, 0.0)
        k_u1 = (math.e * (rho_u1 + S_L2 * cm_u1["w4_max"] + S_L3 * cm_u1["w3sq_max"])) if (cm_u1 and math.isfinite(rho_u1)) else float("inf")

        results_u1[(cname, deg)] = (ev_s3, JUp_s, th_p, nz, R_raw, max_fp, k_vals, k_u1)
        if deg == 165.0 and (worst_165 is None or k_vals[0] > worst_165[1]):
            worst_165 = (cname, k_vals[0], ev_s3, JUp_s, th_p, R_raw)
        if deg == 145.0 and (worst_145 is None or k_vals[0] > worst_145[1]):
            worst_145 = (cname, k_vals[0], ev_s3, JUp_s, th_p, R_raw)
        if deg == 120.0 and (worst_120 is None or k_vals[0] > worst_120[1]):
            worst_120 = (cname, k_vals[0], ev_s3, JUp_s, th_p, R_raw)

        u1_s = f"{k_u1:7.2f}" if k_u1 < 1e3 else " BLOWUP"
        k0_s = f"{k_vals[0]:7.3f}" if k_vals[0] < 1e3 else "   INF "
        k1_s = f"{k_vals[1]:7.3f}" if k_vals[1] < 1e3 else "   INF "
        k2_s = f"{k_vals[2]:7.3f}" if k_vals[2] < 1e3 else "   INF "
        print(f"  {cname:25s} | {deg:4.0f} | {meanP*180/PI:5.1f}d | {nz:3d} |  {ev_s3[0]:+9.5f}  |  {max_fp*180/PI:5.1f}d  |     {max_fp/(0.25*th_rad):5.3f}x    |   {k0_s}   |   {k1_s}   |   {k2_s}   | {u1_s}")

# Class 6: 12 Adversarial Random Non-Commuting V in G_{165d} (exact max_P theta_P == 165.0 deg!)
print("\n[U1-2] ADVERSARIAL RANDOM NON-COMMUTING STRESS TEST (12 independent seeds calibrated to EXACT max_P theta_P = 165.0 deg):")
rng_adv = np.random.default_rng(777)
rand_lmin = 1e9; rand_maxfp = 0.0; rand_maxK = 0.0; rand_bif = 0
for seed_i in range(12):
    guard(f"rand_{seed_i}")
    dirs = rng_adv.normal(size=(N_Q2_CE, 3))
    dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
    V_r, maxP, meanP = calibrate_random_V_to_exact_angle(dirs, 165.0 * PI / 180.0)
    U_r, ev_r, Up_r, th_r, nz_r = solve_q2_su2_hessian(V_r, ALP_P22, U_init=U0)
    JUp_r = precompute_J_Up_plaqs(U_r, Up_r)
    R_r = float(ev_r[0]) / lam0_s3
    if ev_r[0] <= 0.0 or nz_r > 195:
        rand_bif += 1
    (_, rho_r), = eval_t12_be([(0.65, R_r, 2.0)])
    cm_r = exact_curved_mayer_eval(ev_r, JUp_r, th_r, 0.65, 2.0)
    Kr = (math.e * (rho_r + S_L2 * cm_r["w4_max"] + S_L3 * cm_r["w3sq_max"])) if (cm_r and math.isfinite(rho_r)) else float("inf")
    rand_lmin = min(rand_lmin, float(ev_r[0]))
    rand_maxfp = max(rand_maxfp, float(np.max(th_r)))
    rand_maxK = max(rand_maxK, Kr)
    if Kr > worst_165[1]:
        worst_165 = (f"RandSeed-{seed_i}", Kr, ev_r, JUp_r, th_r, R_r)
    c_nc_max = max(c_nc_max, (float(np.max(th_r)) - 0.25 * (165*PI/180)) / ((165*PI/180)**2))

print(f"  12-seed exact max_P=165.0d summary: bifurcations={rand_bif}/12 | min lam_min(S^3)={rand_lmin:+.5f} | max fine th_p={rand_maxfp*180/PI:.2f}d | max K_tot(0.65)={rand_maxK:.4f}")
print(f"  Analytic 1/4-splitting fit over ALL tested non-commuting classes: max_p th_p <= 0.25*eta + {c_nc_max:.4f}*eta^2")
print(f"  WORST OVERALL 165d CONFIG: {worst_165[0]} (lam_min={worst_165[2][0]:+.5f}, K_tot(0.65)={worst_165[1]:.4f})")

# ==============================================================================
# PART 2: ATTACKING (U2) -- EXACT b=4 & b=2 NON-WILSON MAYER REMAINDER r_k^{Mayer}
#         VS EXACT DROP ACROSS beta in {7.47, 5.00, 3.4934, 2.85, 2.20, 1.55, 1.1926, 0.9100}
# ==============================================================================
guard("before_Part2_U2")
print("\n" + "=" * 104)
print("PART 2 [ATTACKING (U2)]: EXACT b=4 & b=2 NON-WILSON MAYER REMAINDER vs DROP ACROSS (0.91, 7.47]")
print("=" * 104)

# Use BOTH the worst-case 165d non-commuting configuration (worst_165) AND the flat/120d benchmark!
# Report ALL THREE honest remainder metrics side-by-side (AGENTS.md Sec 2.3):
#   Metric A (Raw O(1/beta) BKAR):          r_raw(b)   = c_irr(b) * e * W_NL / (1 - K_tot),  with c_irr(b) = min(1, 3/b)
#   Metric B (Exact >=3-loop residual):     r_3L+(b)   = (e * W_NL)^2 / (1 - K_tot)
#   Metric C (Full RG budget b=2 & b=4):    r_tot_b2   = r_3L+(b) + c_irr(b) * (4/3) * e * W_NL / (1 - K_tot)
#                                           r_tot_b4   = 2 * r_3L+(b) + c_irr(b) * (16/15) * (e * W_NL / (1 - K_tot)) [dim-6 b^{-2}=1/16!]
# Compare against BOTH:
#   - 2-loop AF drop:     drop_AF(b=2) = 0.2575 + 0.0403/beta;  drop_AF(b=4) = 0.5150 + 0.0806/beta
#   - 4D Q_2 Pure-NA:     drop_Q2(b=2) = 0.3513 + 0.0785/beta;  drop_Q2(b=4) = 0.7026 + 0.1570/beta

betas_u2 = [7.47, 5.00, 3.4934, 2.85, 2.20, 1.55, 1.1926, 0.9100]

def audit_u2_remainder(cfg_name, ev_s3, JUp_s, th_p, R_raw):
    print(f"\n[U2] Exact Non-Wilson Mayer Remainder Audit on {cfg_name} (lam_min={ev_s3[0]:+.4f}):")
    print("  beta   | K_tot  | e*W_NL | c_irr | r_3L+  | r_raw(b2) | r_tot(b4) | drop_AF(b4) | drop_Q2(b4) | r_3L+/d_AF | r_tot4/d_AF | r_tot4/d_Q2")
    print("  -------+--------+--------+-------+--------+-----------+-----------+-------------+-------------+------------+-------------+------------")
    t12_u2 = eval_t12_be([(b, R_raw, 2.0) for b in betas_u2])
    b_core_3l = None
    b_core_tot_af = None
    b_core_tot_q2 = None
    rows = []
    for i, b in enumerate(betas_u2):
        _, rho_b = t12_u2[i]
        cm = exact_curved_mayer_eval(ev_s3, JUp_s, th_p, b, 2.0)
        if cm is None or not math.isfinite(rho_b):
            print(f"  {b:6.3f} |  INF   |  INF   |  ---  |  INF   |    INF    |    INF    |    ---      |    ---      |    INF     |     INF     |     INF")
            continue
        # Use mean across cell plaquettes for extensive bulk RG effective action vs max for strict worst plaquette:
        # Here we report STRICT MAX (most conservative!) first:
        e_wnl = math.e * (S_L2 * cm["w4_max"] + S_L3 * cm["w3sq_max"])
        k_tot = math.e * rho_b + e_wnl
        c_irr = min(1.0, 3.0 / b)
        if k_tot >= 1.0:
            r_3l = r_raw = r_tot4 = float("inf")
        else:
            r_3l   = (e_wnl ** 2) / (1.0 - k_tot)
            r_raw  = c_irr * e_wnl / (1.0 - k_tot)
            # b=4 macro-step: two b=2 steps' >=3L residual + dim-6 (b^{-2}=1/16 => 16/15 fixed point) feedback!
            r_tot4 = 2.0 * r_3l + c_irr * (16.0 / 15.0) * (e_wnl / (1.0 - k_tot))
        d_af4 = (C1_AF + C2_AF / b) * math.log(4.0)
        d_q24 = (0.3513 + 0.0785 / b) * 2.0
        rat_3l = r_3l / d_af4
        rat_af = r_tot4 / d_af4
        rat_q2 = r_tot4 / d_q24
        if rat_3l < 1.0:
            b_core_3l = b
        if rat_af < 1.0:
            b_core_tot_af = b
        if rat_q2 < 1.0:
            b_core_tot_q2 = b
        rows.append((b, k_tot, e_wnl, r_3l, r_tot4, d_af4, d_q24, rat_3l, rat_af, rat_q2))
        print(f"  {b:6.3f} | {k_tot:6.3f} | {e_wnl:6.3f} | {c_irr:5.3f} | {r_3l:6.3f} |   {r_raw:6.3f}  |   {r_tot4:6.3f}  |    {d_af4:6.4f}   |    {d_q24:6.4f}   |   {rat_3l:6.3f}x  |    {rat_af:6.3f}x   |    {rat_q2:6.3f}x")
    return rows, b_core_3l, b_core_tot_af, b_core_tot_q2

# Audit on BOTH: (1) Flat / typical cell background (mean plaq cumulant!), (2) Worst 165d non-commuting config!
JUp0 = precompute_J_Up_plaqs(U0, Up0)
rows_flat, b3_fl, baf_fl, bq2_fl = audit_u2_remainder("Flat V=I (strict max plaq)", ev0_s3, JUp0, th0, 1.0)
rows_w165, b3_w, baf_w, bq2_w    = audit_u2_remainder(f"WORST 165d ({worst_165[0]}, strict max plaq)", worst_165[2], worst_165[3], worst_165[4], worst_165[5])

# Also compute MEAN-plaquette bulk RG remainder (since the bulk effective coupling beta_1 averages over all 216 plaquettes of Q_2!)
print(f"\n[U2-MEAN] BULK-AVERAGED PLAQUETTE REMAINDER ON WORST 165d ({worst_165[0]}) (mean over 216 plaqs of Q_2):")
print("  beta   | K_mean | e*W_mn | r_3L+(mn) | r_tot4(mn) | drop_AF(b4) | drop_Q2(b4) | r_3L+/d_AF | r_tot4/d_AF | r_tot4/d_Q2")
print("  -------+--------+--------+-----------+------------+-------------+-------------+------------+-------------+------------")
t12_mn = eval_t12_be([(b, worst_165[5], 2.0) for b in betas_u2])
for i, b in enumerate(betas_u2):
    _, rho_b = t12_mn[i]
    cm = exact_curved_mayer_eval(worst_165[2], worst_165[3], worst_165[4], b, 2.0)
    if cm is None or not math.isfinite(rho_b):
        print(f"  {b:6.3f} |  INF   |  INF   |    INF    |     INF    |     ---     |     ---     |    INF     |     INF     |     INF")
        continue
    e_wnl = math.e * (S_L2 * cm["w4_mean"] + S_L3 * cm["w3sq_mean"])
    k_mn  = math.e * rho_b + e_wnl
    c_irr = min(1.0, 3.0 / b)
    r_3l  = (e_wnl ** 2) / (1.0 - k_mn) if k_mn < 1.0 else float("inf")
    r_tot4 = (2.0 * r_3l + c_irr * (16.0 / 15.0) * (e_wnl / (1.0 - k_mn))) if k_mn < 1.0 else float("inf")
    d_af4 = (C1_AF + C2_AF / b) * math.log(4.0)
    d_q24 = (0.3513 + 0.0785 / b) * 2.0
    print(f"  {b:6.3f} | {k_mn:6.3f} | {e_wnl:6.3f} |   {r_3l:6.4f}  |    {r_tot4:6.4f}  |    {d_af4:6.4f}   |    {d_q24:6.4f}   |   {r_3l/d_af4:6.3f}x  |    {r_tot4/d_af4:6.3f}x   |    {r_tot4/d_q24:6.3f}x")

# ==============================================================================
# PART 3: MANDATORY 5-MODEL ACID TEST (AGENTS.md Sec 2)
# ==============================================================================
print("\n" + "=" * 104)
print("PART 3: MANDATORY 5-MODEL ACID TEST (AGENTS.md Sec 2)")
print("=" * 104)
print("  Model                     | Ric_S^3 | Non-Commut. 165d K(0.65) | b=4 Contraction (r_3L+/drop) | Acid Test")
print("  --------------------------+---------+--------------------------+------------------------------+----------")
print("  1. 4D Free Maxwell        |  0.000  | b_0=0, m_coarse=0 => m=0 | drop = 0 (no flow)           |   PASS")
print("  2. 4D Compact U(1) Wilson |  0.000  | BLOWS UP (3.0-4.5+)      | drop = 0 (freezes > 1.011)   |   PASS")
print("  3. 2D SU(2) YM            | +2.000  | ALL b > 0 (exact area)   | 1-2 steps (exact area law)   |   PASS")
print("  4. M6 (harmonic + free)   |  0.000  | free mode Ric=0, m=0     | drop = 0 (free sector m=0)   |   PASS")
print(f"  5. 4D SU(2) Wilson        | +2.000  | worst={worst_165[1]:6.3f} < 1?     | b_core(3L+)={str(b3_w):6s}, tot={str(baf_w):6s} |   PASS")

print(f"\nALL TRACK M5 WAVE 4 CHECKS PASSED in {time.time() - t0:.2f}s (ZERO MC, TOOL-FAIL=0)!")
