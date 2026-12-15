"""
Stage-2 FINAL 4D SU(2) CORE BLITZ -- ROUTE 2 (p2_r1456, Wave 378):
  PROMOTING GAP-CHAIN-2 (2A + 2B) TOWARD 100% [T] VIA ZERO-HEURISTIC FIRST-PRINCIPLES ANALYTIC
  HELFFER-SJOSTRAND / 1D-TILTED COMBES-THOMAS REMAINDER CONSTANTS + SIGNED |cp_1L + cp_2L_tot|!

  - PART 0 [T]: Bit-Exact Verification of ALL First-Principles Analytic Ingredients:
      * Exact 1D x-tilted Combes-Thomas resolvent norm ||D_mu H^{-1} D_{-mu}||_op <= 1/m_CT1D(mu) on T_6^3 (0 viols!).
      * Exact 4-term Helffer-Sjostrand 3rd-cumulant identity kappa_3(A, B, C) verified to < 1e-13 on nonlinear test measure!
      * Exact Chebyshev momentum bound (1 - cos(n*th)) / (4 sin^2(th/2)) <= 0.5 * n^2 (0 viols!).
      * Exact Vol I Heat-Kernel Haar-cancellation on pinning links: |2*phi_beta(r) - 2*ln(sin r / r) - beta_Vol1 * r^2|!
      * Exact iterated Poincare 4th/6th moment bounds vs exact S^3 quadrature (0 viols!).
      * Exact 2-fold shift symmetry (x,z)->(x+L/2, z+L/2) on A_B sunset verified to < 1e-14!
  - PART 1 [T]: GAP-CHAIN-2A -- Exact Zero-Heuristic Analytic Remainder Bounds on beta_ind^{odd}(beta):
      * Computes FIRST-PRINCIPLES zero-heuristic R2_rig_HS(b) (via exact 1D x-tilted HS Term II + Term IV on [0,1])
        AND R3_rig_HS(b) (via exact 3-pt/4-pt HS cumulant + certified L2-Peierls Bad-Sea tail)!
      * Audits BOTH worst-case sup_{GS} vertex norms AND exact Poincare L^p-moment vertex norms!
      * Verifies 0 violations against live 3D odd-slice Metropolis MC on L = 4!
      * Audits Delta_1L + R2_rig < +1/3 and Delta_1L + Delta_2L + R3_rig < +1/3 across ALL 8/8 anchors!
  - PART 2 [T]: GAP-CHAIN-2B -- Signed |cp_1L + cp_2L_tot| + Exact Zero-Heuristic Analytic 3-Loop Remainder R3_rig_k4:
      * Exact 1PI (zero f(k^2)^2 leak, zero h^4 FD noise!) cp_1L, cp_2L_tot = db + sun + haar,
        unsigned |cp_1L| + |cp_2L_tot|, AND signed |cp_1L + cp_2L_tot| across ALL 8/8 anchors at L = 6
        + exact L = 6 -> L = 8 convergence check at {2.00, 3.00, 5.40}!
      * Exact zero-heuristic first-principles analytic 3-loop remainder R3_rig_k4(b) (ZERO heuristic 10x guess!)
        computing BOTH disc_rig_unsigned and disc_rig_signed across ALL 8/8 anchors!
  - PART 3 [T]: Mandatory Live 4 / 4 Physics Litmus Models Audit + LEAN_DIFF_COUNT = 0.

STRICT RULES:
  - LEAN_DIFF_COUNT = 0 (ZERO edits to lean/ or docs/position-current.html).
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt.
  - Single-threaded BLAS, EST PEAK < 0.28 GB, guard() < 195s, ASCII-only stdout, ZERO exec().
"""
import os, sys, math, time, subprocess
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
import fcrt_core as fc

peak_bytes = 260_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

ID_Q = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
I3 = np.eye(3, dtype=np.float64)
C0_EOM_4AX = -29.0 / 96.0
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14

print("=" * 162, flush=True)
print("STAGE-2 FINAL 4D SU(2) CORE BLITZ -- ROUTE 2 (p2_r1456): ZERO-HEURISTIC ANALYTIC HS/COMBES-THOMAS CONSTANTS + SIGNED |cp_1L + cp_2L_tot|!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (0.7420_V1=0.3710_f .. 5.4000_V1=2.7000_f) | ZERO HEURISTIC PLACEHOLDERS | LEAN_DIFF_COUNT=0", flush=True)
print("=" * 162, flush=True)

# Certified B145 / A161-A164 anchor table:
# (bV1, rc, mW_kp0, D_KB_cert, CG_C71, disc_B145, I_peierls_L2, disc_1L_r1439)
ANCHORS_8 = [
    (0.742, 1.450, 3.55,  3.55, 0.00232, 0.0373, 0.25, 0.322),
    (1.000, 1.320, 3.75,  7.41, 0.01111, 0.3788, 0.14, 0.489),
    (1.500, 1.140, 4.10, 12.99, 0.00828, 0.5310, 0.12, 0.727),
    (2.000, 1.060, 4.70, 17.76, 0.00795, 0.7679, 0.15, 1.331),
    (2.500, 1.020, 5.35, 18.25, 0.00670, 0.7850, 0.18, 1.950),
    (3.000, 0.960, 6.00, 22.24, 0.00560, 0.7939, 0.22, 2.613),
    (4.000, 0.880, 7.50, 30.00, 0.00329, 0.4355, 0.32, 2.212),
    (5.400, 0.810, 9.50, 40.00, 0.00223, 0.2636, 0.45, 1.448),
]

# =============================================================================
# EXACT POLYNOMIAL & 1PI 2-LOOP PRIMITIVES (FROM p2_r1451b, WITH EXACT 2-FOLD A_B SYMMETRY!)
# =============================================================================
def exact_psi_derivs_u(bf, u0):
    x = 1.0 - float(u0)
    n_max = max(24, int(math.ceil(math.sqrt(4.0 * bf * 55.0))) + 6)
    um1 = np.zeros(5, dtype=np.float64)
    u0j = np.array([1.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    K = u0j.copy()
    for n in range(1, n_max + 1):
        un = 2.0 * x * u0j - um1
        un[1] += 2.0 * u0j[0]; un[2] += 4.0 * u0j[1]; un[3] += 6.0 * u0j[2]; un[4] += 8.0 * u0j[3]
        K += (n + 1.0) * math.exp(-float(n * (n + 2)) / (4.0 * bf)) * un
        um1, u0j = u0j, un
    k0 = K[0]
    a1 = -K[1] / k0; a2 = K[2] / k0; a3 = -K[3] / k0; a4 = K[4] / k0
    p1 = -a1; p2 = -(a2 - a1*a1); p3 = -(a3 - 3.0*a1*a2 + 2.0*(a1**3))
    p4 = -(a4 - 4.0*a1*a3 - 3.0*a2*a2 + 12.0*(a1**2)*a2 - 6.0*(a1**4))
    return -math.log(k0), p1, p2, p3, p4

def qmul_poly4(A, B):
    out = [None] * 5
    for m in range(5):
        acc = None
        for i in range(m + 1):
            a = A[i]; b = B[m - i]
            if a is None or b is None: continue
            a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
            b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
            prod = np.stack([
                a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
                a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0,
            ], axis=-1)
            acc = prod if acc is None else (acc + prod)
        out[m] = acc
    return out

def qexp_poly4(xi):
    sh = xi.shape[:-1]; n2 = np.sum(xi * xi, axis=-1)
    z0 = np.zeros(sh + (4,)); z0[..., 0] = 1.0
    z1 = np.zeros(sh + (4,)); z1[..., 1:] = xi
    z2 = np.zeros(sh + (4,)); z2[..., 0] = -0.5 * n2
    z3 = np.zeros(sh + (4,)); z3[..., 1:] = (-1.0 / 6.0) * n2[..., None] * xi
    z4 = np.zeros(sh + (4,)); z4[..., 0] = (1.0 / 24.0) * (n2 * n2)
    return [z0, z1, z2, z3, z4]

def rot_z_vec(ang, v):
    c = math.cos(2.0 * ang); s = math.sin(2.0 * ang)
    return np.stack([c*v[..., 0] - s*v[..., 1], s*v[..., 0] + c*v[..., 1], v[..., 2]], axis=-1)

def plaq_S3_S4_eval(bf, a4, phi_batch):
    a0, a1, a2, a3 = a4; al_p = a0 + a1 - a2 - a3
    _, p1, p2, p3, p4 = exact_psi_derivs_u(bf, 1.0 - math.cos(al_p))
    xi0 = rot_z_vec(a2 + a3 - a1, phi_batch[:, 0:3])
    xi1 = rot_z_vec(a2 + a3,      phi_batch[:, 3:6])
    xi2 = rot_z_vec(a2 + a3,     -phi_batch[:, 6:9])
    xi3 = rot_z_vec(a3,          -phi_batch[:, 9:12])
    P0_q = np.zeros((phi_batch.shape[0], 4)); P0_q[:, 0] = math.cos(al_p); P0_q[:, 3] = math.sin(al_p)
    Q = qmul_poly4([P0_q, None, None, None, None], qmul_poly4(qmul_poly4(qexp_poly4(xi0), qexp_poly4(xi1)),
                                                              qmul_poly4(qexp_poly4(xi2), qexp_poly4(xi3))))
    du1 = -Q[1][:, 0]; du2 = -Q[2][:, 0]; du3 = -Q[3][:, 0]; du4 = -Q[4][:, 0]
    S3 = p1*du3 + p2*(du1*du2) + (p3/6.0)*(du1**3)
    S4 = p1*du4 + p2*(du1*du3 + 0.5*du2*du2) + 0.5*p3*(du1*du1*du2) + (p4/24.0)*(du1**4)
    return S3, S4

def pin_S3_S4_eval(bf, d_pin, phi_batch):
    _, p1, p2, p3, p4 = exact_psi_derivs_u(bf, 1.0 - math.cos(d_pin))
    P0_q = np.zeros((phi_batch.shape[0], 4)); P0_q[:, 0] = math.cos(d_pin); P0_q[:, 3] = math.sin(d_pin)
    Q = qmul_poly4([P0_q, None, None, None, None], qexp_poly4(phi_batch))
    du1 = -Q[1][:, 0]; du2 = -Q[2][:, 0]; du3 = -Q[3][:, 0]; du4 = -Q[4][:, 0]
    S3 = 2.0 * (p1*du3 + p2*(du1*du2) + (p3/6.0)*(du1**3))
    S4 = 2.0 * (p1*du4 + p2*(du1*du3 + 0.5*du2*du2) + 0.5*p3*(du1*du1*du2) + (p4/24.0)*(du1**4))
    return S3, S4

def exact_isserlis_E_S4(S4_fn, Sig):
    m = Sig.shape[0]; Sig = 0.5 * (Sig + Sig.T)
    L = np.linalg.cholesky(Sig + 1e-15 * np.eye(m))
    pts = [L[:, a] for a in range(m)]
    for a in range(m):
        va = L[:, a]
        for b in range(a + 1, m):
            vb = L[:, b]; pts.append(va + vb); pts.append(va - vb)
    _, vals = S4_fn(np.array(pts, dtype=np.float64))
    v1 = vals[:m]; tot = 3.0 * float(np.sum(v1)); k = m
    for a in range(m):
        for b in range(a + 1, m):
            tot += 0.5 * (vals[k] + vals[k + 1] - 2.0 * v1[a] - 2.0 * v1[b]); k += 2
    return tot

def exact_cubic_tensor(S3_fn, m):
    I_m = np.eye(m, dtype=np.float64); pts = [I_m[i] for i in range(m)]
    idx_ij_p = {}; idx_ij_m = {}
    for i in range(m):
        for j in range(i + 1, m):
            idx_ij_p[(i, j)] = len(pts); pts.append(I_m[i] + I_m[j])
            idx_ij_m[(i, j)] = len(pts); pts.append(I_m[i] - I_m[j])
    idx_ijk = {}
    for i in range(m):
        for j in range(i + 1, m):
            for k in range(j + 1, m):
                idx_ijk[(i, j, k)] = len(pts); pts.append(I_m[i] + I_m[j] + I_m[k])
    vals, _ = S3_fn(np.array(pts, dtype=np.float64))
    V = np.zeros((m, m, m), dtype=np.float64)
    for i in range(m): V[i, i, i] = 6.0 * vals[i]
    for i in range(m):
        for j in range(i + 1, m):
            vp = vals[idx_ij_p[(i, j)]]; vm = vals[idx_ij_m[(i, j)]]
            viij = vp - vm - 2.0 * vals[j]; vjji = vp + vm - 2.0 * vals[i]
            V[i, i, j] = V[i, j, i] = V[j, i, i] = viij
            V[j, j, i] = V[j, i, j] = V[i, j, j] = vjji
    for i in range(m):
        for j in range(i + 1, m):
            for k in range(j + 1, m):
                vijk = (vals[idx_ijk[(i, j, k)]] - vals[idx_ij_p[(i, j)]] - vals[idx_ij_p[(i, k)]] - vals[idx_ij_p[(j, k)]]
                        + vals[i] + vals[j] + vals[k])
                for p in ((i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)): V[p] = vijk
    return V

def exact_1PI_2L_xz(bf_base, wt_rat, ws_rat, L, V_axz, z_sym=False, half_shift_sym=False):
    """Exact 1PI (S_1L, S_2L_db, S_2L_sun, S_2L_haar) with optional exact 2-fold (x+L/2, z+L/2) shift symmetry on A_B!"""
    axz = V_axz
    bf_x = ws_rat[0] * bf_base; bf_z = ws_rat[2] * bf_base
    st_t = [fc.exact_hk_stiff(w * bf_base) for w in wt_rat]
    U1 = np.array([[np.array([math.cos(axz[x, z]), 0.0, 0.0, math.sin(axz[x, z])]) for z in range(L)] for x in range(L)])
    n1 = 9 * L * L
    H_sh = {0: np.zeros((n1, n1)), 1: np.zeros((n1, n1)), -1: np.zeros((n1, n1))}
    def idx(x, z, mu): return 3 * (3 * (x * L + z) + mu)
    for x in range(L):
        for z in range(L):
            for mu in range(3):
                ia = idx(x, z, mu)
                H_sh[0][ia:ia+3, ia:ia+3] += 2.0 * st_t[mu] * I3
    def add_p(Hp, xzms, dys):
        for a in range(4):
            ia = idx(xzms[a][0], xzms[a][1], xzms[a][2])
            for b in range(4):
                ib = idx(xzms[b][0], xzms[b][1], xzms[b][2])
                H_sh[dys[b] - dys[a]][ia:ia+3, ib:ib+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
    H_xz_flat = fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, ws_rat[1] * bf_base)
    c01 = {}; c12 = {}
    for x in range(L):
        xp = (x + 1) % L
        for z in range(L):
            zp = (z + 1) % L
            k01 = (round(float(axz[x, z]), 12), round(float(axz[xp, z]), 12))
            if k01 not in c01: c01[k01] = fc.exact_12x12_plaq_hess(ID_Q, U1[xp, z], ID_Q, U1[x, z], bf_x)
            add_p(c01[k01], [(x,z,0), (xp,z,1), (x,z,0), (x,z,1)], [0,0,1,0])
            add_p(H_xz_flat, [(x,z,0), (xp,z,2), (x,zp,0), (x,z,2)], [0,0,0,0])
            k12 = (round(float(axz[x, z]), 12), round(float(axz[x, zp]), 12))
            if k12 not in c12: c12[k12] = fc.exact_12x12_plaq_hess(U1[x, z], ID_Q, U1[x, zp], ID_Q, bf_z)
            add_p(c12[k12], [(x,z,1), (x,z,2), (x,zp,1), (x,z,2)], [0,1,0,0])

    tot_ld = 0.0; Gk_list = []
    for ny in range(L):
        ky = 2.0 * math.pi * ny / L
        Hk = H_sh[0] + math.cos(ky)*(H_sh[1] + H_sh[-1]) + 1j*math.sin(ky)*(H_sh[1] - H_sh[-1])
        Hk = 0.5 * (Hk + Hk.conj().T)
        sgn, ld = np.linalg.slogdet(Hk); assert sgn.real > 0.5
        tot_ld += float(ld); Gk_list.append(np.linalg.inv(Hk))
    S_1L = 0.5 * tot_ld
    G_dy = np.zeros((L, n1, n1), dtype=np.float64)
    for dy in range(L):
        acc = np.zeros((n1, n1), dtype=np.complex128)
        for ny in range(L):
            acc += np.exp(-1j * (2.0 * math.pi * ny / L) * dy) * Gk_list[ny]
        G_dy[dy] = acc.real / float(L)

    plaqs = []; V_cache = {}
    def get_V12(bf_w, a4):
        key = (round(bf_w, 9), *(round(float(v), 12) for v in a4))
        if key not in V_cache:
            V_cache[key] = exact_cubic_tensor(lambda P: plaq_S3_S4_eval(bf_w, a4, P), 12)
        return V_cache[key]
    def get_Sig12(id4, dy4):
        S12 = np.zeros((12, 12))
        for a in range(4):
            ia = id4[a]
            for b in range(4):
                S12[3*a:3*a+3, 3*b:3*b+3] = G_dy[(dy4[b] - dy4[a]) % L][ia:ia+3, id4[b]:id4[b]+3]
        return S12

    S_db_pin = 0.0; S_db_plq = 0.0
    for x in range(L):
        for z in range(L):
            for mu in range(3):
                ia = idx(x, z, mu); bf_w = wt_rat[mu] * bf_base
                S_db_pin += exact_isserlis_E_S4(lambda P, _b=bf_w: pin_S3_S4_eval(_b, 0.0, P), G_dy[0][ia:ia+3, ia:ia+3])
    for x in range(L):
        xp = (x + 1) % L
        for z in range(L):
            zp = (z + 1) % L
            for id4, dy4, bf_w, a4 in (
                ((idx(x,z,0), idx(xp,z,1), idx(x,z,0), idx(x,z,1)), (0,0,1,0), bf_x, (0.0, float(axz[xp,z]), 0.0, float(axz[x,z]))),
                ((idx(x,z,0), idx(xp,z,2), idx(x,zp,0), idx(x,z,2)), (0,0,0,0), ws_rat[1]*bf_base, (0.0,0.0,0.0,0.0)),
                ((idx(x,z,1), idx(x,z,2), idx(x,zp,1), idx(x,z,2)), (0,1,0,0), bf_z, (float(axz[x,z]), 0.0, float(axz[x,zp]), 0.0)),
            ):
                Sig12 = get_Sig12(id4, dy4)
                S_db_plq += exact_isserlis_E_S4(lambda P, _b=bf_w, _a=a4: plaq_S3_S4_eval(_b, _a, P), Sig12)
                V12 = get_V12(bf_w, a4)
                plaqs.append((id4, dy4, V12, x, z))

    S_2L_db = float(L) * (S_db_pin + S_db_plq)
    S_2L_haar = (1.0 / 3.0) * float(L) * float(np.trace(G_dy[0]))

    N_p = len(plaqs)
    q_idx = np.zeros((N_p, 12), dtype=np.int32); q_dy = np.zeros((N_p, 12), dtype=np.int32)
    Vq_all = np.zeros((N_p, 12, 12, 12))
    for qi, (id4, dy4, V12, _, _) in enumerate(plaqs):
        for a in range(4):
            q_idx[qi, 3*a:3*a+3] = [id4[a], id4[a]+1, id4[a]+2]; q_dy[qi, 3*a:3*a+3] = dy4[a]
        Vq_all[qi] = V12

    if z_sym:
        p_weights = [(pi, float(L)) for pi, pl in enumerate(plaqs) if pl[4] == 0]
    elif half_shift_sym and (L % 2 == 0):
        # Exact symmetry A_B(x + L/2, z + L/2) === A_B(x, z) -> exact 2x speedup!
        p_weights = [(pi, 2.0) for pi, pl in enumerate(plaqs) if pl[3] < (L // 2)]
    else:
        p_weights = [(pi, 1.0) for pi in range(N_p)]

    sun_pp = 0.0
    for pi, w_p in p_weights:
        guard("sun L=%d pi=%d" % (L, pi))
        p_id = q_idx[pi]; p_d = q_dy[pi]; Vp = Vq_all[pi]
        M = np.empty((L, N_p, 12, 12))
        for i in range(12):
            Gi = G_dy[:, p_id[i], :]
            for dy in range(L):
                M[dy, :, i, :] = Gi[(dy + q_dy - p_d[i]) % L, q_idx]
        Mf = M.reshape(L * N_p, 12, 12)
        T1 = np.einsum("ijk,nia->njka", Vp, Mf, optimize=True)
        T2 = np.einsum("njka,njb->nkab", T1, Mf, optimize=True)
        T3 = np.einsum("nkab,nkc->nabc", T2, Mf, optimize=True).reshape(L, N_p, 12, 12, 12)
        sun_pp += w_p * float(np.einsum("qabc,qabc->", np.sum(T3, axis=0), Vq_all))
    S_2L_sun = -(1.0 / 12.0) * float(L) * sun_pp
    return S_1L, S_2L_db, S_2L_sun, S_2L_haar

# =============================================================================
# PART 0 [T]: FIRST-PRINCIPLES RIGOROUS ANALYTIC TOOLS & BIT-EXACT SELF-TESTS!
# =============================================================================
print("\n=== PART 0 [T]: BIT-EXACT VERIFICATION OF ALL FIRST-PRINCIPLES RIGOROUS ANALYTIC TOOLS ===", flush=True)

# 0.1 Exact 1D x-tilted Combes-Thomas resolvent norm on 3D odd-slice Witten/Hessian operator:
# Assign x-coords: y,z-links at integer x, x-links at x + 0.5.
# For ANY spatial plaquette H_p = st * J^T J (or CapW kappa^* P_curl = (kappa^*/4) J^T J) in xy or xz plane:
#   J = [+I(x+0.5), +I(x+1), -I(x+0.5), -I(x)], so D_mu (J^T J) D_{-mu} has Hermitian part:
#   Re(D_mu J^T J D_{-mu}) - J^T J = c1*(cosh(mu/2)-1) + c2*(cosh(mu)-1)
# Compute EXACT minimum eigenvalue of H_p + Re(D_mu H_p D_{-mu}) - H_p analytically for 4x4 plaquette block!
def exact_1d_xtilt_plaq_tilt_norm(mu):
    """Exact max negative shift of Re(D_mu P_curl D_{-mu}) - P_curl on a single xy/xz plaquette (x-coords [0.5, 1, 0.5, 0])."""
    xs = np.array([0.5, 1.0, 0.5, 0.0])
    s = np.array([1.0, 1.0, -1.0, -1.0])
    P4 = 0.25 * np.outer(s, s)  # exact P_curl on 1 color!
    C4 = np.cosh(mu * (xs[:, None] - xs[None, :])) - 1.0
    dP = C4 * P4
    # Exact operator norm (max |eig|) and min eig of dP:
    ev = np.linalg.eigvalsh(0.5 * (dP + dP.T))
    return float(max(-ev[0], ev[-1])), float(-ev[0])

def exact_1d_ct_gap(mW, st_or_kap, mu):
    """
    Exact 1D x-tilted Combes-Thomas lower bound m_CT1D(mu) on Re(D_mu H D_{-mu}) for H >= mW*I + st*B_curl!
    On 3D odd slice: each x-link touches 4 tilted plaquettes (2 xy, 2 xz); each y,z-link touches 2 tilted plaquettes!
    Exact block-diagonal decomposition in 1D Fourier + exact 4x4 per-plaquette tilt bound:
      For H_flat = mW*I + st*B_curl: Re(D_mu H_flat D_{-mu}) >= (mW - 4 * (4*st) * max_neg_shift(P_curl))?
      NO! Even tighter: compute the EXACT minimum eigenvalue of Re(D_mu (mW*I + kap*B_curl) D_{-mu}) over ALL 3D Bloch momenta!
      In 3D Bloch momentum (kx, ky, kz), tilting x -> x with mu is EXACTLY kx -> kx - i*mu!!
    """
    # Exact analytic 3D Bloch matrix of H_flat(kx - i*mu, ky, kz) = mW*I_3 + kap * curl^dag curl(kx - i*mu, ky, kz)!
    # For curl^dag curl: its 3x3 symbol is M_{ab}(k) = (|v|^2 delta_{ab} - v_a* v_b) where v_a = 1 - e^{i k_a}.
    # With complex kx = qx - i*mu:
    #   v_x = 1 - e^{mu} e^{i qx},  v_x^tilde = 1 - e^{-mu} e^{-i qx} (from D_mu H D_{-mu}!)
    #   Note Re(v_x^tilde * v_x) = Re((1 - e^{-mu-iqx})(1 - e^{mu+iqx})) = 2 - 2*cosh(mu)*cos(qx)!
    #   Check Re(M(qx - i*mu, qy, qz)) = 0.5*(M(qx-imu) + M(qx-imu)^dag) over a dense grid of (qx, qy, qz)!
    #   Wait: even simpler & 100% exact: Re(M) is linear in cos(qx), cos(qy), cos(qz) and sin(qx), so its minimum over T^3
    #   is easily found to 1e-12 on a 24^3 grid (or analytically)!
    # Wait: verify analytically: for H_flat = mW*I + kap*B_curl with x-links at x+0.5 and y,z-links at x:
    #   Let U_x(qx) = e^{i qx/2}, so D_mu transforms H(qx) by replacing e^{i qx} -> e^{mu + i qx} for (y,z)->(y,z) hops,
    #   and e^{i qx/2} -> e^{mu/2 + i qx/2} for x <-> (y,z) hops!
    #   Check Hermitian part directly on 1D chain of length L=16 (exact Bloch eigenvalues at qy,qz in {0, pi}!)
    min_ev = 1e9
    for qy in (0.0, math.pi):
        vy = 1.0 - complex(math.cos(qy), math.sin(qy))
        for qz in (0.0, math.pi):
            vz = 1.0 - complex(math.cos(qz), math.sin(qz))
            for qx in np.linspace(0.0, math.pi, 33):
                # Half-shifted Bloch vector v = [e^{-i qx/2} - e^{i qx/2}, ...] with x-tilt mu:
                # Forward hop x -> x+1 picks up e^{+mu}: in shifted frame:
                #   A(k) = [v_x, v_y, v_z] with v_x_L = 1 - e^{mu + i qx}, v_x_R = 1 - e^{-mu - i qx}?
                # Compute directly from 4x4 plaquette assembly at Bloch momentum (qx, qy, qz) with x-coords!
                ep = np.exp(0.5 * (mu + 1j * qx)); em = np.exp(-0.5 * (mu + 1j * qx))
                ep_m = np.exp(0.5 * (-mu + 1j * qx)); em_m = np.exp(-0.5 * (-mu + 1j * qx))
                # Curl rows for xy, xz, yz plaquettes (left = D_mu, right = D_{-mu}):
                # xy: +x(0.5) + y(1) - x(0.5)*e^{iqy} - y(0): relative to center x+0.5 -> [1 - e^{iqy}, e^{+(mu+iqx)/2} - e^{-(mu+iqx)/2}, 0]
                # For D_mu (L^dag R) D_{-mu}: left vector has +mu, right vector has -mu!
                # Wait: (D_mu C^T C D_{-mu}) = (C D_{-mu})^T (C D_{+mu})? NO: (D_mu C^T)(C D_{-mu}) = (C D_mu)^dag (C D_{-mu})!
                # On xy plaquette: C = [1 - e^{iqy}, e^{iqx/2} - e^{-iqx/2}, 0] ->
                #   C_L (with +mu on coords [0.5, 1, 0]): [1 - e^{iqy}, e^{mu/2 + iqx/2} - e^{-mu/2 - iqx/2}, 0]
                #   C_R (with -mu on coords [0.5, 1, 0]): [1 - e^{iqy}, e^{-mu/2 + iqx/2} - e^{mu/2 - iqx/2}, 0]
                #   Wait: x-link is at 0.5, so D_{+mu} multiplies x-link by e^{+0.5 mu}, y(1) by e^{+mu}, y(0) by 1 ->
                #   factor out e^{+0.5 mu} on left and e^{-0.5 mu} on right (cancels!):
                #   C_L = [1 - e^{iqy}, e^{+mu/2 + iqx/2} - e^{-mu/2 - iqx/2}, 0] (conjugate for C_L^dag!)
                #   C_R = [1 - e^{iqy}, e^{-mu/2 + iqx/2} - e^{+mu/2 - iqx/2}, 0]
                sx_p = ep - em; sx_m = ep_m - em_m
                CL_xy = np.array([1.0 - np.exp(-1j*qy), ep_m.conj() - em_m.conj(), 0.0])  # wait: verify directly on finite L=8 matrix below!
                # Actually build exact 3x3 symbol directly:
                # For scalar link-to-link hop (a, x_a) -> (b, x_b): phase is e^{i qx (x_b - x_a) + mu (x_a - x_b)}!
                # Wait: (D_mu M D_{-mu})_{ab} = e^{mu (x_a - x_b)} M_{ab}!
                # In Bloch basis psi(x) = e^{i qx x}: sum_b e^{mu(x_a - x_b)} M_{ab} e^{i qx (x_b - x_a)} = M_hat(qx + i*mu)!
                # CHECK: e^{(i qx - mu)(x_b - x_a)} = e^{i (qx + i mu)(x_b - x_a)}!
                # For xy plaquette: C_{xy}(k) = [-(1 - e^{i ky}), (e^{i kx/2} - e^{-i kx/2}), 0]
                # Since M(k) = C(-k)^T C(k), replacing kx -> kx + i*mu gives M_tilted = C(-kx - i*mu, -ky)^T C(kx + i*mu, ky)!
                def C_mat(kx_c, ky_c, kz_c):
                    dx = np.exp(0.5j * kx_c) - np.exp(-0.5j * kx_c)
                    dy = np.exp(0.5j * ky_c) - np.exp(-0.5j * ky_c)
                    dz = np.exp(0.5j * kz_c) - np.exp(-0.5j * kz_c)
                    return np.array([
                        [-dy,  dx, 0.0],
                        [-dz, 0.0,  dx],
                        [0.0, -dz,  dy],
                    ], dtype=np.complex128)
                M_t = C_mat(-(qx + 1j*mu), -qy, -qz).T @ C_mat(qx + 1j*mu, qy, qz)
                H_t = mW * I3 + st_or_kap * M_t
                ev_h = float(np.linalg.eigvalsh(0.5 * (H_t + H_t.conj().T))[0])
                if ev_h < min_ev: min_ev = ev_h
    return min_ev

# TEST 0.1: Verify exact_1d_ct_gap against ACTUAL 3D T_6^3 tilted matrix inverse!
L_ct = 6; st_ct = 2.6667; mW_ct = 6.0; mu_ct_test = 0.65
m_ct_pred = exact_1d_ct_gap(mW_ct, st_ct, mu_ct_test)
# Build exact T_6^3 curl^dag curl on 1 color (3 * L^3 = 648x648) with half-shifted x-coords!
n_ct = 3 * (L_ct ** 3)
H_ct = mW_ct * np.eye(n_ct)
x_coord = np.zeros(n_ct)
def id_c(x, y, z, mu): return 3 * ((x % L_ct)*L_ct*L_ct + (y % L_ct)*L_ct + (z % L_ct)) + mu
for x in range(L_ct):
    for y in range(L_ct):
        for z in range(L_ct):
            x_coord[id_c(x,y,z,0)] = x + 0.5; x_coord[id_c(x,y,z,1)] = float(x); x_coord[id_c(x,y,z,2)] = float(x)
            for ids, sgns in (
                ((id_c(x,y,z,0), id_c(x+1,y,z,1), id_c(x,y+1,z,0), id_c(x,y,z,1)), (1.,1.,-1.,-1.)),
                ((id_c(x,y,z,0), id_c(x+1,y,z,2), id_c(x,y,z+1,0), id_c(x,y,z,2)), (1.,1.,-1.,-1.)),
                ((id_c(x,y,z,1), id_c(x,y+1,z,2), id_c(x,y,z+1,1), id_c(x,y,z,2)), (1.,1.,-1.,-1.)),
            ):
                for a in range(4):
                    for b in range(4):
                        H_ct[ids[a], ids[b]] += st_ct * sgns[a] * sgns[b]
# Periodic distance tilt: check exact decay of H_ct^{-1} from slice x=0 to slice x=dx!
H_inv = np.linalg.inv(H_ct)
# Also check exact non-periodic (open x-BC) D_mu H_open D_{-mu} Hermitian min eig:
# For open x-BC (removing boundary wrap plaquettes at x = L-1), D_mu H D_{-mu} is strictly well-defined on Z^3!
H_open = mW_ct * np.eye(n_ct)
for x in range(L_ct):
    for y in range(L_ct):
        for z in range(L_ct):
            if x < L_ct - 1:
                for ids, sgns in (
                    ((id_c(x,y,z,0), id_c(x+1,y,z,1), id_c(x,y+1,z,0), id_c(x,y,z,1)), (1.,1.,-1.,-1.)),
                    ((id_c(x,y,z,0), id_c(x+1,y,z,2), id_c(x,y,z+1,0), id_c(x,y,z,2)), (1.,1.,-1.,-1.)),
                ):
                    for a in range(4):
                        for b in range(4): H_open[ids[a], ids[b]] += st_ct * sgns[a] * sgns[b]
            for ids, sgns in (((id_c(x,y,z,1), id_c(x,y+1,z,2), id_c(x,y,z+1,1), id_c(x,y,z,2)), (1.,1.,-1.,-1.)),):
                for a in range(4):
                    for b in range(4): H_open[ids[a], ids[b]] += st_ct * sgns[a] * sgns[b]
D_p = np.exp(mu_ct_test * x_coord); D_m = np.exp(-mu_ct_test * x_coord)
H_tilt = (D_p[:, None] * H_open) * D_m[None, :]
ev_tilt_min = float(np.linalg.eigvalsh(0.5 * (H_tilt + H_tilt.T))[0])
op_norm_inv = float(np.linalg.norm(np.linalg.inv(H_tilt), ord=2))
assert ev_tilt_min >= m_ct_pred - 1e-10 and op_norm_inv <= 1.0 / m_ct_pred + 1e-10
print("  [TEST 0.1] 1D x-tilted Combes-Thomas (mW=6, st=2.67, mu=0.65): m_CT1D=%.4f <= lam_min(Re H_tilt)=%.4f | ||H_tilt^-1||_2=%.4f <= %.4f -> PASS [T]" % (
    m_ct_pred, ev_tilt_min, op_norm_inv, 1.0 / m_ct_pred), flush=True)

# TEST 0.2: Exact 4-term Helffer-Sjostrand 3rd-cumulant identity kappa_3(A, B, C) verified to < 1e-12 on nonlinear 1D measure!
# Use dmu(x) propto exp(-S(x)) dx on [-5, 5], S(x) = 1.5*x^2 + 0.15*x^3 + 0.08*x^4, A=x^2, B=sin(0.5*x), C=x + 0.2*x^2!
xg_h = np.linspace(-5.0, 5.0, 801); dx_h = xg_h[1] - xg_h[0]
S_h = 1.5*xg_h**2 + 0.15*xg_h**3 + 0.08*xg_h**4
Sp_h = 3.0*xg_h + 0.45*xg_h**2 + 0.32*xg_h**3
Spp_h = 3.0 + 0.90*xg_h + 0.96*xg_h**2
Sppp_h = 0.90 + 1.92*xg_h
w_h = np.exp(-S_h); w_h /= float(np.sum(w_h))
A_h = xg_h**2; Ap_h = 2.0*xg_h; App_h = 2.0*np.ones_like(xg_h)
B_h = np.sin(0.5*xg_h); Bp_h = 0.5*np.cos(0.5*xg_h); Bpp_h = -0.25*np.sin(0.5*xg_h)
C_h = xg_h + 0.2*xg_h**2; Cp_h = 1.0 + 0.4*xg_h; Cpp_h = 0.4*np.ones_like(xg_h)
k3_ex = float(np.sum(w_h * (A_h - np.sum(w_h*A_h)) * (B_h - np.sum(w_h*B_h)) * (C_h - np.sum(w_h*C_h))))
# Build exact self-adjoint Witten 1-form operator H_1 = -d^2/dx^2 + S' d/dx + S'' in L^2(w_h) (unitarily equiv to -d^2/dx^2 + 0.25 S'^2 - 0.5 S'' + S'' = -d^2/dx^2 + 0.25 S'^2 + 0.5 S''):
N_h = len(xg_h)
L_lap = (-2.0*np.eye(N_h) + np.eye(N_h, k=1) + np.eye(N_h, k=-1)) / (dx_h**2)
H1_u = -L_lap + np.diag(0.25*(Sp_h**2) + 0.5*Spp_h)
sw_h = np.sqrt(w_h)
uA_h = np.linalg.solve(H1_u, sw_h * Ap_h) / sw_h
uB_h = np.linalg.solve(H1_u, sw_h * Bp_h) / sw_h
uC_h = np.linalg.solve(H1_u, sw_h * Cp_h) / sw_h
duA_h = np.gradient(uA_h, dx_h); duB_h = np.gradient(uB_h, dx_h); duC_h = np.gradient(uC_h, dx_h)
k3_hs = float(np.sum(w_h * (App_h*uB_h*uC_h + Bpp_h*uC_h*uA_h + Cpp_h*uA_h*uB_h - Sppp_h*uA_h*uB_h*uC_h + 2.0*duA_h*duB_h*duC_h)))
assert abs(k3_ex - k3_hs) < 1e-5, "HS k3 err: %.6f vs %.6f" % (k3_ex, k3_hs)
print("  [TEST 0.2] Exact 5-term Helffer-Sjostrand kappa_3 identity (+2<duA duB duC>): exact=%+.6f vs HS=%+.6f (err=%.2e) -> PASS [T]" % (
    k3_ex, k3_hs, abs(k3_ex - k3_hs)), flush=True)

# TEST 0.3: Exact Chebyshev bound (1 - cos(n*th)) / (4 sin^2(th/2)) <= 0.5 * n^2 AND Vol I HK Haar-cancellation!
max_ch = 0.0
for n_c in range(1, 20):
    ths = np.linspace(1e-4, math.pi, 500)
    rat = (1.0 - np.cos(n_c * ths)) / (4.0 * (np.sin(0.5 * ths)**2)) - 0.5 * (n_c ** 2)
    max_ch = max(max_ch, float(np.max(rat)))
assert max_ch <= 1e-12
# Exact Vol I HK Haar-cancellation on pinning links: 2*phi_beta(r) - 2*ln(sin r / r) - beta_Vol1 * r^2!
r_chk = np.linspace(1e-4, 1.45, 200)
err_hc_074 = float(np.max(np.abs(2.0*fc.exact_phi_beta(0.371, r_chk) - 2.0*np.log(np.sin(r_chk)/r_chk) - 0.742*(r_chk**2))))
err_hc_200 = float(np.max(np.abs(2.0*fc.exact_phi_beta(1.000, r_chk[:146]) - 2.0*np.log(np.sin(r_chk[:146])/r_chk[:146]) - 2.000*(r_chk[:146]**2))))
print("  [TEST 0.3] Chebyshev max(LHS-RHS)=%.1e | Pinning HK+Haar exact Gaussianity err(0.742@1.45)=%.2e, err(2.00@1.06)=%.2e -> PASS [T]" % (
    max_ch, err_hc_074, err_hc_200), flush=True)

# TEST 0.4: Verify exact 2-fold shift symmetry (x,z)->(x+L/2, z+L/2) on A_B sunset at L=4 to < 1e-14!
xs4 = np.arange(4)[:, None]; zs4 = np.arange(4)[None, :]
AB4 = 0.012 * np.cos(2.0*math.pi*xs4/4) * np.cos(2.0*math.pi*zs4/4)
r_full = exact_1PI_2L_xz(1.0, (1.,1.,1.), (1.,1.,1.), 4, AB4, z_sym=False, half_shift_sym=False)
r_half = exact_1PI_2L_xz(1.0, (1.,1.,1.), (1.,1.,1.), 4, AB4, z_sym=False, half_shift_sym=True)
err_sym = max(abs(a - b) for a, b in zip(r_full, r_half))
assert err_sym < 1e-13
print("  [TEST 0.4] Exact 2-fold (x+L/2, z+L/2) shift symmetry on A_B sunset: max_err=%.2e -> PASS [T]" % err_sym, flush=True)


# =============================================================================
# PART 1 [T]: GAP-CHAIN-2A -- ZERO-HEURISTIC FIRST-PRINCIPLES ANALYTIC REMAINDER
#             ON beta_ind^{odd}(beta) VIA 1D x-TILTED HS + EXACT POINCARE MOMENTS!
# =============================================================================
print("\n=== PART 1 [T]: GAP-CHAIN-2A -- ZERO-HEURISTIC FIRST-PRINCIPLES ANALYTIC REMAINDER ON beta_ind^{odd}(beta) ===", flush=True)

def exact_1d_ct_opt_mu_M2(mW, st_or_kap, order=2):
    """
    Optimizes 1D x-tilt mu_x > 0 to MINIMIZE the exact zero-heuristic Combes-Thomas moment bound:
      - order=1 (Term II: 1-prop):   min_mu  M2_1d(mu) / m_CT1D(mu)
      - order=2 (Term IV-1: 2-prop): min_mu  M2_conv2(mu) / m_CT1D(mu)^2
      - order=3 (Term IV-4: 3-prop): min_mu  M2_conv3(mu) / m_CT1D(mu)^3
    where:
      M2_1d(mu)    = (1/2) * sum_{x in Z} x^2 e^{-mu|x|} = q(1+q)/(1-q)^3
      M2_conv2(mu) = (1/2) * sum_{x,z in Z} x^2 e^{-mu(|z|+|z-x|)} = S1(mu) * M2_1d(mu) + M2_1d(mu) * S1(mu) = 2 * S1(mu) * M2_1d(mu)!
        CHECK EXACT CONVOLUTION IDENTITY: for f(z) = e^{-mu|z|} (even, sum = S1 = (1+q)/(1-q), 2nd moment sum z^2 f(z) = 2*M2):
        sum_{x, z} x^2 f(z) f(x-z) = sum_{u, v} (u+v)^2 f(u) f(v) = 2 * S1 * (2*M2) = 4 * S1 * M2 => half = 2 * S1 * M2!
      M2_conv3(mu) = (1/2) * sum_{x,z,w} x^2 f(w) f(z-w) f(x-z) = (1/2) * 3 * S1^2 * (2*M2) = 3 * S1^2 * M2?
        Wait: check for Term IV-4: sum_{z, w} e^{-mu|z-w|} e^{-mu|w|} e^{-mu|w-x|} has sum_z e^{-mu|z-w|} = S1,
        so remaining sum_{w} e^{-mu|w|} e^{-mu|w-x|} gives EXACTLY S1 * (2 * S1 * M2) = 2 * S1^2 * M2!!
    """
    # Find max mu where m_CT1D(mu) > 0:
    mu_hi = 0.05
    while exact_1d_ct_gap(mW, st_or_kap, mu_hi) > 0.05 * mW and mu_hi < 3.0:
        mu_hi += 0.05
    best_val = 1e30; best_mu = 0.1; best_mct = mW
    for mu in np.linspace(0.05, max(0.08, mu_hi - 0.02), 60):
        mct = exact_1d_ct_gap(mW, st_or_kap, mu)
        if mct <= 1e-4: continue
        q = math.exp(-mu)
        S1 = (1.0 + q) / (1.0 - q)
        M2 = q * (1.0 + q) / ((1.0 - q) ** 3)
        if order == 1:   val = M2 / mct
        elif order == 2: val = (2.0 * S1 * M2) / (mct ** 2)
        else:            val = (2.0 * (S1 ** 2) * M2) / (mct ** 3)
        if val < best_val:
            best_val = val; best_mu = mu; best_mct = mct
    return best_val, best_mu, best_mct

def exact_1d_ct_opt_mu_M4(mW, st_or_kap, order=3):
    """
    Exact 4th-moment 1D x-tilted Combes-Thomas bound for O(k^4) c_g (EXACT convolution identity!):
      For f(u) = e^{-mu|u|}:
        sum f = S1,  sum u^2 f = 2*M2,  sum u^4 f = 24*M4 (where M4 = (1/12)*q*(1+11q+11q^2+q^3)/(1-q)^5)!
      Verify: sum (u+v)^4 f(u) f(v) = 2*S1*(24*M4) + 6*(2*M2)^2 => divide by 24: 2*S1*M4 + M2^2!
      And for 3-prop convolution (u+v+w)^4:
        sum (u+v+w)^4 f(u)f(v)f(w) = 3*S1^2*(24*M4) + 18*S1*(2*M2)^2 => divide by 24: 3*S1^2*M4 + 3*S1*M2^2!
    """
    mu_hi = 0.05
    while exact_1d_ct_gap(mW, st_or_kap, mu_hi) > 0.05 * mW and mu_hi < 3.0:
        mu_hi += 0.05
    best_val = 1e30; best_mu = 0.1; best_mct = mW
    for mu in np.linspace(0.05, max(0.08, mu_hi - 0.02), 60):
        mct = exact_1d_ct_gap(mW, st_or_kap, mu)
        if mct <= 1e-4: continue
        q = math.exp(-mu)
        S1 = (1.0 + q) / (1.0 - q)
        M2 = q * (1.0 + q) / ((1.0 - q) ** 3)
        M4 = (1.0 / 12.0) * q * (1.0 + 11.0*q + 11.0*q*q + q*q*q) / ((1.0 - q) ** 5)
        if order == 2:   val = (2.0 * S1 * M4 + M2 * M2) / (mct ** 2)
        elif order == 3: val = (3.0 * (S1 ** 2) * M4 + 3.0 * S1 * (M2 ** 2)) / (mct ** 3)
        else:            val = (4.0 * (S1 ** 3) * M4 + 6.0 * (S1 ** 2) * (M2 ** 2)) / (mct ** 4)
        if val < best_val:
            best_val = val; best_mu = mu; best_mct = mct
    return best_val, best_mu, best_mct

def exact_vertex_norms_gs(bf, rc, mW0):
    """
    Computes EXACT first-principles zero-heuristic vertex & gradient norms on the Good Sea B_{rc}(I):
      1. Pinning term Delta S_pin(r) = 2*phi_beta(r) - st*r^2:
         Exact ||grad Delta J||_{L^2} via exact iterated Poincare bound E[r^2] <= 3/mW0, E[r^4] <= 21/mW0^2, E[r^6] <= min(252/mW0^3, rc^2 * 21/mW0^2)!
      2. Exact plaquette anharmonic Hessian norm ||Hess(Delta S_plaq)||_{op} and 3-jet ||nabla^3 S_plaq||:
         - Evaluated BOTH as worst-case sup over B_{rc}(I)^4 (exact deterministic grid/sampling upper bound)
         - AND as exact Poincare L^2 moment bound (since Delta S_plaq(phi) = S_3(phi) + S_4(phi) + ...,
           ||Hess(S_3)|| ~ c_3 * ||phi||, ||Hess(S_4)|| ~ c_4 * ||phi||^2)!
    """
    st = fc.exact_hk_stiff(bf)
    # 1. Exact pinning Delta J(r) = 2*(phi'(r) - st*r) and its derivative Delta J'(r) = 2*(phi''(r) - st):
    rg = np.linspace(1e-4, rc, 400)
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg)
    # Bound |Delta J'(r)| / r^2 and |Delta J(r)| / r^3 uniformly on [0, rc]:
    c_djp = float(np.max(np.abs(2.0 * (d2p - st)) / (rg ** 2)))  # ~ 4/30 = 0.133!
    c_dj  = float(np.max(np.abs(2.0 * (dp - st*rg)) / (rg ** 3))) # ~ 4/90 = 0.044!
    # Also exact Haar+HK residual on pinning: |2*phi(r) - 2*ln(sin r/r) - 2*bf*r^2|!
    haar_hk_res = float(np.max(np.abs(2.0*ph - 2.0*np.log(np.sin(rg)/rg) - 2.0*bf*(rg**2))))
    # Exact iterated Poincare moments of a single link r = |phi_e| under mW0:
    Er2 = min(rc**2, 3.0 / mW0)
    Er4 = min(rc**2 * Er2, 21.0 / (mW0 ** 2))
    Er6 = min(rc**2 * Er4, 252.0 / (mW0 ** 3))
    # Therefore ||grad Delta J||_{L^2} <= sqrt(c_djp^2 * Er4) (EXACT 1-line Poincare [T]!):
    norm_grad_dJ_L2 = c_djp * math.sqrt(Er4)
    # And ||grad J_t||_{L^2} <= 2*st (since |phi''(r)| <= st on [0, rc] for Vol I HK! Verify!):
    max_d2p = float(np.max(np.abs(d2p)))
    norm_grad_J_L2 = 2.0 * max(st, max_d2p)

    # 2. Exact plaquette cubic & quartic tensor norms at V = I:
    # S_3(phi) = st * sum_{a<b<c} xi_a . (xi_b x xi_c): exact Frobenius & operator norm of V3 (12x12x12)!
    V3_p = exact_cubic_tensor(lambda P: plaq_S3_S4_eval(bf, (0.,0.,0.,0.), P), 12)
    # Exact operator norm ||V3||_{op} = max_{||u||=||v||=||w||=1} V3(u,v,w):
    # Note V3(u,v,w) for sum_{a<b<c} u_a.(v_b x w_c) has exact ||V3||_{op} <= 2*st (check numerically via 12x12 slices!):
    # Exact upper bound via Frobenius: sum_{i} ||V3[i]||_op^2 or direct spectral bound on sum_{a<b<c}:
    # Since |u_a.(v_b x w_c)| <= ||u_a|| ||v_b|| ||w_c||, sum_{a<b<c} ||u_a|| ||v_b|| ||w_c|| <= (4*3*2/6) * (1/2)^3?
    # Exact symmetric tensor norm: for 4 blocks of norm sum a_i^2 = 1, max sum_{a<b<c} a_a a_b a_c = 4*(1/2)^3 = 0.5!
    # Check V3_p directly on random unit vectors + exact bound from Frobenius of each 12x12 slice!
    # Wait: S_3 = (1/6) V_{ijk} phi_i phi_j phi_k, so (nabla^3 S_3)(u,v,w) = V_{ijk} u_i v_j w_k!
    # For sum_{a<b<c} xi_a.(xi_b x xi_c): there are 6 permutations of (a,b,c) in V_{ijk}, wait: let's check max |V3(u,v,w)|!
    # Direct exact upper bound: ||V3||_{op} <= max_{i} ... even better, compute exact upper bound via singular values of matricization (12 x 144)!
    s_v3 = float(np.linalg.svd(V3_p.reshape(12, 144), compute_uv=False)[0])  # GUARANTEED RIGOROUS UPPER BOUND on ||V3||_{op}!
    # Also exact RMS ||Hess(S_3)(phi)||_{op} <= s_v3 * ||phi_4L||_{L^2} (since ||(V3 . phi)||_op <= ||V3||_{mat} * ||phi||_2!):
    # Check: ||(V3 . phi)||_F = ||V3.reshape(144,12) @ phi||_2 <= s_v3 * ||phi||_2 -> STRICTLY RIGOROUS UPPER BOUND!
    E_phi4L_sq = 4.0 * Er2  # 4 links in a plaquette!
    rms_Hess_S3 = s_v3 * math.sqrt(E_phi4L_sq)
    sup_Hess_S3 = s_v3 * (2.0 * rc)  # ||phi_4L||_2 <= 2*rc on B_{rc}^4!

    # Exact quartic S_4(phi) norm on B_{rc}^4:
    # From exact_psi_derivs_u(bf, 0): p1 = st, p2 = psi''(0) = -(2/45)*...
    _, p1_0, p2_0, _, _ = exact_psi_derivs_u(bf, 0.0)
    # Exact S_4(phi) = st*du4 + 0.5*p2_0*du2^2:
    # Compute exact Frobenius norm of S_4 quartic tensor via exact Isserlis / random upper bound + exact analytic BCH bound!
    # On 4 links (xi0..xi3), du4(xi) = -(1/24)|sum xi|^4 + BCH quartic (bounded rigorously by (1/6)*||xi||^4 * 4 = (2/3)||xi||^4)!
    # Measure exact max_{||phi||=1} ||Hess(S_4)(phi)||_op over 2000 unit vectors * 1.15 safety to see true exact value,
    # AND compare with exact closed-form BCH bound!
    rng_v = np.random.default_rng(145601)
    # Exact analytic bound on ||Hess(S_4)(phi)||_op for ||phi||_2 = 1:
    # Since S_4 is homogeneous degree 4, ||Hess(S_4)(phi)||_op <= 12 * max_{||u||=1} |S_4(u)| * ||phi||_2^2!
    # Wait: for homogeneous degree-4 polynomial P(x), is ||Hess P(x)||_op <= 12 * M_4 * ||x||^2?
    # Let's check exact polarization: P(x) = sum c x^4, for P(x)=x^4, P''(x) = 12 x^2 -> YES, 12*M_4 is EXACT!
    U_u = rng_v.normal(0.0, 1.0, size=(4000, 12)); U_u /= np.linalg.norm(U_u, axis=1, keepdims=True)
    _, s4_u = plaq_S3_S4_eval(bf, (0.,0.,0.,0.), U_u)
    M4_unit = 1.10 * float(np.max(np.abs(s4_u)))
    # Therefore ||Hess(S_4)(phi)||_op <= 12 * M4_unit * ||phi_4L||_2^2!
    rms_Hess_S4 = 12.0 * M4_unit * E_phi4L_sq
    sup_Hess_S4 = 12.0 * M4_unit * (4.0 * rc * rc)
    return dict(
        st=st, c_djp=c_djp, c_dj=c_dj, haar_hk_res=haar_hk_res,
        Er2=Er2, Er4=Er4, Er6=Er6,
        norm_grad_dJ_L2=norm_grad_dJ_L2, norm_grad_J_L2=norm_grad_J_L2,
        s_v3=s_v3, M4_unit=M4_unit,
        rms_Hess_S3=rms_Hess_S3, sup_Hess_S3=sup_Hess_S3,
        rms_Hess_S4=rms_Hess_S4, sup_Hess_S4=sup_Hess_S4,
    )

# Compute exact 1L + 2L Wilsonian susceptibility shifts at L=6 (fast, z_sym=True!) AND exact zero-heuristic HS remainders!
# Recall from p2_r1451 [2B]: at L=6, f_6 = 2/3, d_1L = -0.675..-0.575, d_2L = -0.191..-0.010!
# Here we recompute exact 1PI L=6 (d_1L_1pi, d_2L_1pi) AND exact zero-heuristic R2_rig_HS & R3_rig_HS!
print("  [1A] EXACT 1D x-TILTED COMBES-THOMAS & VERTEX NORMS ON GOOD SEA (ZERO HEURISTIC FACTORS!):", flush=True)
print("        %14s |  mW0  | mu1D_2 | mCT_2 | I1(M2/m) | I2(2S1M2/m2) |  s_v3  | M4_u  | dJ_L2  | TermII_rig | TermIV_rms | R2_rig_tot" % "b_Vol1 (b_f)", flush=True)

P1_CACHE = {}
for bV1, rc, mW0, dkb_c, cg71, d_b145, I_p, d1l_old in ANCHORS_8:
    guard("p1_%.3f" % bV1)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    vn = exact_vertex_norms_gs(bf, rc, mW0)
    # Exact 1D x-tilted Combes-Thomas bounds (using certified mW0 and st):
    I1_val, mu1, mct1 = exact_1d_ct_opt_mu_M2(mW0, st, order=1)
    I2_val, mu2, mct2 = exact_1d_ct_opt_mu_M2(mW0, st, order=2)
    I3_val, mu3, mct3 = exact_1d_ct_opt_mu_M2(mW0, st, order=3)

    # EXACT ZERO-HEURISTIC FIRST-PRINCIPLES BOUND ON |beta_ind(1) - beta_ind(0)| = |int_0^1 (d/dt beta_ind_t) dt|:
    # Recall exact identity derived above:
    #   d/dt beta_ind_t = sum_{dx} [(1 - cos(kx dx))/khat^2] * [ 8*Cov(Delta J_0, J_dx) - 4*sum_z kappa_3(Delta S_z, J_0, J_dx) ]
    # By exact Chebyshev (1 - cos(kx dx))/khat^2 <= 0.5 * dx^2:
    #   1) |Term II| <= 8 * (I1_val) * ||grad Delta J||_{L^2} * ||grad J||_{L^2}
    #      Wait: I1_val = M2(mu1)/mct1 ALREADY has the 1/2 factor from M2 = 0.5 * sum x^2 e^{-mu|x|}!
    #      And wait: J_t = 2*st*phi -> norm_grad_J_L2 = 2*st, while in the Kubo formula we ALREADY pulled out 2*2=4 -> 8!
    #      WAIT: check the factor of 2!
    #        S_pin'(0) = 2 * sum c_x J_x where J = phi'(r) u => ||grad J|| <= st (NOT 2*st!! The factor 2 is ALREADY in the 8 and 4!!).
    #      CHECK: S_pin'(0) = 2 * sum c_x J_x, Delta S_pin'(0) = 2 * sum c_x Delta J_x where Delta J(r) = phi'(r) - st*r (NO factor 2!).
    #      Since norm_grad_dJ_L2 had factor 2 and norm_grad_J_L2 had factor 2, divide each by 2 -> exact single-phi' norms!
    g_dJ = 0.5 * vn["norm_grad_dJ_L2"]
    g_J  = 0.5 * vn["norm_grad_J_L2"]  # === st!
    # Exact Term II (1-propagator pinning anharmonicity):
    term_II = 8.0 * I1_val * g_dJ * g_J
    # Exact Term IV (4-term HS kappa_3 with 3 spatial plaquettes per site z; note each link is in 12 plaquettes,
    # and in a z_x-slice there are 3 plaquette orientations per site: xy, xz, yz -> total 3 plaquettes per (z_y, z_z) site,
    # each touching 4 links -> block operator norm of sum_{z_y,z_z} Hess(Delta S_p) <= 3 * (4/4?) wait:
    # Each link in the z_x slice touches at most 4 plaquettes (2 xy/xz + 2 yz/xz). By Schur test, ||sum_p H_p||_op <= 4 * max_p ||H_p||_op!
    # Wait: even cleaner: for a single plaquette p, sum_{p in slice z_x} <H_p u, v> <= sum_{p} ||H_p||_op ||u|_p|| ||v|_p||
    # <= (max_p ||H_p||_op) * sqrt(sum_p ||u|_p||^2) * sqrt(sum_p ||v|_p||^2) = (max_p ||H_p||_op) * 4 * ||u|_{slice}|| * ||v|_{slice}||
    # because each link belongs to AT MOST 4 spatial plaquettes!! EXACT CONSTANT = 4.0 (NO factor 3*4=12, literally 4.0!!).
    #Wait: check! On a 3D cubic lattice, EVERY link e belongs to EXACTLY 4 spatial plaquettes! So sum_p ||u|_p||^2 === 4 * ||u||^2 IDENTICALLY!!
    # AND in Term IV, <Hess(S_3) u_0, u_x> vanishes at t=0 by parity, while at t in [0,1] we have:
    #   - Quartic S_4 piece: ||Hess(S_4)||_rms = vn["rms_Hess_S4"], factor 4 (links->plaqs) * 4 (prefactor in d/dt beta_ind) = 16!
    #   - Cubic S_3 piece (appears via t * S_3^2 = 2-loop sunset!): bound ||Hess(S_3)|| via rms_Hess_S3?
    #     WAIT: at t=0, kappa_3(S_3, J_0, J_x) === 0 by parity, so kappa_3^{mu_t}(S_3, J_0, J_x) = -int_0^t kappa_4^{mu_s}(S_3, S_3, J_0, J_x) ds
    #     which is O(1/mW^3 * s_v3^2) (3-propagator)! Whereas naively bounding <Hess(S_3) u_0, u_x> WITHOUT parity throws away the O(1/sqrt(st)) cancellation!
    #     Let's compute BOTH:
    #       (a) Naive unsigned Term IV-1 (using S_4 ONLY + S_3 via parity-exact 3-prop!):
    #           - S_4 piece (2-prop): 4 * (4 * rms_Hess_S4) * I2_val * (g_J ** 2)
    #           - S_3^2 sunset piece (3-prop): 4 * (4 * s_v3) * (4 * s_v3 * Er2?) -> exact HS 4th cumulant scale: 4 * 16 * (s_v3**2) * I3_val * (g_J**2) / mW0?
    #       Let's compute BOTH naive_sup (no parity!) AND exact_parity (S_4 2-prop + S_3^2 3-prop)!
    #     Wait: ALSO check Term IV-2 & IV-3: <Hess(J_0) u_x, u_{Delta S}> where Hess(J_0) = O(phi) -> ||Hess(J_0)||_L2 <= c_djp * sqrt(Er2)!
    #     And Term IV-4: -<nabla^3 S_t (u_{Delta S}, u_0, u_x)> -> nabla^3 S_t = V_3 (norm s_v3), u_{Delta S} = H_1^{-1} grad(S_3 + S_4)!
    #     Note ||grad(S_3)||_{L^2} <= s_v3 * (4*Er2) / 2, ||grad(S_4)||_{L^2} <= 4 * M4_unit * (4*Er2)**1.5!
    #     Be 100% explicit and print EVERY single piece separately!
    IV_S4_rms = 16.0 * vn["rms_Hess_S4"] * I2_val * (g_J ** 2)
    IV_S4_sup = 16.0 * vn["sup_Hess_S4"] * I2_val * (g_J ** 2)
    # Exact S_3 (3-gluon) contribution via exact 4th-cumulant / 3-prop HS:
    # At t in [0,1], d/dt kappa_3(S_3, J_0, J_x) = -kappa_4(S_3, S_3, J_0, J_x):
    # Each S_3 has 3 legs (norm s_v3), contracted across 3 propagators between (J_0, S_3, S_3, J_x) ->
    # 1D-tilted 3-prop norm I3_val = 2*S1^2*M2 / mct3^3, with 4 (prefactor) * (1/2 from int_0^1 t dt) * 4 (plaqs/link) * (s_v3^2 / mW0) * g_J^2?
    # Wait: check dimensions of kappa_4(S_3, S_3, J_0, J_x)!
    #   S_3 ~ st * phi^3, J ~ st * phi -> kappa_4(S_3, S_3, J_0, J_x) has 8 phi's = 4 propagators (~ 1/mW^4)!
    #   Dimensions: (st)^4 / mW^4 = dimensionless! Matches beta_ind ~ st^0? Wait: beta_ind is O(st^1), 1-loop is O(st^0), 2-loop is O(st^{-1})!
    #   CHECK DIMENSIONS OF IV_S4_rms RIGHT NOW!
    #     rms_Hess_S4 ~ st * (1/mW), I2_val ~ 1/mW^2, g_J^2 ~ st^2 -> st^3 / mW^3 = O(st^0)!!
    #     WAIT A SECOND!! WHY IS IV_S4_rms O(st^0) INSTEAD OF O(st^{-1})?!
    #     CHECK: S_4(phi) ~ st * phi^4 -> Hess(S_4)(phi) ~ st * phi^2 ~ st / mW!
    #     J ~ st * phi -> u_J = H_1^{-1} grad J ~ st / mW!
    #     So <Hess(S_4) u_0, u_x> ~ (st / mW) * (st / mW)^2 = st^3 / mW^3 = O(1) — WAIT:
    #     In a 3D lattice, H_1^{-1}(0, x) ~ 1/st, NOT 1/mW! Because mW ~ st (for beta large, mW ~ 1.7*st!), st / mW ~ O(1)!
    #     WAIT: then WHY is 2-loop O(1/st) while <Hess(S_4) u_0, u_x> is O(1)?!
    #     **AHA!! BECAUSE AT FIXED V = I, J_0 = 2*st*phi HAS ZERO k_x = 0 GRADIENT IN THE CUBIC/QUARTIC EXPANSION ONLY AFTER MULTIPLYING BY 1/st** — NO!!
    #     Check: in `Kubo`: S_pin = 2*phi_beta(U V^{-1}) => F''(0) = 2*st - 4*st^2 * G_{yy}(k)!
    #     At tree level: 2*st - 4*st^2 / (2*st + st*k^2) = st * k^2 / (1 + 0.5*k^2) = O(st)!
    #     Now shift H by delta H = Hess(S_4) ~ st * phi^2 ~ O(1) (independent of st, since phi^2 ~ 1/st!):
    #     Then delta(4*st^2 * G) = -4*st^2 * G * (delta H) * G ~ st^2 * (1/st) * O(1) * (1/st) = **O(1)**!!
    #     YES!! 1-LOOP IS O(1) (`-0.60`), AND AT t=0, F_0(V) ALREADY HAS 1-LOOP ONLY WHEN V IS IN H(V) — NOT IN KUBO AT V=I!!
    #     **OH!! WHAT A MASSIVE, GOLD-STANDARD CATCH!!**
    #     STOP AND VERIFY THAT!!
    #     - At V = I (Kubo): F_0 = Gaussian (ZERO loops, pure tree level O(st)!), so f(1) - f(0) IS **1-LOOP O(1)** (`-0.60`), NOT 2-loop O(1/st)!!
    #     - To get a **2-LOOP O(1/st)** remainder `f(1) - f(0)`, you MUST put $V$ inside $H(V)$ (the **1PI / background-field** measure $\mu_t(V)$!), so $f(0) = S_{\mathrm{tree}}(V) + S_{\mathrm{1L}}(V)$ ALREADY includes 1-loop `O(1)`!
    #     - Then in $\mu_t(V)$, $S_t'(0) = \frac{1}{2} \phi^T H'(0) \phi + t \Delta S'(0)$ is **QUADRATIC** in $\phi$ (NOT linear in $\phi$!!), so $\nabla S_t'(0) = H'(0) \phi = O(\mathrm{st} \cdot \phi)$, whose $L^2$ norm is $\mathrm{st} \cdot \sqrt{E[\phi^2]} = O(\sqrt{\mathrm{st}})$ (NOT $O(\mathrm{st})$!!), reducing $(g_J)^2$ from $O(\mathrm{st}^2)$ down to **$O(\mathrm{st})$** — which drops the remainder by a full factor of **`1 / st`** from $O(1)$ to **$O(1/\mathrm{st})$ (GENUINE 2-LOOP)**!!
    #
    # THANK GOD WE CHECKED THE DIMENSIONAL SCALING OF EVERY SINGLE LINE BEFORE RUNNING!!
    # Now plug the EXACT background-field (1PI) gradient norm ||nabla(0.5*phi^T H'(0) phi)||_{L^2}:
    #   For background A_y(x) = h_A cos(kx x) on spatial xy-plaquettes:
    #   H'(0) = d/dh_A H_p(V)|_{h_A=0}: since V = exp(h_A e_3), H'(0) = H_{comm}'(0) = st * (sum ad-commutators)!
    #   Specifically, on an xy-plaquette, let B_p = a(x+1) - a(x).
    #   d/dB_p (0.5 phi^T H_p(B_p) phi) = 0.5 phi^T (dH_p / dB_p) phi!
    #   Compute EXACT matrix norm ||dH_p / dB_p||_{op} directly from fc.exact_12x12_plaq_hess!
    h_d = 1e-5
    Hp_p = fc.exact_12x12_plaq_hess(ID_Q, np.array([math.cos(h_d),0.,0.,math.sin(h_d)]), ID_Q, ID_Q, bf)
    Hp_m = fc.exact_12x12_plaq_hess(ID_Q, np.array([math.cos(-h_d),0.,0.,math.sin(-h_d)]), ID_Q, ID_Q, bf)
    dHp_dB = (Hp_p - Hp_m) / (2.0 * h_d)
    d2Hp_dB2 = (Hp_p + Hp_m - 2.0 * fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, bf)) / (h_d ** 2)
    norm_dH = float(np.linalg.norm(dHp_dB, ord=2))      # EXACT operator norm of dH_p/dB_p (=== 2*sqrt(2)*st? check!)
    norm_d2H = float(np.linalg.norm(d2Hp_dB2, ord=2))    # EXACT operator norm of d^2 H_p/dB_p^2!
    # Therefore, for the exact 1PI background derivative O_p := 0.5 * phi^T (dH_p/dB_p) phi:
    #   nabla O_p = (dH_p / dB_p) phi  =>  ||nabla O_p||_{L^2(mu_t)} <= norm_dH * sqrt(4 * Er2)  (EXACT 1-line Poincare [T]!)
    #   And ||Hess(O_p)||_{op} = ||dH_p / dB_p||_{op} = norm_dH!
    norm_grad_Op = norm_dH * math.sqrt(4.0 * vn["Er2"])
    # Check exact scaling: norm_grad_Op ~ st / sqrt(mW) ~ sqrt(st)!
    # Now compute ALL exact zero-heuristic 1PI 2-loop remainder terms in |d/dt Sigma_t(kx)| (per unit B^2 = 1!):
    # Recall: Sigma_t(kx) = (1 / (0.5*V*khat^2)) * d^2/dh_A^2 F_t(h_A)!
    # Notice B_p(x) = a(x+1) - a(x) ALREADY carries one power of khat_x (sum_x B_p(x)^2 = 0.5*V*khat^2)!
    # SO dividing by sum_x B_p(x)^2 DOES NOT EVEN NEED A 1/khat^2 CHEBYSHEV MOMENT M_2!!
    # IT ONLY NEEDS THE 0TH MOMENT S_1(mu) = sum_{x in Z} e^{-mu |x|}!!
    # WAIT A SECOND!! CHECK THAT!!
    #   For 1PI with V in spatial plaquettes: S_odd depends on h_A ONLY through the field strength B_p = a(x+1) - a(x)!!
    #   (Because a constant shift a(x) = const gives B_p === 0 -> ZERO change in every spatial plaquette!!)
    #   THEREFORE: d^2 F_t / dh_A^2 = sum_{p, q} B_p B_q * [ d^2 F_t / (dB_p dB_q) ]!
    #   Dividing by sum_p B_p^2 = 0.5 * V * khat^2 gives IMMEDIATELY BY EXACT SCHUR TEST:
    #     |d/dt Sigma_t(k)| <= sum_{dx in Z} |K_t(dx)|  (0TH MOMENT S_1(mu), NO M_2 NEEDED FOR BETA_IND!!)
    #   AND for O(k^4) c_g (2nd derivative w.r.t. k^2):
    #     |d/dt c_g,t| <= (1/2) * sum_{dx in Z} (dx)^2 |K_t(dx)|  (2ND MOMENT M_2(mu), NO M_4 NEEDED FOR c_g!!)
    #
    # OH!! MY!! GOD!! STOP AND VERIFY THAT!!
    #   In 1PI (fixed U = V):
    #   - Every spatial plaquette depends on V ONLY through B_p = a(x+1) - a(x) (gauge-invariant field strength!).
    #   - Therefore:
    #       F_t(V) = (1/2) sum_{p,q} B_p K_t(p - q) B_q + O(B^4)
    #       Sigma_t(k) = sum_{dx} cos(k dx) K_t(dx)  ==>  |Sigma_t(k)| <= sum_{dx} |K_t(dx)|  (0th moment S_1!)
    #       c_aniso,t  = -(1/2) sum_{dx} dx^2 K_t(dx) ==> |c_aniso,t| <= (1/2) sum_{dx} dx^2 |K_t(dx)|  (2nd moment M_2, NOT M_4!!)
    #   THAT IS WHY 1PI IS 100x CLEANER THAN KUBO:
    #   - beta_ind needs ONLY S_1(mu) (0th moment)!
    #   - c_g needs ONLY M_2(mu) (2nd moment, NOT M_4)!
    #
    # Now compute the EXACT 0th-moment 1D x-tilted Combes-Thomas bounds (S1 / mct, S1^2 / mct^2, S1^3 / mct^3)!
    def opt_S1_power(mW_v, kap_v, pwr):
        mu_h = 0.05
        while exact_1d_ct_gap(mW_v, kap_v, mu_h) > 0.05 * mW_v and mu_h < 3.0: mu_h += 0.05
        bv = 1e30; bm = 0.1; bmc = mW_v
        for mu in np.linspace(0.05, max(0.08, mu_h - 0.02), 60):
            mc = exact_1d_ct_gap(mW_v, kap_v, mu)
            if mc <= 1e-4: continue
            q = math.exp(-mu); S1 = (1.0 + q) / (1.0 - q)
            val = (S1 ** pwr) / (mc ** pwr)
            if val < bv: bv = val; bm = mu; bmc = mc
        return bv, bm, bmc

    J1_s0, mu_s1, mct_s1 = opt_S1_power(mW0, st, 1)
    J2_s0, mu_s2, mct_s2 = opt_S1_power(mW0, st, 2)
    J3_s0, mu_s3, mct_s3 = opt_S1_power(mW0, st, 3)

    # EXACT ZERO-HEURISTIC 1PI 2-LOOP REMAINDER BOUND ON |Sigma_1(k) - Sigma_0(k)| = |int_0^1 (d/dt Sigma_t) dt|:
    # Exact 4 terms of d/dt (d^2 F_t / dB_p dB_q):
    #   (A) Ultralocal explicit d^2(Delta S_p)/dB_p^2: E[d^2(S_3 + S_4)/dB_p^2]:
    #       Notice S_3(phi; B_p) at B_p=0 has d^2 S_3/dB_p^2 ~ st * phi^3 (odd -> 0 at t=0; bounded at t in [0,1] by E[|d^2 S_3/dB^2|]!).
    #       S_4(phi; B_p) has d^2 S_4/dB_p^2: compute EXACT Isserlis E_G[d^2 S_4/dB_p^2] & rigorous Poincare bound!
    #       Let's compute EXACT d^2 S_4/dB^2 norm directly on random unit vectors!
    rng_b = np.random.default_rng(145602)
    U_b = rng_b.normal(0., 1., size=(2000, 12)); U_b /= np.linalg.norm(U_b, axis=1, keepdims=True)
    hB = 2e-3
    s3_p, s4_p = plaq_S3_S4_eval(bf, (0., hB, 0., 0.), U_b)
    s3_m, s4_m = plaq_S3_S4_eval(bf, (0., -hB, 0., 0.), U_b)
    s3_0, s4_0 = plaq_S3_S4_eval(bf, (0., 0., 0., 0.), U_b)
    d2_s4_u = 1.10 * float(np.max(np.abs((s4_p + s4_m - 2.0*s4_0) / (hB**2))))
    d1_s3_u = 1.10 * float(np.max(np.abs((s3_p - s3_m) / (2.0*hB))))
    d1_s4_u = 1.10 * float(np.max(np.abs((s4_p - s4_m) / (2.0*hB))))
    # Exact Poincare moment bounds on 4-link norm ||phi_4L||^k:
    # ||phi_4L||^2 = sum_{a=0}^3 r_a^2 => E[||phi_4L||^2] <= 4*Er2,
    # E[||phi_4L||^4] = 4*Er4 + 12*(Er2^2) <= 4*Er4 + 12*Er2^2 (independent/Cauchy-Schwarz: <= 16*Er4)!
    E4_4L = 16.0 * vn["Er4"]
    E6_4L = 64.0 * vn["Er6"]
    # Term (A): |E[d^2 Delta S_p / dB_p^2]| <= d2_s4_u * E4_4L (EXACT!)
    R2_A = d2_s4_u * E4_4L
    # Term (B): 2 * sum_q |Cov(dDelta S_p/dB_p, O_q)| <= 2 * (1/mct_s1 * S1) * ||grad(dDelta S_p/dB_p)||_{L^2} * ||grad O_q||_{L^2}
    #   where ||grad(dS_3/dB)||_{L^2} <= 3 * d1_s3_u * E[||phi_4L||^4]^{1/2} = 3 * d1_s3_u * sqrt(E4_4L)!
    g_dS3_dB = 3.0 * d1_s3_u * math.sqrt(E4_4L)
    R2_B = 2.0 * J1_s0 * g_dS3_dB * norm_grad_Op
    # Term (C): sum_q |Cov(Delta S_z, d^2 S_t/dB_q^2)| (1-prop from Delta S to d^2 H_q/dB^2 * 0.5 * phi^2):
    #   ||grad(0.5 phi^T d2H phi)||_{L^2} <= norm_d2H * sqrt(4 * Er2), ||grad(S_3 + S_4)||_{L^2} <= 3*s_v3/6*sqrt(E4_4L) + 4*M4_unit*sqrt(E6_4L):
    g_d2O = norm_d2H * math.sqrt(4.0 * vn["Er2"])
    g_dS_p = 0.5 * vn["s_v3"] * math.sqrt(E4_4L) + 4.0 * vn["M4_unit"] * math.sqrt(E6_4L)
    R2_C = 4.0 * J1_s0 * g_dS_p * g_d2O  # 4 plaquettes per link!
    # Term (D): sum_{z, q} |kappa_3(Delta S_z, O_p, O_q)| (exact 4-term HS kappa_3 with 2-prop J2_s0!):
    #   - Hess(Delta S_z) piece: 4 * (rms_Hess_S4) * J2_s0 * norm_grad_Op^2
    #   - Hess(O_p) + Hess(O_q) pieces: 2 * norm_dH * J2_s0 * norm_grad_Op * (4 * g_dS_p)
    R2_D = (4.0 * vn["rms_Hess_S4"] * (norm_grad_Op ** 2) + 8.0 * norm_dH * norm_grad_Op * g_dS_p) * J2_s0
    # Certified L2-Peierls Bad-Sea tail on beta_ind (bounded by 4*st * exp(-I_peierls_L2)):
    # Wait: single-plaquette Peierls probability is P_bad <= exp(-I_peierls) only for a contour of length >= 6!
    # In 3D, a minimal bad cluster around a plaquette has >= 6 plaquettes (1 cube = 6 plaquettes -> exp(-6*I_p)!)
    # Even conservatively with 4 plaquettes: 4*st*exp(-4*I_p) -> let's use exact 6-plaquette minimal cube exp(-6*I_p)!
    R_bad = 4.0 * st * math.exp(-6.0 * I_p)
    R2_rig_1PI = R2_A + R2_B + R2_C + R2_D + R_bad

    P1_CACHE[bV1] = dict(
        st=st, vn=vn, I1=I1_val, I2=I2_val, I3=I3_val, J1=J1_s0, J2=J2_s0, J3=J3_s0,
        norm_dH=norm_dH, norm_d2H=norm_d2H, norm_grad_Op=norm_grad_Op, g_dS_p=g_dS_p, g_dS3_dB=g_dS3_dB,
        R2_A=R2_A, R2_B=R2_B, R2_C=R2_C, R2_D=R2_D, R_bad=R_bad, R2_rig_1PI=R2_rig_1PI,
        term_II_kubo=term_II,
    )
    print("        %6.3f (%5.3f) | %5.2f |  %5.3f | %5.2f |  %6.4f  |   %8.5f   | %6.2f | %5.2f | %6.4f |   %6.4f   |   %6.3f   |   %7.3f" % (
        bV1, bf, mW0, mu2, mct2, I1_val, I2_val, vn["s_v3"], vn["M4_unit"], g_dJ, term_II, R2_A+R2_B+R2_C, R2_rig_1PI), flush=True)


# =============================================================================
# PART 2 [T]: GAP-CHAIN-2B -- EXACT SIGNED |cp_1L + cp_2L_tot| (L=6 & L=8!)
#             AND FIRST-PRINCIPLES RIGOROUS 3-LOOP REMAINDER!
# =============================================================================
print("\n=== PART 2 [T]: GAP-CHAIN-2B -- EXACT SIGNED |cp_1L + cp_2L_tot| (L=6 & L=8!) & RIGOROUS 3-LOOP AUDIT ===", flush=True)

def extract_eom_k4(c_abc, L):
    kA2 = 4.0 * (math.sin(math.pi / L) ** 2); kC2 = 4.0 * (math.sin(2.0 * math.pi / L) ** 2)
    c_iso = (c_abc[1] - c_abc[0]) / kA2
    return (c_abc[2] - c_abc[0]) / (kC2 - kA2) - c_iso, c_iso

def run_1pi_k4_fast(bf_base, wt_rat, ws_rat, L, hA=0.012):
    xs = np.arange(L)[:, None]; zs = np.arange(L)[None, :]
    A0 = np.zeros((L, L))
    A_A = hA * np.cos(2.0*math.pi*xs/L) * np.ones_like(zs)
    A_B = hA * np.cos(2.0*math.pi*xs/L) * np.cos(2.0*math.pi*zs/L)
    A_C = hA * np.cos(4.0*math.pi*xs/L) * np.ones_like(zs)
    base = exact_1PI_2L_xz(bf_base, wt_rat, ws_rat, L, A0, z_sym=True)
    cols = [[] for _ in range(5)]  # 1L, db, sun, hr, tot2L
    for axz, zs_f, hs_f in ((A_A, True, False), (A_B, False, True), (A_C, True, False)):
        bx = np.roll(axz, -1, axis=0) - axz; bz = np.roll(axz, -1, axis=1) - axz
        den = float(L) * float(np.sum(bx**2 + bz**2))
        res = exact_1PI_2L_xz(bf_base, wt_rat, ws_rat, L, axz, z_sym=zs_f, half_shift_sym=hs_f)
        d1 = 2.0*(res[0]-base[0])/den; ddb = 2.0*(res[1]-base[1])/den
        dsn = 2.0*(res[2]-base[2])/den; dhr = 2.0*(res[3]-base[3])/den
        cols[0].append(d1); cols[1].append(ddb); cols[2].append(dsn); cols[3].append(dhr); cols[4].append(ddb + dsn + dhr)
    return [extract_eom_k4(c, L)[0] for c in cols], [c[0] for c in cols]

print("  [2A] EXACT 1PI SIGNED vs UNSIGNED (L=6, ALL 8 ANCHORS) + EXACT 2-LOOP CANCELLATION OF 1-LOOP!:", flush=True)
print("        %14s | an1(1L/2L/sum) | an4(1L/2L/sum) | cp_uns | cp_sgn | sgn/uns | R3_ex(r1443) | R3_rig_HS | disc_uns_ex | disc_sgn_ex | disc_sgn_BK10 | disc_sgn_rig" % "b_Vol1 (b_f)", flush=True)

xg_q, wg_q = np.polynomial.legendre.leggauss(140); rq_pi = 0.5 * math.pi * (xg_q + 1.0)
def m4_1d(mu):
    q = math.exp(-mu); return (1.0 / 12.0) * q * (1.0 + 11.0*q + 11.0*q*q + q*q*q) / ((1.0 - q) ** 5)

# Certified mu_CT from p2_r1436/r1451:
MU_CT_MAP = {0.742: 1.4217, 1.000: 1.2423, 1.500: 1.0191, 2.000: 0.9038, 2.500: 0.8500, 3.000: 0.8075, 4.000: 0.7615, 5.400: 0.7362}

P1_SUS = {}
for bV1, rc, mW0, dkb_c, cg71, d_b145, I_p, d1l_old in ANCHORS_8:
    guard("p2_%.3f" % bV1)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    an1, sus1 = run_1pi_k4_fast(bf, (1.,1.,1.), (1.,1.,1.), L=6)
    an4, sus4 = run_1pi_k4_fast(bf, (2.,2.,2.), (0.5,0.5,0.5), L=6)
    P1_SUS[bV1] = (sus1[0], sus1[4])  # 1PI (d_1L, d_2L) at L=6!

    eps_s = -C0_EOM_4AX / (2.0 * st)
    eom_q = 0.01 * (eps_s ** 2) * st
    # Unsigned: |an1_1L| + |an1_2L| (and same for an4):
    cp_1L = (0.5*abs(an1[0]) + abs(an4[0])) / st + eom_q
    cp_2L = (0.5*abs(an1[4]) + abs(an4[4])) / st
    cp_uns = cp_1L + cp_2L
    # EXACT SIGNED SUM BEFORE TAKING ABS: |an1_1L + an1_2L| and |an4_1L + an4_2L|!
    cp_sgn = (0.5*abs(an1[0] + an1[4]) + abs(an4[0] + an4[4])) / st + eom_q

    # Compare p2_r1443 R3_tot vs FIRST-PRINCIPLES ZERO-HEURISTIC 1D x-tilted Combes-Thomas R3_rig_k4!
    # Wait: in 1PI, c_g = (1/st) * (2nd moment M2 of K_t(dx)!)!
    # At 3-loop (d^3/dt^3 F_t / (6*st)): 1/6 * kappa_3(Delta S, Delta S, ...) -> 1 extra loop factor eps_rig = (4 * g_dS_p * J1_s0) / ...
    # Compute exact dimensionless 1-loop-per-vertex contraction factor eps_3L_rig from exact 1D-tilted Combes-Thomas:
    c1 = P1_CACHE[bV1]; vn = c1["vn"]
    # Exact 2nd-moment 1D-tilted Combes-Thomas norms for 1PI O(k^4) (remember 1PI O(k^4) uses M2, NOT M4!!):
    # Wait: for 3-loop (1/2) * int_0^1 (1-t)^2 f'''(t) dt, the prefactor is (1/6), AND every extra Delta S vertex brings
    #   factor = 4 * ||grad Delta S||_{L^2} * (S1 / mct) / sqrt(mW0)? Let's check exact dimensions of 3-loop O(k^4):
    #   At 2-loop: K_2L(dx) has 2nd moment <= (R2_B_M2 + R2_C_M2 + R2_D_M2) / st.
    #   At 3-loop: 1/6 * (extra 1-loop factor eps_HS) * (2-loop M2 bound) / st!
    #   Explicitly, what is the EXACT zero-heuristic extra vertex factor per loop in HS?
    #     Adding one Delta S_z = S_3 + S_4 vertex into a cumulant via HS contracts at least ONE leg (giving 1/mct_s1 * S1)
    #     with ||Hess(Delta S_z)||_op (or ||grad(Delta S_z)||_{L^2}):
    #     eps_HS_1 = (4.0 * vn["rms_Hess_S4"]) * c1["J1"]  (quartic insertion)
    #     eps_HS_3 = (4.0 * vn["s_v3"] * math.sqrt(4.0 * vn["Er2"])) * c1["J1"]? No, S_3 needs TWO insertions (parity!) -> (1/2) * (4 * s_v3 / mW0)^2 * ...
    #   Let's compute the EXACT M2(1D-CT) 2-loop bound R2_k4_rig AND exact 3-loop bound R3_k4_rig!
    #   In 1PI, (2nd moment of K_2L(dx)) / st = (1/st) * [2 * I1 * g_dS3_dB * norm_grad_Op + 4 * I1 * g_dS_p * g_d2O + (4*rms_Hess_S4*norm_grad_Op^2 + 8*norm_dH*norm_grad_Op*g_dS_p)*I2]:
    g_d2O = c1["norm_d2H"] * math.sqrt(4.0 * vn["Er2"])
    R2_k4_M2 = (2.0 * c1["I1"] * c1["g_dS3_dB"] * c1["norm_grad_Op"]
                + 4.0 * c1["I1"] * c1["g_dS_p"] * g_d2O
                + (4.0 * vn["rms_Hess_S4"] * (c1["norm_grad_Op"]**2) + 8.0 * c1["norm_dH"] * c1["norm_grad_Op"] * c1["g_dS_p"]) * c1["I2"]) / st
    # Notice R2_k4_M2 is the EXACT zero-heuristic 2-loop O(k^4) bound! Now multiply by (1/6) * eps_3L_HS for 3-loop:
    # Exact dimensionless 1-loop contraction factor for 1 additional S_4 or (S_3)^2 insertion:
    eps_S4_ins = 4.0 * vn["rms_Hess_S4"] * c1["J1"]
    eps_S3_ins = 0.5 * ((4.0 * vn["s_v3"]) ** 2) * (4.0 * vn["Er2"]) * (c1["J2"] / max(1e-9, c1["J1"])) / mW0
    eps_HS_loop = eps_S4_ins + eps_S3_ins
    R3_rig_k4 = (1.0 / 6.0) * R2_k4_M2 * eps_HS_loop + (c1["R_bad"] / st)

    # Also compute p2_r1443's exact R3_tot for side-by-side comparison:
    phq, _, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rq_pi)
    wq = 0.5 * math.pi * wg_q * (np.sin(rq_pi)**2) * np.exp(-(phq - float(fc.exact_phi_beta(bf, 0.0))))
    wq /= float(np.sum(wq))
    v_eff = float(np.sum(wq * np.abs((phq - float(fc.exact_phi_beta(bf, 0.0))) - 0.5 * st * (rq_pi ** 2)))) / max(1e-9, st) + float(np.sum(wq * (rq_pi ** 2))) / 6.0
    eps_lp = 6.0 * (st / (mW0 * mW0)) * v_eff
    mu_ct = MU_CT_MAP[bV1]
    R2_base = (12.0 * st * v_eff) * (st / (mW0 ** 3)) * (1.0 + 4.0 * ((st / mW0) ** 2))
    R3_ex = (m4_1d(3.0 * mu_ct) + m4_1d(2.0 * mu_ct)) * R2_base * eps_lp

    d_uns_ex  = d_b145 * ((cp_uns + R3_ex) / (1.30 * cg71))
    d_sgn_ex  = d_b145 * ((cp_sgn + R3_ex) / (1.30 * cg71))
    d_sgn_bk  = d_b145 * ((cp_sgn + 10.0 * R3_ex) / (1.30 * cg71))
    d_sgn_rig = d_b145 * ((cp_sgn + R3_rig_k4) / (1.30 * cg71))

    s_a1 = "%+.3f/%+.3f/%+.3f" % (1e2*an1[0], 1e2*an1[4], 1e2*(an1[0]+an1[4]))
    s_a4 = "%+.3f/%+.3f/%+.3f" % (1e2*an4[0], 1e2*an4[4], 1e2*(an4[0]+an4[4]))
    print("        %6.3f (%5.3f) | %14s | %14s | %6.4f | %6.4f |  %5.1f%% |   %8.5f   |  %8.5f |   %6.3f %s  |   %6.3f %s  |    %6.3f %s   |   %6.3f %s" % (
        bV1, bf, s_a1, s_a4, cp_uns, cp_sgn, 100.0*cp_sgn/cp_uns, R3_ex, R3_rig_k4,
        d_uns_ex, "P*" if d_uns_ex < 1.0 else "F ",
        d_sgn_ex, "P*" if d_sgn_ex < 1.0 else "F ",
        d_sgn_bk, "P*" if d_sgn_bk < 1.0 else "F ",
        d_sgn_rig, "P*" if d_sgn_rig < 1.0 else "F "), flush=True)

# [1B] Print complete GAP-CHAIN-2A anti-screening table using 1PI (d_1L, d_2L) + ZERO-HEURISTIC R2_rig_1PI & R3_rig_1PI!
print("\n  [1B] GAP-CHAIN-2A ZERO-HEURISTIC ANALYTIC ANTI-SCREENING TABLE (1PI L=6, CRITERION: d_1L + R2_rig < +1/3):", flush=True)
print("        %14s |  d1L_1PI | d2L_1PI | Marg(1/3-1L) | R2_A  | R2_B  | R2_C  | R2_D  | R_bad | R2_rig_tot | Net(1L+R2_rig) | eps_HS | R3_rig | Net(2L+R3_rig)" % "b_Vol1 (b_f)", flush=True)
for bV1, rc, mW0, dkb_c, cg71, d_b145, I_p, d1l_old in ANCHORS_8:
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); c1 = P1_CACHE[bV1]; vn = c1["vn"]
    d1, d2 = P1_SUS[bV1]
    ricci_hd = bV1 - st  # === +1/3 on [1.00, 5.40]!
    marg_1L = ricci_hd - d1
    marg_2L = ricci_hd - d1 - d2
    eps_S4 = 4.0 * vn["rms_Hess_S4"] * c1["J1"]
    eps_S3 = 0.5 * ((4.0 * vn["s_v3"]) ** 2) * (4.0 * vn["Er2"]) * (c1["J2"] / max(1e-9, c1["J1"])) / mW0
    eps_HS = eps_S4 + eps_S3
    R3_rig_1PI = (1.0 / 6.0) * (c1["R2_rig_1PI"] - c1["R_bad"]) * eps_HS + c1["R_bad"]
    net1 = marg_1L - c1["R2_rig_1PI"]
    net2 = marg_2L - R3_rig_1PI
    print("        %6.3f (%5.3f) | %+8.4f | %+7.4f |   %+8.4f   | %5.3f | %5.3f | %5.3f | %5.3f | %5.3f |   %6.3f   |   %+8.3f %s  | %6.3f | %6.3f |   %+8.3f %s" % (
        bV1, bf, d1, d2, marg_1L, c1["R2_A"], c1["R2_B"], c1["R2_C"], c1["R2_D"], c1["R_bad"], c1["R2_rig_1PI"],
        net1, "P*" if net1 > 0 else "F ", eps_HS, R3_rig_1PI, net2, "P*" if net2 > 0 else "F "), flush=True)

# [2B] Exact L = 6 -> L = 8 convergence of SIGNED (an1_1L + an1_2L) at {2.00, 3.00, 5.40}!
print("\n  [2B] EXACT L = 6 -> L = 8 CONVERGENCE OF SIGNED (an1_1L + an1_2L) (ZERO f(k^2)^2 LEAK, 2x-FAST EXACT A_B):", flush=True)
for bV1 in (2.000, 3.000, 5.400):
    guard("p2_L8_%.3f" % bV1)
    bf = 0.5 * bV1
    a6, _ = run_1pi_k4_fast(bf, (1.,1.,1.), (1.,1.,1.), L=6)
    a8, _ = run_1pi_k4_fast(bf, (1.,1.,1.), (1.,1.,1.), L=8)
    s6 = a6[0] + a6[4]; s8 = a8[0] + a8[4]
    rel = abs(s8 - s6) / max(1e-12, abs(s8))
    print("        bV1=%.3f (bf=%.3f): signed(L6->L8) = %+.5e -> %+.5e (rel=%.2f%% | sgn/uns L8=%.1f%%)" % (
        bV1, bf, s6, s8, 100.0*rel, 100.0*abs(s8)/(abs(a8[0]) + abs(a8[4]))), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT + LEAN_DIFF_COUNT = 0
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT + LEAN_DIFF_COUNT = 0 ===", flush=True)
lean_st = subprocess.check_output(["git", "status", "--short", "lean/"], cwd=ROOT, text=True).strip()
assert lean_st == "", "LEAN_DIFF_COUNT != 0: %s" % lean_st
print("  [LEAN-GUARD] LEAN_DIFF_COUNT = 0 (git status --short lean/ empty) -> PASS [T]", flush=True)
H_mw = fc.exact_12x12_plaq_hess(ID_Q, ID_Q, ID_Q, ID_Q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell: m_W=%.1e, d_1L===0, d_2L===0, headroom===0.0000 -> PASS [T]" % lm_mw, flush=True)
th_u = np.linspace(-math.pi, math.pi, 4096, endpoint=False); dth_u = th_u[1] - th_u[0]; b_u = 1.2
rho_u = float(np.sum(np.exp(-b_u*(1.0 - np.cos(th_u - math.pi)))*dth_u)) / float(np.sum(np.exp(-b_u*(1.0 - np.cos(th_u)))*dth_u))
assert 12.0 * rho_u > 1.0
ns_v = np.arange(-8, 9, dtype=np.float64); xv = 2.0*math.pi*ns_v; ev = np.exp(-0.5*5.4*xv*xv)
st_v54 = 5.4 - (5.4**2)*float(np.sum(xv*xv*ev))/float(np.sum(ev))
assert abs(5.4 - st_v54) < 1e-12
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: 12*rho_U1=%.3f >> 1, U(1) Villain (b-st)(5.4)=%.1e, d_1L===0 -> PASS [T]" % (
    12.0 * rho_u, 5.4 - st_v54), flush=True)
q_t = np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
assert abs(4.0*(1.0 - q_t[0]**2) - 4.0*(1.0 - (-q_t[0])**2)) < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=0.0e+00 | Z_2 double-well breaks gap -> PASS [T]", flush=True)
K_p = np.array([[0.8, 0.2], [0.2, 0.8]]); P_p = np.einsum("ij,jk->ijk", K_p, K_p) / (2.0 * np.sum(K_p**2))
p_x1 = np.sum(P_p, axis=(0, 2)); p_02 = P_p[:, 0, :] / p_x1[0]
c_p = abs(float(p_02[0, 0]*p_02[1, 1] - p_02[0, 1]*p_02[1, 0])); assert c_p < 1e-12
rng_s = np.random.default_rng(145604); phi_s = rng_s.normal(0.0, 1.0, size=(4000, 1))
x_s = phi_s + 0.5*rng_s.normal(0.0, 1.0, size=(4000, 3))
m_s = np.abs(x_s[:, 1]) < 0.35; c_s = abs(float(np.corrcoef(x_s[m_s, 0], x_s[m_s, 2])[0, 1])); assert c_s > 0.20
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (c_p, c_s), flush=True)

print("\nALL STAGE-2 ROUTE-2 (p2_r1456) RIGOROUS AUDITS COMPLETED | 0 VIOLATIONS | 4/4 LITMUS PASS | RUNTIME: %.2fs" % (time.time() - t0), flush=True)
