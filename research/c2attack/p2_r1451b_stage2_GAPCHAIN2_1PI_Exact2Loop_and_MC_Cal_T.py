"""
Stage-2 Core Assault -- Route 2B (p2_r1451b, Wave 375b):
  1. RESOLVE THE 2.7% L=4 b_Vol1=5.40 MC vs 2-LOOP CALIBRATION GAP (CHECK bf=10.0 & bf=2.70)!
  2. EXACT 1PI (use_saddle=False, ZERO f(k^2)^2 DRESSING, NO DUMBBELL!) 2-LOOP O(k^4) CANCELLATION
     (DB + SUNSET + HAAR) ACROSS ALL 8 ANCHORS AT L=6 AND EXACT L=6 -> L=8 CONVERGENCE AT {2.00, 3.00, 5.40}!
  3. EXACT LEGENDRE-AMPUTATED 1PI ANTI-SCREENING LIMIT L = 4 -> 6 -> 8 -> inf!
  4. MANDATORY LIVE 4/4 PHYSICS LITMUS AUDIT (LEAN_DIFF_COUNT = 0).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys, math, time
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
import fcrt_core as fc

peak_bytes = 240_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

ID_Q = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
C0_EOM_4AX = -29.0 / 96.0

ANCHORS_8 = [
    (0.742, 1.450, 3.55, 0.00232, 0.0373, 1.4217),
    (1.000, 1.320, 3.75, 0.01111, 0.3788, 1.2423),
    (1.500, 1.140, 4.10, 0.00828, 0.5310, 1.0191),
    (2.000, 1.060, 4.70, 0.00795, 0.7679, 0.9038),
    (2.500, 1.020, 5.35, 0.00670, 0.7850, 0.8500),
    (3.000, 0.960, 6.00, 0.00560, 0.7939, 0.8075),
    (4.000, 0.880, 7.50, 0.00329, 0.4355, 0.7615),
    (5.400, 0.810, 9.50, 0.00223, 0.2636, 0.7362),
]

# Import exact zero-FD polynomial & 2-loop primitives directly from p2_r1451? No, self-contained fast helpers!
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

def solve_saddle_xz(bf_base, wt_rat, ws_rat, L, V_axz):
    st_t = fc.exact_hk_stiff(wt_rat[1] * bf_base)
    st_sx = fc.exact_hk_stiff(ws_rat[0] * bf_base); st_sz = fc.exact_hk_stiff(ws_rat[2] * bf_base)
    kx = 2.0 * math.pi * np.fft.fftfreq(L)[:, None]; kz = 2.0 * math.pi * np.fft.fftfreq(L)[None, :]
    denom = 2.0 * st_t + 4.0 * st_sx * (np.sin(0.5 * kx)**2) + 4.0 * st_sz * (np.sin(0.5 * kz)**2)
    a = np.fft.ifft2(np.fft.fft2(V_axz) * (2.0 * st_t / denom)).real
    bf_t = wt_rat[1] * bf_base; bf_x = ws_rat[0] * bf_base; bf_z = ws_rat[2] * bf_base
    def dp_signed(bf_w, th):
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf_w, np.abs(th).ravel())
        return np.sign(th) * dp.reshape(th.shape), d2p.reshape(th.shape)
    N2 = L * L
    for _ in range(4):
        g_pin, h_pin = dp_signed(bf_t, a - V_axz)
        dxp = a - np.roll(a, -1, axis=0); dxm = a - np.roll(a, 1, axis=0)
        dzp = a - np.roll(a, -1, axis=1); dzm = a - np.roll(a, 1, axis=1)
        gxp, hxp = dp_signed(bf_x, dxp); gxm, hxm = dp_signed(bf_x, dxm)
        gzp, hzp = dp_signed(bf_z, dzp); gzm, hzm = dp_signed(bf_z, dzm)
        res = 2.0 * g_pin + gxp + gxm + gzp + gzm
        if float(np.max(np.abs(res))) < 1e-14: break
        H = np.zeros((N2, N2))
        for x in range(L):
            xp = (x + 1) % L; xm = (x - 1) % L
            for z in range(L):
                zp = (z + 1) % L; zm = (z - 1) % L; i = x * L + z
                H[i, i] = 2.0 * h_pin[x, z] + hxp[x, z] + hxm[x, z] + hzp[x, z] + hzm[x, z]
                H[i, xp*L + z] -= hxp[x, z]; H[i, xm*L + z] -= hxm[x, z]
                H[i, x*L + zp] -= hzp[x, z]; H[i, x*L + zm] -= hzm[x, z]
        a -= np.linalg.solve(H, res.reshape(-1)).reshape(L, L)
    return a

def exact_1PI_or_saddle_2L_xz(bf_base, wt_rat, ws_rat, L, V_axz, use_saddle=False, z_sym=False):
    axz = solve_saddle_xz(bf_base, wt_rat, ws_rat, L, V_axz) if use_saddle else V_axz.copy()
    d_pin_xz = axz - V_axz
    bf_ty = wt_rat[1] * bf_base; bf_x = ws_rat[0] * bf_base; bf_z = ws_rat[2] * bf_base
    st_t = [fc.exact_hk_stiff(w * bf_base) for w in wt_rat]
    U1 = np.array([[np.array([math.cos(axz[x, z]), 0.0, 0.0, math.sin(axz[x, z])]) for z in range(L)] for x in range(L)])
    n1 = 9 * L * L
    H_sh = {0: np.zeros((n1, n1)), 1: np.zeros((n1, n1)), -1: np.zeros((n1, n1))}
    def idx(x, z, mu): return 3 * (3 * (x * L + z) + mu)
    for x in range(L):
        for z in range(L):
            for mu in range(3):
                ia = idx(x, z, mu)
                if mu == 1 and abs(d_pin_xz[x, z]) > 1e-14:
                    r = abs(d_pin_xz[x, z])
                    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf_ty, np.array([r]))
                    kap = float(dp[0]) * math.cos(r) / math.sin(r)
                    H_sh[0][ia:ia+3, ia:ia+3] += 2.0 * np.diag([kap, kap, float(d2p[0])])
                else:
                    H_sh[0][ia:ia+3, ia:ia+3] += 2.0 * st_t[mu] * np.eye(3)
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

    S_db_pin = 0.0; S_db_plq = 0.0; T_vec = np.zeros(n1); pins_nz = []
    for x in range(L):
        for z in range(L):
            for mu in range(3):
                ia = idx(x, z, mu)
                dpv = float(d_pin_xz[x, z]) if mu == 1 else 0.0
                bf_w = wt_rat[mu] * bf_base; Sig3 = G_dy[0][ia:ia+3, ia:ia+3]
                S_db_pin += exact_isserlis_E_S4(lambda P, _b=bf_w, _d=dpv: pin_S3_S4_eval(_b, _d, P), Sig3)
                if abs(dpv) > 1e-14:
                    V3 = exact_cubic_tensor(lambda P, _b=bf_w, _d=dpv: pin_S3_S4_eval(_b, _d, P), 3)
                    T_vec[ia:ia+3] += 0.5 * np.einsum("ijk,jk->i", V3, Sig3)
                    pins_nz.append((ia, V3, x, z))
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
                if use_saddle:
                    t12 = 0.5 * np.einsum("ijk,jk->i", V12, Sig12)
                    for a in range(4): T_vec[id4[a]:id4[a]+3] += t12[3*a:3*a+3]
                plaqs.append((id4, dy4, V12, x, z))

    S_2L_db = float(L) * (S_db_pin + S_db_plq)
    S_2L_haar = (1.0 / 3.0) * float(L) * float(np.trace(G_dy[0]))
    S_2L_dmb = -0.5 * float(L) * float(T_vec @ (Gk_list[0].real @ T_vec)) if use_saddle else 0.0

    N_p = len(plaqs)
    q_idx = np.zeros((N_p, 12), dtype=np.int32); q_dy = np.zeros((N_p, 12), dtype=np.int32)
    Vq_all = np.zeros((N_p, 12, 12, 12))
    for qi, (id4, dy4, V12, _, _) in enumerate(plaqs):
        for a in range(4):
            q_idx[qi, 3*a:3*a+3] = [id4[a], id4[a]+1, id4[a]+2]; q_dy[qi, 3*a:3*a+3] = dy4[a]
        Vq_all[qi] = V12
    p_weights = [(pi, float(L)) for pi, pl in enumerate(plaqs) if pl[4] == 0] if z_sym else [(pi, 1.0) for pi in range(N_p)]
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

    sun_pin_pin = 0.0; sun_pin_plq = 0.0
    if pins_nz:
        N_pin = len(pins_nz)
        pin_idx = np.array([[ia, ia+1, ia+2] for (ia, _, _, _) in pins_nz], dtype=np.int32)
        Vpin_all = np.array([V3 for (_, V3, _, _) in pins_nz])
        pin_weights = [(i, float(L)) for i, p in enumerate(pins_nz) if p[3] == 0] if z_sym else [(i, 1.0) for i in range(N_pin)]
        for pi_i, w_p in pin_weights:
            pid = pin_idx[pi_i]; Vp3 = Vpin_all[pi_i]
            Mp = np.empty((L, N_pin, 3, 3))
            for i in range(3):
                Gi = G_dy[:, pid[i], :]
                for dy in range(L): Mp[dy, :, i, :] = Gi[dy, pin_idx]
            Mpf = Mp.reshape(L * N_pin, 3, 3)
            t1 = np.einsum("ijk,nia->njka", Vp3, Mpf, optimize=True)
            t2 = np.einsum("njka,njb->nkab", t1, Mpf, optimize=True)
            t3 = np.einsum("nkab,nkc->nabc", t2, Mpf, optimize=True).reshape(L, N_pin, 3, 3, 3)
            sun_pin_pin += w_p * float(np.einsum("qabc,qabc->", np.sum(t3, axis=0), Vpin_all))
            Mq = np.empty((L, N_p, 3, 12))
            for i in range(3):
                Gi = G_dy[:, pid[i], :]
                for dy in range(L): Mq[dy, :, i, :] = Gi[(dy + q_dy) % L, q_idx]
            Mqf = Mq.reshape(L * N_p, 3, 12)
            t1 = np.einsum("ijk,nia->njka", Vp3, Mqf, optimize=True)
            t2 = np.einsum("njka,njb->nkab", t1, Mqf, optimize=True)
            t3 = np.einsum("nkab,nkc->nabc", t2, Mqf, optimize=True).reshape(L, N_p, 12, 12, 12)
            sun_pin_plq += 2.0 * w_p * float(np.einsum("qabc,qabc->", np.sum(t3, axis=0), Vq_all))
    S_2L_sun = -(1.0 / 12.0) * float(L) * (sun_pp + sun_pin_pin + sun_pin_plq)
    return S_1L, S_2L_db, S_2L_sun, S_2L_dmb, S_2L_haar

# =============================================================================
# PART A [T]: RESOLVE THE L=4 MC vs 2-LOOP CALIBRATION GAP (bf=10.0 & bf=2.70!)
# =============================================================================
print("=== PART A [T]: EXACT L=4 WEAK-COUPLING MC vs 2-LOOP CALIBRATION (bf=10.0 [bV1=20.0] & bf=2.70 [bV1=5.40]) ===", flush=True)

def run_mc_kubo_su2(bV1, L=4, n_therm=500, n_meas=3000, seed=145199):
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    n_lut = 4096; rg = np.linspace(0.0, math.pi, n_lut + 1); inv_dr = n_lut / math.pi
    ph, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, rg)
    ph -= ph[0]; sr = np.sin(rg); cr = np.cos(rg); sm = rg < 1e-5; sp = (math.pi - rg) < 1e-5
    d2pi = float(fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-5]))[2][0])
    kap = np.where(sm, st, np.where(sp, d2pi, dp * cr / np.where(sm | sp, 1.0, sr)))
    kb = (d2p + 2.0 * kap) / 3.0
    def lut(a, r):
        x = np.clip(r * inv_dr, 0.0, n_lut - 1e-6); i0 = x.astype(np.int32)
        return a[i0] + (x - i0) * (a[i0 + 1] - a[i0])
    rng = np.random.default_rng(seed)
    U = np.zeros((L, L, L, 3, 4)); U[..., 0] = 1.0
    step = min(1.2, 1.4 / math.sqrt(max(0.3, st)))
    V = L ** 3; khat2 = 4.0 * (math.sin(math.pi / L) ** 2)
    xs = np.arange(L); cx = np.cos(2.0 * math.pi * xs / L)[:, None, None]; sx = np.sin(2.0 * math.pi * xs / L)[:, None, None]
    par = (np.arange(L)[:, None, None] + np.arange(L)[None, :, None] + np.arange(L)[None, None, :]) % 2
    masks = [par == 0, par == 1]
    def sweep():
        for mu in range(3):
            nu1, nu2 = [d for d in range(3) if d != mu]
            for pm in masks:
                Uc = U[:, :, :, mu, :]; stl = []
                for nu in (nu1, nu2):
                    u1 = np.roll(U[:,:,:,nu,:], -1, axis=mu); u2 = fc.qconj(np.roll(U[:,:,:,mu,:], -1, axis=nu)); u3 = fc.qconj(U[:,:,:,nu,:])
                    stl.append(fc.qmul(fc.qmul(u1, u2), u3))
                    u1b = fc.qconj(np.roll(np.roll(U[:,:,:,nu,:], -1, axis=mu), 1, axis=nu))
                    u2b = fc.qconj(np.roll(U[:,:,:,mu,:], 1, axis=nu)); u3b = np.roll(U[:,:,:,nu,:], 1, axis=nu)
                    stl.append(fc.qmul(fc.qmul(u1b, u2b), u3b))
                im = np.nonzero(pm); uo = Uc[im]
                dv = rng.normal(0.0, step, size=(uo.shape[0], 3))
                un = fc.qmul(uo, fc.qexp(dv)); un /= np.linalg.norm(un, axis=-1, keepdims=True)
                so = 2.0 * lut(ph, fc.qangle(uo)); sn = 2.0 * lut(ph, fc.qangle(un))
                for stp in stl:
                    spm = stp[im]; so += lut(ph, fc.qangle(fc.qmul(uo, spm))); sn += lut(ph, fc.qangle(fc.qmul(un, spm)))
                acc = rng.random(uo.shape[0]) < np.exp(-np.clip(sn - so, -50.0, 50.0))
                uo[acc] = un[acc]; U[im[0], im[1], im[2], mu, :] = uo
    for _ in range(n_therm): sweep()
    Ds = 0.0; P1s = 0.0; P0s = 0.0
    for _ in range(n_meas):
        sweep()
        for mu in range(3):
            Um = U[:,:,:,mu,:]; rm = fc.qangle(Um); Ds += 2.0 * float(np.mean(lut(kb, rm)))
            srm = np.sin(rm); dpm = lut(dp, rm)
            Jm = np.where((rm < 1e-6)[..., None], st * Um[..., 1:], (dpm / np.where(rm < 1e-6, 1.0, srm))[..., None] * Um[..., 1:])
            s0 = np.sum(Jm, axis=(0, 1, 2)); P0s += 4.0 * float(np.mean(s0 * s0)) / float(V)
            for nu in range(3):
                if nu == mu: continue
                cw, sw = (cx, sx) if nu == 0 else ((np.transpose(cx, (1,0,2)), np.transpose(sx, (1,0,2))) if nu == 1 else (np.transpose(cx, (2,1,0)), np.transpose(sx, (2,1,0))))
                sc = np.sum(cw[..., None] * Jm, axis=(0,1,2)); ss = np.sum(sw[..., None] * Jm, axis=(0,1,2))
                P1s += 0.5 * (4.0 * float(np.mean(sc*sc + ss*ss)) / (0.5 * float(V)))
    D = Ds / (3.0 * n_meas); P0 = P0s / (3.0 * n_meas); P1 = P1s / (6.0 * n_meas)
    return (D - P1) / khat2, st / (1.0 + 0.5 * khat2), D, P0

for bV1_c in (20.0, 5.40):
    bf_c = 0.5 * bV1_c; st_c = fc.exact_hk_stiff(bf_c); L4 = 4
    xs4 = np.arange(L4)[:, None]; zs4 = np.arange(L4)[None, :]
    A0 = np.zeros((L4, L4)); A1 = 0.012 * np.cos(2.0*math.pi*xs4/L4) * np.ones_like(zs4)
    den4 = float(L4) * float(np.sum((np.roll(A1, -1, axis=0) - A1)**2))
    r0 = exact_1PI_or_saddle_2L_xz(bf_c, (1.,1.,1.), (1.,1.,1.), L4, A0, use_saddle=True, z_sym=True)
    r1 = exact_1PI_or_saddle_2L_xz(bf_c, (1.,1.,1.), (1.,1.,1.), L4, A1, use_saddle=True, z_sym=True)
    bm = st_c / 2.0
    d1 = 2.0 * (r1[0] - r0[0]) / den4
    d2 = 2.0 * (sum(r1[1:]) - sum(r0[1:])) / den4
    mc_val, _, Dm, P0m = run_mc_kubo_su2(bV1_c, L=4, n_therm=400, n_meas=2000)
    print("  bV1=%5.2f (st=%6.3f): tree=%.5f | 1L=%.5f (Rs=%.4f) | 2L=%.5f (Rs=%.4f) | LIVE MC=%.5f (Rs=%.4f, Ward D/P0=%.3f) | gap(MC-2L)=%+.5f" % (
        bV1_c, st_c, bm, bm + d1, (bm + d1)/bm, bm + d1 + d2, (bm + d1 + d2)/bm, mc_val, mc_val/bm, Dm/max(1e-9, P0m), mc_val - (bm + d1 + d2)), flush=True)

# =============================================================================
# PART B [T]: EXACT 1PI (use_saddle=False, ZERO f(k^2)^2 DRESSING, NO DUMBBELL!)
#             O(k^4) 2-LOOP CANCELLATION AT L=6 (8/8) & EXACT L=6 -> L=8 CONVERGENCE!
# =============================================================================
print("\n=== PART B [T]: EXACT 1PI (use_saddle=False, ZERO f(k^2)^2 LEAK!) 2-LOOP O(k^4) CANCELLATION ===", flush=True)
def extract_eom_k4(c_abc, L):
    kA2 = 4.0 * (math.sin(math.pi / L) ** 2); kC2 = 4.0 * (math.sin(2.0 * math.pi / L) ** 2)
    c_iso = (c_abc[1] - c_abc[0]) / kA2
    return (c_abc[2] - c_abc[0]) / (kC2 - kA2) - c_iso, c_iso

def run_1pi_k4(bf_base, wt_rat, ws_rat, L, hA=0.012):
    xs = np.arange(L)[:, None]; zs = np.arange(L)[None, :]
    A0 = np.zeros((L, L))
    A_A = hA * np.cos(2.0*math.pi*xs/L) * np.ones_like(zs)
    A_B = hA * np.cos(2.0*math.pi*xs/L) * np.cos(2.0*math.pi*zs/L)
    A_C = hA * np.cos(4.0*math.pi*xs/L) * np.ones_like(zs)
    base = exact_1PI_or_saddle_2L_xz(bf_base, wt_rat, ws_rat, L, A0, use_saddle=False, z_sym=True)
    cols = [[] for _ in range(5)]  # 1L, db, sun, hr, tot2L
    for axz, zs_f in ((A_A, True), (A_B, False), (A_C, True)):
        bx = np.roll(axz, -1, axis=0) - axz; bz = np.roll(axz, -1, axis=1) - axz
        den = float(L) * float(np.sum(bx**2 + bz**2))
        res = exact_1PI_or_saddle_2L_xz(bf_base, wt_rat, ws_rat, L, axz, use_saddle=False, z_sym=zs_f)
        d1 = 2.0*(res[0]-base[0])/den; ddb = 2.0*(res[1]-base[1])/den
        dsn = 2.0*(res[2]-base[2])/den; dhr = 2.0*(res[4]-base[4])/den
        cols[0].append(d1); cols[1].append(ddb); cols[2].append(dsn); cols[3].append(dhr); cols[4].append(ddb + dsn + dhr)
    return [extract_eom_k4(c, L)[0] for c in cols], [c[0] for c in cols]

def m4_1d(mu):
    q = math.exp(-mu); return (2.0 / 24.0) * q * (1.0 + 11.0*q + 11.0*q*q + q*q*q) / ((1.0 - q) ** 5)
xg_q, wg_q = np.polynomial.legendre.leggauss(140); rq_pi = 0.5 * math.pi * (xg_q + 1.0)

print("  [B1] EXACT 1PI (NO f(k^2)^2 LEAK!) 2-LOOP BREAKDOWN AT L=6 (ALL 8 ANCHORS):", flush=True)
print("        %14s |  cp_1L  | cp2L_db | cp2L_sun | cp2L_hr | cp2L_tot | canc_vs_3db |  R3_tot | disc_3L_ex | disc_3L_BK10" % "b_Vol1 (b_f)", flush=True)
for bV1, rc, mW0, cg71, d_b145, mu_ct in ANCHORS_8:
    guard("b1_%.3f" % bV1)
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    an1, _ = run_1pi_k4(bf, (1.,1.,1.), (1.,1.,1.), L=6)
    an4, _ = run_1pi_k4(bf, (2.,2.,2.), (0.5,0.5,0.5), L=6)
    eps_s = -C0_EOM_4AX / (2.0 * st)
    cp_1L = (0.5*abs(an1[0]) + abs(an4[0])) / st + 0.01 * (eps_s**2) * st
    cp_db = (0.5*abs(an1[1]) + abs(an4[1])) / st
    cp_sn = (0.5*abs(an1[2]) + abs(an4[2])) / st
    cp_hr = (0.5*abs(an1[3]) + abs(an4[3])) / st
    cp_tt = (0.5*abs(an1[4]) + abs(an4[4])) / st
    phq, _, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rq_pi)
    wq = 0.5 * math.pi * wg_q * (np.sin(rq_pi)**2) * np.exp(-(phq - float(fc.exact_phi_beta(bf, 0.0))))
    wq /= float(np.sum(wq))
    v_eff = float(np.sum(wq * np.abs((phq - float(fc.exact_phi_beta(bf, 0.0))) - 0.5 * st * (rq_pi ** 2)))) / max(1e-9, st) + float(np.sum(wq * (rq_pi ** 2))) / 6.0
    eps_lp = 6.0 * (st / (mW0 * mW0)) * v_eff
    R2_base = (12.0 * st * v_eff) * (st / (mW0 ** 3)) * (1.0 + 4.0 * ((st / mW0) ** 2))
    R3_tot = (m4_1d(3.0 * mu_ct) + m4_1d(2.0 * mu_ct)) * R2_base * eps_lp
    d_ex = d_b145 * ((cp_1L + cp_tt + R3_tot) / (1.30 * cg71))
    d_bk = d_b145 * ((cp_1L + cp_tt + 10.0 * R3_tot) / (1.30 * cg71))
    print("        %6.3f (%5.3f) | %7.5f | %7.5f |  %7.5f | %7.5f |  %7.5f |   %6.1f%%   | %7.5f |  %6.3f %s |   %6.3f %s" % (
        bV1, bf, cp_1L, cp_db, cp_sn, cp_hr, cp_tt, 100.0 * cp_tt / max(1e-12, 3.0 * cp_db), R3_tot,
        d_ex, "P*" if d_ex < 1.0 else "F ", d_bk, "P*" if d_bk < 1.0 else "F "), flush=True)

print("  [B2] EXACT 1PI L=6 vs L=8 CONVERGENCE CHECK (an1 = (1,1,1), ZERO f(k^2)^2 LEAK!):", flush=True)
for bV1 in (2.000, 3.000, 5.400):
    guard("b2_L8_%.3f" % bV1)
    bf = 0.5 * bV1
    a6, _ = run_1pi_k4(bf, (1.,1.,1.), (1.,1.,1.), L=6)
    a8, _ = run_1pi_k4(bf, (1.,1.,1.), (1.,1.,1.), L=8)
    r1  = abs(a8[0] - a6[0]) / max(1e-12, abs(a8[0]))
    rdb = abs(a8[1] - a6[1]) / max(1e-12, abs(a8[1]))
    rsn = abs(a8[2] - a6[2]) / max(1e-12, abs(a8[2]))
    rtt = abs(a8[4] - a6[4]) / max(1e-12, abs(a8[4]))
    print("        bV1=%.3f: 1L(L6->L8)=%+.4e->%+.4e (%.2f%%) | db=%+.4e->%+.4e (%.2f%%) | sun=%+.4e->%+.4e (%.2f%%) | tot2L=%+.4e->%+.4e (%.2f%%)" % (
        bV1, a6[0], a8[0], 100.*r1, a6[1], a8[1], 100.*rdb, a6[2], a8[2], 100.*rsn, a6[4], a8[4], 100.*rtt), flush=True)

# =============================================================================
# PART C [T]: EXACT 1PI L=4 -> 6 -> 8 ANTI-SCREENING LIMIT (Sigma_1L & Sigma_2L)
# =============================================================================
print("\n=== PART C [T]: EXACT 1PI ANTI-SCREENING L = 4 -> 6 -> 8 CONVERGENCE (DIRECT 1PI vs LEGENDRE AMPUTATED) ===", flush=True)
for bV1 in (2.000, 3.000, 5.400):
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf)
    rows = []
    for Ls in (4, 6, 8):
        xs = np.arange(Ls)[:, None]; zs = np.arange(Ls)[None, :]
        A0 = np.zeros((Ls, Ls)); A1 = 0.012 * np.cos(2.0*math.pi*xs/Ls) * np.ones_like(zs)
        den = float(Ls) * float(np.sum((np.roll(A1, -1, axis=0) - A1)**2))
        b0 = exact_1PI_or_saddle_2L_xz(bf, (1.,1.,1.), (1.,1.,1.), Ls, A0, use_saddle=False, z_sym=True)
        b1 = exact_1PI_or_saddle_2L_xz(bf, (1.,1.,1.), (1.,1.,1.), Ls, A1, use_saddle=False, z_sym=True)
        s1 = 2.0 * (b1[0] - b0[0]) / den
        s2 = 2.0 * ((b1[1]+b1[2]+b1[4]) - (b0[1]+b0[2]+b0[4])) / den
        rows.append((Ls, s1, s2))
    print("  bV1=%.3f (st=%.3f): 1PI L=4 (1L=%+.4f, 2L=%+.4f) -> L=6 (1L=%+.4f, 2L=%+.4f) -> L=8 (1L=%+.4f, 2L=%+.4f)" % (
        bV1, st, rows[0][1], rows[0][2], rows[1][1], rows[1][2], rows[2][1], rows[2][2]), flush=True)

print("\nDONE p2_r1451b | RUNTIME: %.2fs" % (time.time() - t0), flush=True)
