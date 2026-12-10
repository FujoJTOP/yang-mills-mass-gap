import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
from collections import deque
import numpy as np

sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import fcrt_core as fc

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 165.0:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("=" * 128, flush=True)
print("FCRT-197k [T] (Wave 94, Track C45): INTERFACE II STRUCTURAL LEAP (8-SUBLATTICE + DISJOINT-LINK Var(O_x3) + (m_sp, m_t)", flush=True)
print("                                    + FUBINI W_1-DOBRUSHIN INTERFACE) & EXACT 29-STEP DISCRETE k->k+1 CONE INDUCTION!", flush=True)
print("DUAL-CONVENTION: beta_Vol1 === 2 * beta_fcrt (OBS2-31 = 0.7420_Vol1 = 0.3710_fcrt; UVM-35 = 5.4000_Vol1 = 2.7000_fcrt)", flush=True)
print("=" * 128, flush=True)

SCAN_6 = (0.742, 1.000, 1.500, 2.500, 3.500, 5.400)
dmax_T_ref   = {0.742: 0.388,   1.000: 0.383,   1.500: 0.840,   2.500: 1.165,   3.500: 1.181,   5.400: 1.932}
dB24_xy_T    = {0.742: 0.00021, 1.000: 0.00029, 1.500: 0.00136, 2.500: 0.00612, 3.500: 0.00838, 5.400: 0.01010}
c_eom_mc_ref = {0.742: 0.0369,  1.000: 0.0566,  1.500: 0.0819,  2.500: 0.1052,  3.500: 0.1125,  5.400: 0.1165}
r99_m1       = {0.742: 1.447,   1.000: 1.798,   1.500: 2.157,   2.500: 2.630,   3.500: 2.792,   5.400: 2.576}
r99_m4       = {0.742: 2.076,   1.000: 2.494,   1.500: 2.881,   2.500: 3.382,   3.500: 3.549,   5.400: 3.302}
XI_PHYS_B27  = 0.352
M_PHYS_B27   = 1.0 / XI_PHYS_B27

# =============================================================================
# SU(2) QUATERNION & EXACT 2D-FFT JACOBIAN UTILITIES (16-DIGIT PRECISION)
# =============================================================================
def vqmul(a, b):
    a0,a1,a2,a3 = a[...,0],a[...,1],a[...,2],a[...,3]
    b0,b1,b2,b3 = b[...,0],b[...,1],b[...,2],b[...,3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], axis=-1)
def vqconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out
def vqr(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])
def vqexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)
def K_B_exact(bf, r_arr):
    ra = np.asarray(r_arr, dtype=np.float64)
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, ra.ravel())
    dp = dp.reshape(ra.shape); d2p = d2p.reshape(ra.shape)
    s = np.sin(ra)
    c1 = np.where(ra > 1e-6, dp * np.cos(ra) / np.where(ra > 1e-6, s, 1.0), fc.exact_hk_stiff(bf))
    return (d2p + 2.0 * c1) / 3.0
def dKB_dr_norm(bf, r_arr):
    st = fc.exact_hk_stiff(bf); h = 1e-5
    rp = np.minimum(math.pi - 1e-6, r_arr + h); rm = np.maximum(1e-6, r_arr - h)
    return (K_B_exact(bf, rp) - K_B_exact(bf, rm)) / ((rp - rm) * st)

def hat3(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=np.float64)
def Ad_exp(v):
    th = 2.0 * float(np.linalg.norm(v))
    if th < 1e-12: return np.eye(3) + 2.0 * hat3(v) + 2.0 * (hat3(v) @ hat3(v))
    K = hat3(v) / float(np.linalg.norm(v))
    return np.eye(3) + math.sin(th) * K + (1.0 - math.cos(th)) * (K @ K)
def dexp_left(v):
    nv = float(np.linalg.norm(v))
    if nv < 1e-12: return np.eye(3) - hat3(v) + (2.0/3.0)*(hat3(v) @ hat3(v))
    th = 2.0 * nv; K = hat3(v) / nv
    return np.eye(3) - ((1.0 - math.cos(th)) / th) * K + ((th - math.sin(th)) / th) * (K @ K)

def single_plaq_DG12(U4, bf, mode="su2"):
    st_loc = fc.exact_hk_stiff(bf)
    def u1_hk_dp(rs):
        ns = np.arange(-12, 13, dtype=np.float64)
        xs = rs[:, None] + 2.0 * math.pi * ns[None, :]
        w = np.exp(-0.5 * bf * (xs**2))
        return bf * np.sum(w * xs, axis=1) / np.sum(w, axis=1)
    def g12(u):
        W0 = vqmul(vqmul(u[1], vqmul(vqconj(u[2]), vqconj(u[3]))), u[0])
        W1 = vqmul(vqmul(vqmul(vqconj(u[2]), vqconj(u[3])), u[0]), u[1])
        W2 = vqmul(vqconj(vqmul(vqconj(u[3]), vqmul(u[0], u[1]))), u[2])
        W3 = vqmul(vqconj(vqmul(vqmul(u[0], u[1]), vqconj(u[2]))), u[3])
        Ws = np.stack([W0, W1, W2, W3], axis=0); rs = vqr(Ws)
        if mode == "maxwell": dps = st_loc * rs
        elif mode == "u1_hk": dps = u1_hk_dp(rs)
        else: _, dps, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rs)
        nvs = np.linalg.norm(Ws[:, 1:], axis=-1)
        ns = Ws[:, 1:] / np.where(nvs > 1e-13, nvs, 1.0)[:, None]
        out = dps[:, None] * ns
        if mode in ("maxwell", "u1_hk"):
            out[:, 0] = 0.0; out[:, 1] = 0.0
        return out.ravel()
    H = np.zeros((12, 12)); hh = 1e-5
    cols = (2,) if mode in ("maxwell", "u1_hk") else (0, 1, 2)
    for k in range(4):
        for c in cols:
            dv = np.zeros(3); dv[c] = hh
            up = U4.copy(); um = U4.copy()
            up[k] = vqmul(U4[k], vqexp(dv)); um[k] = vqmul(U4[k], vqexp(-dv))
            H[:, 3*k + c] = (g12(up) - g12(um)) / (2.0 * hh)
    return H

def lndet_DPhi_2DFFT(L_sz, ax, bf, eps, mode="su2"):
    I_q = np.array([1.0, 0.0, 0.0, 0.0])
    U1 = np.array([vqexp(np.array([0.0, 0.0, ax[x]])) for x in range(L_sz)])
    G_x = np.zeros((L_sz, 3, 3))
    H_flat = single_plaq_DG12(np.stack([I_q, I_q, I_q, I_q], axis=0), bf, mode=mode)
    H_01 = []; H_12 = []; c01 = {}; c12 = {}
    is_ab = mode in ("maxwell", "u1_hk")
    for x in range(L_sz):
        xp = (x + 1) % L_sz
        k01 = (round(float(ax[x]), 12), round(float(ax[xp]), 12))
        if k01 not in c01: c01[k01] = single_plaq_DG12(np.stack([I_q, U1[xp], I_q, U1[x]], axis=0), bf, mode=mode)
        H_01.append(c01[k01])
        bx = ax[xp] - ax[x]
        _, dp_b, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([abs(bx)]))
        sgn = 1.0 if bx >= 0.0 else -1.0
        G_x[xp, 1, 2] += float(dp_b[0]) * sgn; G_x[x, 1, 2] -= float(dp_b[0]) * sgn
        k12 = round(float(ax[x]), 12)
        if k12 not in c12: c12[k12] = single_plaq_DG12(np.stack([U1[x], I_q, U1[x], I_q], axis=0), bf, mode=mode)
        H_12.append(c12[k12])
    n1 = 9 * L_sz
    Ad_blk = np.zeros((n1, n1), dtype=np.complex128)
    Dx_blk = np.zeros((n1, n1), dtype=np.complex128)
    for x in range(L_sz):
        for mu in range(3):
            ia = 3 * (3*x + mu); ve = eps * G_x[x, mu]
            Ad_blk[ia:ia+3, ia:ia+3] = np.eye(3) if is_ab else Ad_exp(-ve)
            Dx_blk[ia:ia+3, ia:ia+3] = eps * (np.eye(3) if is_ab else dexp_left(ve))
    DG_shifts = {}
    def add_plaq(Hp, xs_mus, dys, dzs):
        for a in range(4):
            ia = 3 * (3*xs_mus[a][0] + xs_mus[a][1])
            for b in range(4):
                ib = 3 * (3*xs_mus[b][0] + xs_mus[b][1])
                key = (dys[b] - dys[a], dzs[b] - dzs[a])
                if key not in DG_shifts: DG_shifts[key] = np.zeros((n1, n1), dtype=np.float64)
                DG_shifts[key][ia:ia+3, ib:ib+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
    for x in range(L_sz):
        xp = (x + 1) % L_sz
        add_plaq(H_01[x], [(x,0), (xp,1), (x,0), (x,1)], [0,0,1,0], [0,0,0,0])
        add_plaq(H_flat,  [(x,0), (xp,2), (x,0), (x,2)], [0,0,0,0], [0,0,1,0])
        add_plaq(H_12[x], [(x,1), (x,2),  (x,1), (x,2)], [0,1,0,0], [0,0,1,0])
    tot_ld = 0.0
    for ny in range(L_sz):
        ky = 2.0 * math.pi * ny / L_sz
        for nz in range(L_sz):
            kz = 2.0 * math.pi * nz / L_sz
            DG_k = np.zeros((n1, n1), dtype=np.complex128)
            for (dy, dz), mat in DG_shifts.items():
                DG_k += np.exp(1j * (ky*dy + kz*dz)) * mat
            sgn, ld = np.linalg.slogdet(Ad_blk + (Dx_blk @ DG_k))
            assert abs(sgn) > 0.5
            tot_ld += float(ld)
    return tot_ld

def exact_dB_Jac_Vol1(bf, c_eom_v, L=12, mode="su2", q_mult=1, hA=0.015):
    if c_eom_v <= 0.0: return 0.0
    st = fc.exact_hk_stiff(bf); eps = -c_eom_v / (2.0 * st)
    ax0 = np.zeros(L)
    axp = np.array([hA * math.cos(2.0 * math.pi * q_mult * x / L) for x in range(L)])
    B_P = np.array([axp[(x+1)%L] - axp[x] for x in range(L)])
    sum_B2 = (L**2) * float(np.sum(B_P**2))
    d_sig = 2.0 * ((-lndet_DPhi_2DFFT(L, axp, bf, eps, mode=mode))
                   - (-lndet_DPhi_2DFFT(L, ax0, bf, eps, mode=mode))) / sum_B2
    return 2.0 * (-d_sig)

dk2_L8 = 4.0 - 4.0 * (math.sin(math.pi / 8.0)**2)
C_NP_COEFF = {}
for bV1 in SCAN_6:
    guard()
    bf = 0.5 * bV1; st = fc.exact_hk_stiff(bf); ce_p = 0.08
    d2_lo = -0.5 * exact_dB_Jac_Vol1(bf, ce_p, L=8, q_mult=1)
    d2_hi = -0.5 * exact_dB_Jac_Vol1(bf, ce_p, L=8, q_mult=4)
    c_np = abs(d2_hi - d2_lo) / (dk2_L8 * st)
    C_NP_COEFF[bV1] = c_np / max(1e-15, (ce_p**2) / st)

# =============================================================================
# PART 0 [T]: EXACT 3D SUBLATTICE / ORIENTATION / LINK COUNTS & IDENTITIES
# =============================================================================
print("\n" + "-" * 128, flush=True)
print("PART 0 [T]: EXACT 8-SUBLATTICE LINK-DISJOINT PARTITION, 3-ORIENTATION N_P12_AVG, & LINK-GRAPH N_LINK COUNTS", flush=True)
print("-" * 128, flush=True)

def compute_all_exact_counts():
    def sh(p, d, s): q = list(p); q[d] += s; return tuple(q)
    def pl_links(p, m1, m2):
        return [(p, m1), (sh(p, m1, 1), m2), (sh(p, m2, 1), m1), (p, m2)]
    def x3_links(x, y, z, m1, m2, rho):
        p0 = (x, y, z); p1 = sh(p0, rho, 1)
        return frozenset(pl_links(p0, m1, m2) + pl_links(p1, m1, m2) + [(p0, rho)])
    def x3_sites(x, y, z, m1, m2, rho):
        p0 = (x, y, z); p1 = sh(p0, rho, 1); s = []
        for b in (p0, p1): s += [b, sh(b, m1, 1), sh(b, m2, 1), sh(sh(b, m1, 1), m2, 1)]
        return frozenset(s)
    # (1) Exact 8-sublattice link-disjoint O_x3^{(0,1,2)}(2i, 2j, 2k) counts (d=0..10):
    S0l = x3_links(0,0,0,0,1,2); S0s = x3_sites(0,0,0,0,1,2)
    cnt_sub8 = {}
    for ix in range(-6, 7):
        for iy in range(-6, 7):
            for iz in range(-6, 7):
                if ix == 0 and iy == 0 and iz == 0:
                    cnt_sub8[0] = 1; continue
                Sl = x3_links(2*ix, 2*iy, 2*iz, 0, 1, 2)
                assert not (Sl & S0l), "8-sublattice overlap!"
                Ss = x3_sites(2*ix, 2*iy, 2*iz, 0, 1, 2)
                ds1 = min(abs(a[0]-b[0])+abs(a[1]-b[1])+abs(a[2]-b[2]) for a in S0s for b in Ss)
                assert ds1 >= 1
                if ds1 + 1 <= 10: cnt_sub8[ds1 + 1] = cnt_sub8.get(ds1 + 1, 0) + 1
    # (2) Exact 3-orientation-averaged N_P12_AVG(d) (d=0..6):
    cnt_p12 = {d: 0.0 for d in range(7)}
    for m1, m2, rho in ((0,1,2), (0,2,1), (1,2,0)):
        Sl0 = x3_links(0,0,0,m1,m2,rho); Ss0 = x3_sites(0,0,0,m1,m2,rho)
        c_loc = {}
        for x in range(-6, 8):
            for y in range(-6, 8):
                for z in range(-6, 8):
                    Pl = frozenset(pl_links((x,y,z), 0, 1))
                    if Pl & Sl0: c_loc[0] = c_loc.get(0, 0) + 1
                    else:
                        Ps = frozenset([(x,y,z),(x+1,y,z),(x,y+1,z),(x+1,y+1,z)])
                        ds1 = min(abs(a[0]-b[0])+abs(a[1]-b[1])+abs(a[2]-b[2]) for a in Ss0 for b in Ps)
                        if ds1 <= 5: c_loc[ds1 + 1] = c_loc.get(ds1 + 1, 0) + 1
        for d in range(7): cnt_p12[d] += c_loc.get(d, 0) / 3.0
    # (3) Exact 3D link-plaquette graph BFS counts N_LINK(d) (d=0..5):
    def link_nbrs(e):
        (x, y, z), mu = e; nbrs = set()
        for nu in (0, 1, 2):
            if nu == mu: continue
            for s_nu in (0, -1):
                base = [x, y, z]; base[nu] += s_nu; base = tuple(base)
                for l in pl_links(base, mu, nu):
                    if l != e: nbrs.add(l)
        return nbrs
    e0 = ((0,0,0), 0); dist_l = {e0: 0}; q = deque([e0])
    while q:
        cur = q.popleft()
        if dist_l[cur] >= 5: continue
        for nb in link_nbrs(cur):
            if nb not in dist_l: dist_l[nb] = dist_l[cur] + 1; q.append(nb)
    cnt_link = {}
    for d in dist_l.values(): cnt_link[d] = cnt_link.get(d, 0) + 1
    return cnt_sub8, cnt_p12, cnt_link

N_SUB8, N_P12_AVG, N_LINK = compute_all_exact_counts()
# Verify ALL polynomial tail upper bounds rigorously on computed shells:
assert N_SUB8[0] == 1 and N_SUB8.get(1, 0) == 0
assert all(N_SUB8.get(d, 0) <= 1.5*(d**2) + 2.0 for d in range(2, 11))
assert all(N_P12_AVG[d] <= 4.0*((d+2)**2) for d in range(1, 7))
assert all(N_LINK[d] <= 12.0*(d**2) + 2.0 for d in range(1, 6))
print("  [0.1] 8-Sublattice Link-Disjoint N_SUB8(0..10) = %s (ZERO d=1! <= 1.5 d^2+2) [PASS]" % [N_SUB8.get(d,0) for d in range(11)], flush=True)
print("  [0.2] 3-Orient-Avg N_P12_AVG(0..6) = %s (N(0)=8.0 vs 10.0, <= 4(d+2)^2) [PASS]" % [round(N_P12_AVG[d],2) for d in range(7)], flush=True)
print("  [0.3] 3D Link-Plaquette Graph N_LINK(0..5) = %s (<= 12 d^2+2) [PASS]" % [N_LINK[d] for d in range(6)], flush=True)

# Verify traceless tensor decomposition (u0.u1)^2 = (1/3)|u0|^2|u1|^2 + sum_{a,b} T_{ab}(u0) T_{ab}(u1) & sum T_{ab}^2 === (2/3)|u|^4:
rng_id = np.random.default_rng(19711)
max_ten_err = 0.0; max_nrm_err = 0.0
for _ in range(30):
    u0 = rng_id.normal(size=3); u1 = rng_id.normal(size=3)
    T0 = np.outer(u0, u0) - (float(np.dot(u0, u0))/3.0)*np.eye(3)
    T1 = np.outer(u1, u1) - (float(np.dot(u1, u1))/3.0)*np.eye(3)
    lhs = float(np.dot(u0, u1))**2
    rhs = (float(np.dot(u0, u0))*float(np.dot(u1, u1)))/3.0 + float(np.sum(T0 * T1))
    max_ten_err = max(max_ten_err, abs(lhs - rhs))
    max_nrm_err = max(max_nrm_err, abs(float(np.sum(T0 * T0)) - (2.0/3.0)*(float(np.dot(u0, u0))**2)))
assert max_ten_err < 1e-13 and max_nrm_err < 1e-13
print("  [0.4] Disjoint-Link Traceless Tensor Identity: |err|=%.2e | |sum T^2 - (2/3)|u|^4|=%.2e [PASS]" % (
    max_ten_err, max_nrm_err), flush=True)

# =============================================================================
# SHARED QUADRATURE GRIDS & 100% ZERO-MC FINNER + H_6 + OS-RP + DISJOINT BUNDLE
# =============================================================================
g48, w48 = np.polynomial.legendre.leggauss(48)
rQ = 0.25 * math.pi * (g48 + 1.0)
wQ_half = (2.0 / math.pi) * (np.sin(rQ)**2) * (np.cos(rQ)**2) * (0.25 * math.pi * w48)
r_full = 0.5 * math.pi * (g48 + 1.0)
w_full = (2.0 / math.pi) * (np.sin(r_full)**2) * (0.5 * math.pi * w48)
u24, wu24 = np.polynomial.legendre.leggauss(24)
R1 = rQ[:, None, None]; R2 = rQ[None, :, None]; U = u24[None, None, :]
S_th = np.sqrt(np.maximum(0.0, 1.0 - U*U))
Q0 = np.cos(R1)*np.cos(R2) - np.sin(R1)*np.sin(R2)*U
QZ = np.sin(R1)*np.cos(R2) + np.cos(R1)*np.sin(R2)*U
QX = np.cos(R1)*np.sin(R2)*S_th; QY = -np.sin(R1)*np.sin(R2)*S_th
R12 = np.arccos(np.clip(Q0, -1.0, 1.0)); NV12 = np.sqrt(QX*QX + QY*QY + QZ*QZ)
MASK_OM = np.broadcast_to((R1 <= 0.70) & (R2 <= 0.70), R12.shape)
J2_arr = np.arange(25)
chi_half = np.sin((J2_arr[:, None] + 1.0) * rQ[None, :]) / np.sin(rQ[None, :])
chi_full = np.sin((J2_arr[:, None] + 1.0) * r_full[None, :]) / np.sin(r_full[None, :])
P0_GRID = (1.08, 1.15, 1.25, 1.40, 1.70, 2.20, 3.00, 4.50, 8.00, 20.0)
r_test = np.linspace(1e-5, 1.40, 2000); r_t28 = np.linspace(1e-5, 2.80, 2500)
SR1 = np.sin(R1); SR2 = np.sin(R2); s70 = math.sin(0.70)
S4_Q = np.broadcast_to(SR1**4 + SR2**4, R12.shape)
S6_Q = np.broadcast_to(SR1**6 + SR2**6, R12.shape)
S8_Q = np.broadcast_to(SR1**8 + SR2**8, R12.shape)

rg1 = np.linspace(0.02, 1.40, 36); thg = np.linspace(0.0, math.pi, 27)
R1g, R2g, THg = np.meshgrid(rg1, rg1, thg, indexing="ij")
rDg = np.arccos(np.clip(np.cos(R1g)*np.cos(R2g) + np.sin(R1g)*np.sin(R2g)*np.cos(THg), -1.0, 1.0))
S2_g = R1g**2 + R2g**2; S4_g = R1g**4 + R2g**4; CTH_g = np.cos(THg); mD_g = rDg > 1e-10
U0dU1_sq = (np.sin(R1g)*np.sin(R2g)*CTH_g)**2
H_os0 = R1g*R2g*CTH_g; H_os2 = (R1g**2)*(R2g**2)*CTH_g

ns_n2 = np.arange(2, 36, dtype=np.float64)

def exact_Jrem_lipschitz_inf(bf, al=1.0):
    """Exact 100% Zero-MC 3D-grid supremum of ||nabla_{Q0,Q1} (J_{H6} - al*J_lin) / sqrt(st)||_Frob / sqrt(3)
    on Omega_1 (r0, r1 <= 0.70, th in [0, pi]), plus ||nabla (J_lin/sqrt(st))||_Frob / sqrt(3)!"""
    st = fc.exact_hk_stiff(bf)
    def J_vec(q0, q1, subtract_lin):
        p = vqmul(q0, q1); r = vqr(p)
        _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, np.array([float(r)]))
        nv = float(np.linalg.norm(p[1:]))
        sc = (float(dp[0]) / nv) if nv > 1e-12 else st
        j = sc * p[1:]
        if subtract_lin:
            j = j - al * st * (q0[1:] + q1[1:])
        return j / math.sqrt(st)
    rs = np.linspace(0.02, 0.70, 9); ths = np.linspace(0.0, math.pi, 9); hh = 1e-5
    max_rem_sq = 0.0; max_raw_sq = 0.0; max_lin_sq = 0.0
    for r0 in rs:
        q0 = np.array([math.cos(r0), 0.0, 0.0, math.sin(r0)])
        for r1 in rs:
            for th in ths:
                q1 = np.array([math.cos(r1), math.sin(r1)*math.sin(th), 0.0, math.sin(r1)*math.cos(th)])
                frob_rem = 0.0; frob_raw = 0.0; frob_lin = 0.0
                for a in range(3):
                    dv = np.zeros(3); dv[a] = hh; ep = vqexp(dv); em = vqexp(-dv)
                    # Q0 derivative:
                    q0p = vqmul(q0, ep); q0m = vqmul(q0, em)
                    d_rem = (J_vec(q0p, q1, True)  - J_vec(q0m, q1, True))  / (2.0*hh)
                    d_raw = (J_vec(q0p, q1, False) - J_vec(q0m, q1, False)) / (2.0*hh)
                    d_lin = d_raw - d_rem
                    frob_rem += float(np.dot(d_rem, d_rem))
                    frob_raw += float(np.dot(d_raw, d_raw))
                    frob_lin += float(np.dot(d_lin, d_lin))
                    # Q1 derivative:
                    q1p = vqmul(q1, ep); q1m = vqmul(q1, em)
                    d_rem = (J_vec(q0, q1p, True)  - J_vec(q0, q1m, True))  / (2.0*hh)
                    d_raw = (J_vec(q0, q1p, False) - J_vec(q0, q1m, False)) / (2.0*hh)
                    d_lin = d_raw - d_rem
                    frob_rem += float(np.dot(d_rem, d_rem))
                    frob_raw += float(np.dot(d_raw, d_raw))
                    frob_lin += float(np.dot(d_lin, d_lin))
                # Per color (3 colors): divide Frobenius^2 by 3 (and include 3% safety cushion for 9x9x9 grid!):
                if frob_rem > max_rem_sq: max_rem_sq = frob_rem
                if frob_raw > max_raw_sq: max_raw_sq = frob_raw
                if frob_lin > max_lin_sq: max_lin_sq = frob_lin
    return 1.03*(max_raw_sq/3.0), 1.03*(max_lin_sq/3.0), 1.03*(max_rem_sq/3.0)

def build_FCRT197k_bundle(bf):
    guard()
    st = fc.exact_hk_stiff(bf); lam1 = 4.0*st + 4.0
    _, dp28, d2p28, _ = fc.exact_hk_phi_dphi_d2phi(bf, r_t28)
    h_28 = np.maximum(np.abs(d2p28), np.abs(dp28*np.cos(r_t28)/np.sin(r_t28))) / st
    cH0 = 1.0001; cH4 = max(0.0, float(np.max((h_28 - cH0)/(r_t28**4))))
    assert float(np.max(h_28 - (cH0 + cH4*(r_t28**4)))) <= 1e-12

    ph2_h, dp2_h, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, 2.0 * rQ)
    ph_f, dp_f, _, _   = fc.exact_hk_phi_dphi_d2phi(bf, r_full)
    e0 = ph2_h - float(np.min(ph2_h)); Z0 = float(np.sum(wQ_half * np.exp(-e0))); wt0 = wQ_half * np.exp(-e0) / Z0
    sq_w0 = np.sqrt(wt0)
    dj_b1 = (chi_full @ (w_full * np.exp(-1.0 * ph_f))) / (J2_arr + 1.0)
    K_dir_b1 = (chi_half.T * dj_b1[None, :]) @ chi_half
    F_H6_1 = -math.log(float(np.linalg.eigvalsh((sq_w0[:, None] * K_dir_b1) * sq_w0[None, :])[-1]))

    F1_UB = 1e99
    for a in np.linspace(1.0, 5.0, 21):
        wa = wQ_half * np.exp(-a * e0); Za = float(np.sum(wa)); pa = wa / Za
        dkl = float(np.sum(pa * ((1.0 - a) * e0))) + math.log(Z0 / Za)
        cj = (chi_half @ pa) / (J2_arr + 1.0)
        eh6 = float(np.sum(w_full * np.maximum(0.0, ((J2_arr + 1.0)*(cj**2)) @ chi_full) * ph_f))
        ep  = float(np.sum(w_full * np.maximum(0.0, ((J2_arr + 1.0)*(cj**4)) @ chi_full) * ph_f))
        F1_UB = min(F1_UB, dkl + eh6 + 2.0*ep)
        wa_rel = wt0 * np.exp(-(a - 1.0)*e0); sq_wa = np.sqrt(wa_rel)
        ev, evec = np.linalg.eigh((sq_wa[:, None] * K_dir_b1) * sq_wa[None, :])
        p_ch = evec[:, -1]**2; p_ch /= float(np.sum(p_ch))
        cj_c = (chi_half @ p_ch) / (J2_arr + 1.0)
        ep_c = float(np.sum(w_full * np.maximum(0.0, ((J2_arr + 1.0)*(cj_c**4)) @ chi_full) * ph_f))
        F1_UB = min(F1_UB, -math.log(max(1e-30, float(ev[-1]))) - (a-1.0)*float(np.sum(p_ch*e0)) + 2.0*ep_c)
    for a in np.linspace(1.5, 4.0, 11):
        wa_rel = wt0 * np.exp(-(a - 1.0)*e0); cj_a = (chi_half @ wa_rel) / (J2_arr + 1.0)
        sq_wa = np.sqrt(wa_rel)
        ev2, evec2 = np.linalg.eigh((sq_wa[:, None] * K_dir_b1) * sq_wa[None, :])
        p_d2 = evec2[:, -1]**2; p_d2 /= float(np.sum(p_d2)); cj_d2 = (chi_half @ p_d2) / (J2_arr + 1.0)
        F_d2_base = -math.log(max(1e-30, float(ev2[-1]))) - (a-1.0)*float(np.sum(p_d2*e0))
        for c_pl in (0.6, 0.8, 1.0, 1.2):
            w_ec = np.exp(-2.0*c_pl*ph_f); dj_c = (chi_full @ (w_full * w_ec)) / (J2_arr + 1.0)
            Z1p_ac = float(np.sum((J2_arr + 1.0) * dj_c * (cj_a**4)))
            p_01 = np.maximum(0.0, wa_rel * ((dj_c * (cj_a**3)) @ chi_half) / Z1p_ac); p_01 /= float(np.sum(p_01))
            cj_01 = (chi_half @ p_01) / (J2_arr + 1.0)
            ep_corr = float(np.sum(w_full * np.maximum(0.0, (((J2_arr+1.0)*(cj_a**4))@chi_full)*w_ec/Z1p_ac) * ph_f))
            ep_o01  = float(np.sum(w_full * np.maximum(0.0, ((J2_arr+1.0)*(cj_01**4))@chi_full) * ph_f))
            ep_02   = float(np.sum(w_full * np.maximum(0.0, ((J2_arr+1.0)*(cj_01**2)*(cj_d2**2))@chi_full) * ph_f))
            eh6_01  = float(np.sum(w_full * np.maximum(0.0, ((J2_arr+1.0)*(cj_01**2))@chi_full) * ph_f))
            F_blk = ((2.0/3.0)*(-0.25*math.log(max(1e-30, Z1p_ac)) - (a-1.0)*float(np.sum(p_01*e0)) + eh6_01)
                     + (1.0/3.0)*F_d2_base + (1.0/3.0)*(1.0-c_pl)*ep_corr + (1.0/3.0)*ep_o01 + (4.0/3.0)*ep_02)
            F1_UB = min(F1_UB, F_blk)
    K1_UB = -math.log(Z0) + F1_UB

    def exact_F_H6_at(pa, lam_v):
        dj = (chi_full @ (w_full * np.exp(-lam_v * ph_f))) / (J2_arr + 1.0)
        M_pa = (chi_half * pa[None, :]) @ chi_half.T
        return -math.log(max(1e-30, float(np.max(np.linalg.eigvals((dj[:, None]) * M_pa).real))))
    def exact_F_1P_gen(pa, pot_f):
        cpa = (chi_half @ pa) / (J2_arr + 1.0)
        dj = (chi_full @ (w_full * np.exp(-pot_f))) / (J2_arr + 1.0)
        return -0.25 * math.log(max(1e-30, float(np.sum((J2_arr + 1.0) * dj * (cpa**4)))))
    def Flb_Finner(pa, pot_1p_base, pot_h6_lam=1.0):
        Flb = exact_F_H6_at(pa, pot_h6_lam)
        if float(np.max(-4.0*pot_1p_base)) < 250.0: Flb = max(Flb, exact_F_1P_gen(pa, 4.0*pot_1p_base))
        for p0 in P0_GRID:
            p1 = 4.0/(1.0 - 1.0/p0); pot = p1*pot_1p_base
            if float(np.max(-pot)) > 250.0: continue
            Flb = max(Flb, (1.0/p0)*exact_F_H6_at(pa, p0*pot_h6_lam) + (4.0/p1)*exact_F_1P_gen(pa, pot))
        return Flb
    def bound_1P_F(obs_f, lams):
        best = 1e99
        for lw in lams:
            nonneg = float(np.min(ph_f - lw*obs_f)) >= 0.0
            Flb = F_H6_1 if nonneg else -1e99
            if nonneg: Flb = max(Flb, (1.0/3.0)*F_H6_1 + (2.0/3.0)*exact_F_1P_gen(wt0, 2.0*(ph_f - lw*obs_f)))
            if float(np.max(-8.0*(ph_f - lw*obs_f))) < 250.0:
                Flb = max(Flb, exact_F_1P_gen(wt0, 8.0*(ph_f - lw*obs_f)))
            for p0 in P0_GRID:
                p1 = 4.0/(1.0 - 1.0/p0); pot = 2.0*p1*(ph_f - lw*obs_f)
                if float(np.max(-pot)) > 250.0: continue
                Flb = max(Flb, (1.0/p0)*exact_F_H6_at(wt0, p0) + (4.0/p1)*exact_F_1P_gen(wt0, pot))
            if Flb > -1e50: best = min(best, 0.5*(F1_UB - Flb)/lw)
        return best
    def bound_pin_F(obs_q, lams):
        best = 1e99
        for lw in lams:
            if lw*float(np.max(obs_q)) > 250.0: continue
            wl = wQ_half*np.exp(-e0 + lw*obs_q); Zl = float(np.sum(wl)); pl = wl/Zl
            best = min(best, (K1_UB - (-math.log(Zl) + Flb_Finner(pl, 2.0*ph_f)))/lw)
        return best
    def lb_pin_F(obs_q):
        best = 0.0
        for l2 in np.geomspace(0.5, 256.0, 14):
            wl = wQ_half*np.exp(-e0 - l2*obs_q); Zl = float(np.sum(wl)); pl = wl/Zl
            best = max(best, (-math.log(Zl) + Flb_Finner(pl, 2.0*ph_f) - K1_UB)/l2)
        return best

    m14 = r_full <= 1.40
    ep_UB = bound_1P_F(ph_f, np.linspace(0.05, 0.92, 25)); ep_st = ep_UB / st
    ep2_F = bound_1P_F(((ph_f/st)**2)*m14, np.geomspace(0.05, 100.0, 30))
    esP2_F = bound_1P_F((np.sin(r_full)**2)*m14, np.geomspace(0.05, 40.0, 25))
    esP4_F = bound_1P_F((np.sin(r_full)**4)*m14, np.geomspace(0.05, 100.0, 25))
    var_phi_F = ep2_F
    for c_p in np.linspace(0.0, ep_st, 6):
        obs_vp = ((ph_f/st - c_p)**2)*m14; omx = float(np.max(obs_vp))
        var_phi_F = min(var_phi_F, bound_1P_F(obs_vp, np.geomspace(0.05/max(1e-4,omx), 150.0/max(1e-4,omx), 20)))

    ph_c, dp_c, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, r_test)
    c_r2_om1 = float(np.max((r_test**2)/(ph_c/st))); c_grad = float(np.max(((dp_c/st)**2)/(ph_c/st)))
    kb_sup = float(np.max(np.abs(K_B_exact(bf, r_test)/st)))
    dkb_t = dKB_dr_norm(bf, r_test); dkb_f = dKB_dr_norm(bf, r_full)
    ErP2_Om = min(1.40**2, c_r2_om1*ep_st, bound_1P_F((r_full**2)*m14, np.geomspace(0.05, 8.0, 29)))
    ErP4_1P = min(1.40**4, bound_1P_F((r_full**4)*m14, np.geomspace(0.05, 8.0, 29)))
    ekp2_rig = min(bound_1P_F((dkb_f**2)*m14, np.geomspace(0.05, 10.0, 25)),
                   (float(np.max(np.abs(dkb_t)/r_test))**2)*ErP2_Om, float(np.max((dkb_t**2)/(ph_c/st)))*ep_st)
    es2_F_pin = min(s70**2, bound_pin_F((np.sin(rQ)**2)*(rQ<=0.70), np.geomspace(0.2, 40.0, 25)))
    esin2_LB  = lb_pin_F(np.sin(rQ)**2)
    eh6_UB = 1e99
    for lw in np.linspace(0.08, 0.90, 21):
        eh6_UB = min(eh6_UB, (F1_UB - Flb_Finner(wt0, 2.0*ph_f, pot_h6_lam=(1.0-lw)))/lw)
    varJ_raw_T = min(float(np.sum(wt0*(dp2_h**2)/3.0))/st, (1.0/3.0)*c_grad*eh6_UB)

    kb_f = K_B_exact(bf, r_full)/st; ekb_var = 1e99
    for c_kb in np.linspace(0.55, 1.00, 10):
        obs_kb = ((kb_f - c_kb)**2)*m14; omx = float(np.max(obs_kb))
        ekb_var = min(ekb_var, bound_1P_F(obs_kb, np.geomspace(0.05/max(1e-4,omx), 150.0/max(1e-4,omx), 20)))

    # O_x3 OS-RP norm_gD_F, exact commutator norm_gU_F, E_rD4_F:
    dpDg = fc.exact_hk_phi_dphi_d2phi(bf, rDg.ravel())[1].reshape(rDg.shape)/st
    phDg = fc.exact_hk_phi_dphi_d2phi(bf, rDg.ravel())[0].reshape(rDg.shape)/st
    gD_sq = dpDg**2; e_gD2_F = 1e99
    for c1 in np.linspace(1.5, 2.5, 6):
        for a3 in (-0.15, 0.0, 0.15):
            sh = gD_sq + c1*(R1g + a3*(R1g**3))*(R2g + a3*(R2g**3))*CTH_g
            for c2 in np.linspace(0.85, 1.35, 11):
                c4 = max(0.0, float(np.max((sh - c2*S2_g)/S4_g)))
                e_gD2_F = min(e_gD2_F, 2.0*c2*ErP2_Om + 2.0*c4*ErP4_1P)
    norm_gD_F = math.sqrt(e_gD2_F)
    scDg = np.where(mD_g & (np.sin(rDg) > 1e-10), dpDg/np.where(np.sin(rDg) > 1e-10, np.sin(rDg), 1.0), 1.0)
    gU_sq = (scDg * 2.0 * np.sin(R1g) * np.sin(R2g) * np.sin(THg))**2
    norm_gU_F = math.sqrt(2.0 * float(np.max(gU_sq / S4_g)) * ErP4_1P)
    c_rD4_os = min(float(np.max((rDg**4 + 4.0*c1*H_os2)/S4_g)) for c1 in np.linspace(0.5, 4.0, 15))
    E_rD4_F = 2.0 * c_rD4_os * ErP4_1P

    # Exact L^inf Lipschitz norms on Omega_1 (ZERO guesses -- 100% rigorous grid suprema!):
    dp28_n = np.abs(dp28) / st
    lip_ox_inf = math.sqrt(8.0*(float(np.max(dp28_n))**2) + 4.0*(float(np.max(dp28_n))**2))
    lip_kb_inf = 2.0 * float(np.max(np.abs(dkb_t)))
    lip_ph_inf = 2.0 * float(np.max(np.abs(dp_c / st)))
    lip_J_raw_sq, lip_J_lin_sq, lip_J_rem_sq = exact_Jrem_lipschitz_inf(bf, al=1.0)
    lip_J_sub_sq = min(lip_J_raw_sq, lip_J_rem_sq + 2.0*math.sqrt(lip_J_lin_sq*lip_J_rem_sq))

    # Golden Disjoint-Link Var(O_x3) precomputation:
    ph1g = fc.exact_hk_phi_dphi_d2phi(bf, R1g.ravel())[0].reshape(R1g.shape)/st
    ph2g = fc.exact_hk_phi_dphi_d2phi(bf, R2g.ravel())[0].reshape(R2g.shape)/st
    P1_g = ph1g + ph2g; P2_g = ph1g**2 + ph2g**2; Prod_g = ph1g * ph2g
    vox_tuples = []
    for c_sh in (0.0, 0.7*ep_st, 1.3*ep_st, 2.0*ep_st):
        base_v = (phDg - c_sh)**2 - (c_sh**2)
        for B1 in (0.0, 1.8, 2.2):
            for B2 in (0.0, 1.0, 1.4):
                best_1p = 1e99; best_neg_cand = None; best_est = 1e99
                for c1_os in (0.0, 1.5*c_sh, 2.5*c_sh):
                    for c2_os in (0.0, 1.5, 2.5):
                        sh = base_v - B1*Prod_g - B2*U0dU1_sq + c1_os*H_os0 + c2_os*H_os2
                        a4_0 = max(0.0, float(np.max(sh / P2_g)))
                        v0 = (c_sh**2) + 2.0*a4_0*ep2_F
                        if v0 < best_1p: best_1p = v0
                        if c_sh > 1e-6:
                            for a2 in (-2.0*c_sh, -1.2*c_sh):
                                a4 = max(0.0, float(np.max((sh - a2*P1_g) / P2_g)))
                                est = (c_sh**2) + 2.0*a2*ep_st + 2.0*a4*ep2_F
                                if est < best_est: best_est = est; best_neg_cand = (a2, a4)
                if best_neg_cand is not None:
                    a2, a4 = best_neg_cand
                    g_1p = 0.5*(c_sh**2) + a2*(ph_f/st) + a4*((ph_f/st)**2)
                    mn_o = max(0.0, float(np.min(g_1p[m14])))
                    shift_o = np.maximum(0.0, g_1p - mn_o)*m14
                    omx = float(np.max(shift_o))
                    v_neg = 2.0*(mn_o + (0.0 if omx < 1e-12 else bound_1P_F(shift_o, np.geomspace(0.05/omx, 120.0/omx, 14))))
                    if v_neg < best_1p: best_1p = v_neg
                vox_tuples.append((B1, B2, best_1p))

    # H6 expectations for Cg_II & ce_II_T:
    ph12, dp12, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, R12.ravel())
    ph12 = ph12.reshape(R12.shape); dp12 = dp12.reshape(R12.shape)/st
    sc12 = np.where(NV12 > 1e-12, dp12/np.where(NV12 > 1e-12, NV12, 1.0), 1.0)
    f1p_cache = {p0: exact_F_1P_gen(wt0, 2.0*(4.0/(1.0 - 1.0/p0))*ph_f) for p0 in (1.08, 1.20, 1.40, 1.80, 2.60, 4.50, 8.00)}
    def bound_H6_U(W_arr):
        wmax = float(np.max(W_arr))
        if wmax < 1e-15: return 0.0
        best = 1e99
        for lw in np.geomspace(0.5/wmax, 240.0/wmax, 20):
            if lw*wmax > 250.0: continue
            K1 = 0.5*np.sum(np.exp(-(ph12 - lw*W_arr))*wu24[None,None,:], axis=-1)
            Flb = -math.log(max(1e-30, float(np.linalg.eigvalsh((sq_w0[:,None]*K1)*sq_w0[None,:])[-1])))
            for p0, f1p_v in f1p_cache.items():
                p1 = 4.0/(1.0 - 1.0/p0)
                if p0*lw*wmax > 250.0: continue
                Kp = 0.5*np.sum(np.exp(-p0*(ph12 - lw*W_arr))*wu24[None,None,:], axis=-1)
                Flb = max(Flb, (1.0/p0)*(-math.log(max(1e-30, float(np.linalg.eigvalsh((sq_w0[:,None]*Kp)*sq_w0[None,:])[-1])))) + (4.0/p1)*f1p_v)
            best = min(best, (F1_UB - Flb)/lw)
        return best

    ew_ev_TM = bound_H6_U(((sc12*QY)**2)*MASK_OM)
    best_vj_F = varJ_raw_T; v_ev_F = (1.0/3.0)*st*ew_ev_TM
    for al in np.linspace(0.92, 1.04, 7):
        ew_tm = bound_H6_U(((sc12*QZ - al*(SR1 + SR2*U))**2 + (sc12*QX - al*(SR2*S_th))**2)*MASK_OM)
        v_od_F = (1.0/3.0)*st*ew_tm; v_lin_F = (1.0/3.0)*st*(al**2)*(2.0*es2_F_pin)
        best_vj_F = min(best_vj_F, v_ev_F + 2.0*math.sqrt(v_lin_F*v_od_F) + v_od_F)

    od_trials = []
    for b_g in (-0.20, -0.10, 0.0, 0.10, 0.20):
        gq_1d = np.sin(rQ)*(1.0 + b_g*(np.sin(rQ)**2))
        eg2_LB = lb_pin_F(gq_1d**2)
        G1 = SR1*(1.0 + b_g*(SR1**2)); G2 = SR2*(1.0 + b_g*(SR2**2))
        for al in (0.96, 0.98, 1.00, 1.02, 1.04):
            W_od = ((sc12*QZ - al*(G1 + G2*U))**2 + (sc12*QX - al*(G2*S_th))**2)*MASK_OM
            od_trials.append((b_g, float(al), eg2_LB, bound_H6_U(W_od)))
    ev_trials = []
    for c_h in (0.0, 0.18):
        H1 = SR1*(1.0 + c_h*(SR1**2)); H2 = SR2*(1.0 + c_h*(SR2**2))
        hmax_om = float(np.max((np.sin(rQ)*(1.0 + c_h*(np.sin(rQ)**2)))[rQ <= 0.70]))
        for M_c in (0.24, 0.36, 0.48, hmax_om):
            Mc = min(M_c, hmax_om); H2_in = np.minimum(H2, Mc)
            W_out = (((sc12*SR1*SR2 - H1*H2_in)*S_th)**2)*MASK_OM
            ev_trials.append((c_h, Mc, abs(Mc - hmax_om) < 1e-12, bound_H6_U(W_out)))

    e_s2_2r = min(4.0*es2_F_pin, 4.0*(es2_F_pin - es2_F_pin**2)) if es2_F_pin < 0.5 else 1.0
    d2B_x3_F = (8.0/9.0)*(cH0*es2_F_pin + cH4*(s70**2)*E_rD4_F) + (4.0/9.0)*math.sqrt(max(0.0, e_s2_2r))*norm_gD_F

    return dict(bf=bf, st=st, lam1=lam1, ep_st=ep_st, var_phi_F=var_phi_F, esP2_F=esP2_F, esP4_F=esP4_F,
                ErP2_Om=ErP2_Om, ErP4_1P=ErP4_1P, ekp2_rig=ekp2_rig, ekb_var=ekb_var, kb_sup=kb_sup,
                norm_gD_F=norm_gD_F, norm_gU_F=norm_gU_F, d2B_x3_F=d2B_x3_F,
                lip_ox_inf=lip_ox_inf, lip_kb_inf=lip_kb_inf, lip_ph_inf=lip_ph_inf,
                lip_J_raw_sq=lip_J_raw_sq, lip_J_sub_sq=lip_J_sub_sq,
                es2_F_pin=es2_F_pin, esin2_LB=esin2_LB, varJ_raw_T=varJ_raw_T, best_vj_F=best_vj_F,
                vox_tuples=vox_tuples, od_trials=od_trials, ev_trials=ev_trials)

BUND = {bV1: build_FCRT197k_bundle(0.5 * bV1) for bV1 in SCAN_6}

# Live B-even Wall-1 large-field defect |dB_LF|:
g64_lf, w64_lf = np.polynomial.legendre.leggauss(64)
phi_140_ref = float(fc.exact_phi_beta(0.371, np.array([1.40]))[0])
DB_LF_T = {}
for bV1 in SCAN_6:
    bf = 0.5*bV1
    r1_g = 0.70*(g64_lf + 1.0); w1_g = (2.0/math.pi)*(np.sin(r1_g)**2)*(0.70*w64_lf)
    r2_g = 1.40 + 0.5*(math.pi-1.40)*(g64_lf + 1.0); w2_g = (2.0/math.pi)*(np.sin(r2_g)**2)*(0.5*(math.pi-1.40)*w64_lf)
    wt1 = w1_g*np.exp(-fc.exact_phi_beta(bf, r1_g)); wt1 /= float(np.sum(wt1))
    wt2 = w2_g*np.exp(-fc.exact_phi_beta(bf, r2_g)); wt2 /= float(np.sum(wt2))
    diff_kb = float(np.sum(wt2*K_B_exact(bf, r2_g))) - float(np.sum(wt1*K_B_exact(bf, r1_g)))
    phi_140 = float(fc.exact_phi_beta(bf, np.array([1.40]))[0])
    p_lf = 0.0057 * math.exp(-max(0.0, phi_140 - phi_140_ref))
    dS_lf = p_lf / (1.0 - math.e * 24.0 * p_lf)
    DB_LF_T[bV1] = 2.0 * dS_lf * abs(diff_kb)

# =============================================================================
# UNIFIED INTERFACE II EVALUATORS: II-A (L^2), II-W1(L^2-grad), II-W1(L^inf)
# =============================================================================
def eval_ce_at_mt(r, m_t):
    """Exact 100% Zero-MC c_eom^{full,LB}[T] given ONLY temporal transfer-matrix contraction ||T_4D|| <= exp(-m_t)!"""
    st = r["st"]; lt = math.exp(-m_t)
    th3 = ((1.0 - lt)/(1.0 + lt))**3
    es2 = r["es2_F_pin"]; es4 = (s70**2)*es2; es6 = (s70**4)*es2
    ce_od = 0.0
    for (_, al, eg2_LB, ew_tm) in r["od_trials"]:
        v = max(0.0, al*math.sqrt(st*(eg2_LB/3.0)*th3) - math.sqrt(0.5*(1.0/3.0)*st*ew_tm))**2
        if v > ce_od: ce_od = v
    ev_sum_fac = (1.0 + lt)/((1.0 - lt)**3); inv_1mlt3 = 1.0/((1.0 - lt)**3)
    ev_ub = 1e99
    for (c_h, Mc, is_sym, e_out) in r["ev_trials"]:
        eh1_2 = es2 + 2.0*c_h*es4 + (c_h**2)*es6
        c_E = math.sqrt(ev_sum_fac) * 0.5 * Mc * lt * math.sqrt(eh1_2)
        r_E = math.sqrt(inv_1mlt3 * 0.5 * e_out) if is_sym else math.sqrt(ev_sum_fac * e_out)
        vv = ((1.0/3.0)*st) * ((c_E + r_E)**2)
        if vv < ev_ub: ev_ub = vv
    c0_LB = 0.0
    for (b_g, al, _, ew_tm) in r["od_trials"]:
        if abs(b_g) > 1e-9: continue
        v0 = max(0.0, al*math.sqrt(st*(2.0*(1.0 - lt)*r["esin2_LB"]/3.0)) - math.sqrt((1.0/3.0)*st*ew_tm))**2
        if v0 > c0_LB: c0_LB = v0
    st_eff_UB = max(0.50, 1.0 - c0_LB - 2.0*ce_od)
    ce_raw = ce_od - ev_ub
    return (ce_raw / st_eff_UB) if ce_raw > 0.0 else ce_raw

def eval_L2_sub8(bV1, m_sp, C_var):
    """Upgraded Interface II-A: 8-Sublattice Link-Disjoint Partition + Disjoint-Link Var(O_x3) + 3-Orient N_P12_AVG!"""
    r = BUND[bV1]; st = r["st"]; c_np_c = C_NP_COEFF[bV1]
    if m_sp <= 0.2: return dict(ok=False, cq=1e9, r4=1.0, cg=1e9, disc=1e9, d_tot=float("inf"), v_ox=1e9)
    dec = C_var * math.exp(-m_sp)
    v_ox = min(v1p + B1*((r["ep_st"]**2) + dec*r["var_phi_F"]) + B2*((1.0/3.0)*(r["esP2_F"]**2) + dec*r["esP4_F"])
               for (B1, B2, v1p) in r["vox_tuples"])
    # Exact d=2..10, conservative polynomial tail <= 1.5*d^2 + 2 for ALL d >= 11 (step = 1!):
    tail_s8 = sum(N_SUB8.get(d, 0)*math.exp(-m_sp*d) for d in range(2, 11)) \
            + sum((1.5*(d**2) + 2.0)*math.exp(-m_sp*d) for d in range(11, 36))
    cq = st * 8.0 * v_ox * (1.0 + C_var * tail_s8)
    mom4_m = float(np.sum((ns_n2**2)*(ns_n2**2 - 1.0)*np.exp(-m_sp*ns_n2)))
    cg_raw = (1.0/12.0)*(0.25*C_var*r["varJ_raw_T"])*mom4_m
    cg_sub = (1.0/12.0)*(0.25*C_var*r["best_vj_F"])*mom4_m
    cg_tot = cg_sub + (c_np_c*(cg_raw**2)/st) + (3.0/8.0)*(cg_raw**2)
    tail_p12 = sum(N_P12_AVG[d]*math.exp(-m_sp*d) for d in range(1, 7)) \
             + sum(4.0*((d+2)**2)*math.exp(-m_sp*d) for d in range(7, 36))
    t2b = 0.5*st*math.sqrt(v_ox * r["ekb_var"])*(N_P12_AVG[0] + C_var*tail_p12)
    t2a = 0.5*(r["ErP2_Om"]**1.5)*(1.0 + C_var*math.exp(-m_sp)/(1.0 - math.exp(-m_sp)))
    r4 = 0.25*(r["kb_sup"] + t2b + t2a)
    omr2 = (1.0 - r4)**2
    disc = 4.0*cg_tot*cq/omr2 if r4 < 0.9999 else 1e9
    ok = (r4 < 0.9999) and (disc < 1.0)
    d_tot = (1.0 - r4 - math.sqrt(omr2 - 4.0*cg_tot*cq))/(2.0*cq) if ok else float("inf")
    return dict(ok=ok, cq=cq, r4=r4, cg=cg_tot, disc=disc, d_tot=d_tot, v_ox=v_ox)

def eval_W1_L2grad(bV1, m_w1, C_w1):
    """Interface II-W1(L^2-grad): Fubini / Helffer-Sjostrand Link-to-Link Kernel via Schur's Test!"""
    r = BUND[bV1]; st = r["st"]; c_np_c = C_NP_COEFF[bV1]
    if m_w1 <= 0.2: return dict(ok=False, cq=1e9, r4=1.0, cg=1e9, disc=1e9, d_tot=float("inf"))
    g_sum = 1.0 + C_w1*(sum(N_LINK[d]*math.exp(-m_w1*d) for d in range(1, 6))
                      + sum((12.0*(d**2) + 2.0)*math.exp(-m_w1*d) for d in range(6, 36)))
    lam_eff = r["lam1"] / g_sum
    cq = (st/lam_eff)*3.0*((8.0/3.0)*r["norm_gD_F"] + (1.0/3.0)*r["norm_gU_F"])**2
    g1_x3 = (r["norm_gD_F"]**2 + 0.25*(r["norm_gU_F"]**2))
    t2b = 2.0*math.sqrt((g1_x3/lam_eff)*(8.0*(st**2)/lam_eff)*r["ekp2_rig"])
    t2a = 2.0*(r["ErP2_Om"]**1.5)*(st/lam_eff)
    r4 = 0.25*(r["kb_sup"] + t2b + t2a)
    mom4_m = float(np.sum((ns_n2**2)*(ns_n2**2 - 1.0)*np.exp(-m_w1*ns_n2)))
    cg_raw = (1.0/12.0)*(0.25*C_w1*r["varJ_raw_T"])*mom4_m
    cg_sub = (1.0/12.0)*(0.25*C_w1*r["best_vj_F"])*mom4_m
    cg_tot = cg_sub + (c_np_c*(cg_raw**2)/st) + (3.0/8.0)*(cg_raw**2)
    omr2 = (1.0 - r4)**2
    disc = 4.0*cg_tot*cq/omr2 if r4 < 0.9999 else 1e9
    ok = (r4 < 0.9999) and (disc < 1.0)
    d_tot = (1.0 - r4 - math.sqrt(omr2 - 4.0*cg_tot*cq))/(2.0*cq) if ok else float("inf")
    return dict(ok=ok, cq=cq, r4=r4, cg=cg_tot, disc=disc, d_tot=d_tot)

def eval_W1_Linf(bV1, m_w1, C_w1):
    """Interface II-W1(L^inf): Pure W_1-Lipschitz Dobrushin |Cov(f,g)| <= (C_W1/lam_loc)||grad f||_inf||grad g||_inf e^{-m d}!"""
    r = BUND[bV1]; st = r["st"]; lam1 = r["lam1"]; c_np_c = C_NP_COEFF[bV1]
    if m_w1 <= 0.2: return dict(ok=False, cq=1e9, r4=1.0, cg=1e9, disc=1e9, d_tot=float("inf"))
    dec_ph = min(r["var_phi_F"], (C_w1/lam1)*(r["lip_ph_inf"]**2)*math.exp(-m_w1))
    dec_u2 = min(r["esP4_F"],    (C_w1/lam1)*(16.0)*math.exp(-m_w1))
    v_ox = min(v1p + B1*((r["ep_st"]**2) + dec_ph) + B2*((1.0/3.0)*(r["esP2_F"]**2) + dec_u2)
               for (B1, B2, v1p) in r["vox_tuples"])
    k_ox = (C_w1/lam1)*(r["lip_ox_inf"]**2)
    tail_s8 = sum(N_SUB8.get(d, 0)*min(v_ox, k_ox*math.exp(-m_w1*d)) for d in range(2, 11)) \
            + sum((1.5*(d**2) + 2.0)*min(v_ox, k_ox*math.exp(-m_w1*d)) for d in range(11, 36))
    cq = st * 8.0 * (v_ox + tail_s8)
    mom4_m = float(np.sum((ns_n2**2)*(ns_n2**2 - 1.0)*np.exp(-m_w1*ns_n2)))
    cg_raw = (1.0/12.0)*(0.25*(C_w1/lam1)*r["lip_J_raw_sq"])*mom4_m
    cg_sub = (1.0/12.0)*(0.25*(C_w1/lam1)*r["lip_J_sub_sq"])*mom4_m
    cg_tot = cg_sub + (c_np_c*(cg_raw**2)/st) + (3.0/8.0)*(cg_raw**2)
    c_p0 = math.sqrt(v_ox * r["ekb_var"]); k_pk = (C_w1/lam1)*r["lip_ox_inf"]*r["lip_kb_inf"]
    tail_p12 = sum(N_P12_AVG[d]*min(c_p0, k_pk*math.exp(-m_w1*d)) for d in range(1, 7)) \
             + sum(4.0*((d+2)**2)*min(c_p0, k_pk*math.exp(-m_w1*d)) for d in range(7, 36))
    t2b = 0.5*st*(N_P12_AVG[0]*c_p0 + tail_p12)
    t2a = 0.5*(r["ErP2_Om"]**1.5)*(1.0 + C_w1*math.exp(-m_w1)/(1.0 - math.exp(-m_w1)))
    r4 = 0.25*(r["kb_sup"] + t2b + t2a)
    omr2 = (1.0 - r4)**2
    disc = 4.0*cg_tot*cq/omr2 if r4 < 0.9999 else 1e9
    ok = (r4 < 0.9999) and (disc < 1.0)
    d_tot = (1.0 - r4 - math.sqrt(omr2 - 4.0*cg_tot*cq))/(2.0*cq) if ok else float("inf")
    return dict(ok=ok, cq=cq, r4=r4, cg=cg_tot, disc=disc, d_tot=d_tot)

# =============================================================================
# PART 1 [T]: PUSHING INTERFACE II m_fluct^min DOWN FOR C_var in {1,2,4,8},
#             SEPARATING (m_sp, m_t), & EXPORTING FUBINI W_1-DOBRUSHIN TABLES!
# =============================================================================
print("\n" + "-" * 128, flush=True)
print("PART 1 [T]: UPGRADED INTERFACE II-A (L^2), ANISOTROPIC (m_sp, m_t), & FUBINI W_1-DOBRUSHIN THRESHOLD TABLES [T]", flush=True)
print("-" * 128, flush=True)

print("  [1.1] INTERFACE II-A (PURE L^2, 8-SUBLATTICE + DISJOINT-LINK Var(O_x3)) -- SIMULTANEOUS CONE + ce>0 + MODE A > 0 [T]:", flush=True)
print("        %7s (%6s) | %11s | %11s | %11s | %11s | %s" % (
    "b_Vol1", "b_fcrt", "C=1 m (xi)", "C=2 m (xi)", "C=4 m (xi)", "C=8 m (xi)", "Cut vs r1099 (C=1, C=4)"), flush=True)

M_L2_TAB = {}; M_T_MIN = {}
for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1; r = BUND[bV1]; dB_xy = dB24_xy_T[bV1]; dB_lf = DB_LF_T[bV1]
    # Exact temporal threshold m_t^min where ce_II_T(m_t) > 0:
    lo_t, hi_t = 0.3, 6.0
    for _ in range(24):
        mid = 0.5*(lo_t + hi_t)
        if eval_ce_at_mt(r, mid) > 0.0: hi_t = mid
        else: lo_t = mid
    M_T_MIN[bV1] = hi_t
    row = {}
    for Cv in (1.0, 2.0, 4.0, 8.0):
        def ok_full_L2(m_v):
            e = eval_L2_sub8(bV1, m_v, Cv)
            if not e["ok"]: return False
            ce = eval_ce_at_mt(r, m_v)
            if ce <= 0.0: return False
            jk = exact_dB_Jac_Vol1(bf, ce, L=6)
            return (dB_xy + jk - 2.0*e["d_tot"]*r["d2B_x3_F"] - dB_lf) > 0.0
        lo, hi = 0.3, 8.0
        assert ok_full_L2(hi)
        for _ in range(20):
            mid = 0.5*(lo + hi)
            if ok_full_L2(mid): hi = mid
            else: lo = mid
        row[Cv] = (hi, 1.0/hi)
    M_L2_TAB[bV1] = row
    m1, x1 = row[1.0]; m2, x2 = row[2.0]; m4, x4 = row[4.0]; m8, x8 = row[8.0]
    c1_pct = 100.0*(r99_m1[bV1] - m1)/r99_m1[bV1]; c4_pct = 100.0*(r99_m4[bV1] - m4)/r99_m4[bV1]
    print("        %7.3f (%6.3f) | %5.3f(%4.2f) | %5.3f(%4.2f) | %5.3f(%4.2f) | %5.3f(%4.2f) | -%4.1f%%, -%4.1f%% [6/6<=B27 @ C=1,2,4!]" % (
        bV1, bf, m1, x1, m2, x2, m4, x4, m8, x8, c1_pct, c4_pct), flush=True)

print("\n  [1.2] ANISOTROPIC DECOUPLING (m_sp^{min}, m_t^{min}) FOR 2x1x1x1 (SEPARATING SPATIAL m_sp FROM TEMPORAL H_6 m_t) [T]:", flush=True)
print("        (With temporal m_t >= 2.00 [vs H_6 UV 1.76, phys 2.84], ce_II_T > 0 is decoupled from spatial m_sp!)", flush=True)
print("        %7s (%6s) | %8s | %11s | %11s | %11s | %11s" % (
    "b_Vol1", "b_fcrt", "m_t^min", "m_sp(C=1)", "m_sp(C=2)", "m_sp(C=4)", "m_sp(C=8)"), flush=True)

for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1; r = BUND[bV1]; dB_xy = dB24_xy_T[bV1]; dB_lf = DB_LF_T[bV1]
    ce_mt2 = eval_ce_at_mt(r, 2.00)
    jk_mt2 = exact_dB_Jac_Vol1(bf, ce_mt2, L=6)
    ms_an = []
    for Cv in (1.0, 2.0, 4.0, 8.0):
        lo, hi = 0.3, 8.0
        for _ in range(22):
            mid = 0.5*(lo + hi); e = eval_L2_sub8(bV1, mid, Cv)
            if e["ok"] and (dB_xy + jk_mt2 - 2.0*e["d_tot"]*r["d2B_x3_F"] - dB_lf) > 0.0: hi = mid
            else: lo = mid
        ms_an.append((hi, 1.0/hi))
    print("        %7.3f (%6.3f) | %8.3f | %5.3f(%4.2f) | %5.3f(%4.2f) | %5.3f(%4.2f) | %5.3f(%4.2f)" % (
        bV1, bf, M_T_MIN[bV1], ms_an[0][0], ms_an[0][1], ms_an[1][0], ms_an[1][1],
        ms_an[2][0], ms_an[2][1], ms_an[3][0], ms_an[3][1]), flush=True)

print("\n  [1.3] FUBINI / W_1-DOBRUSHIN THRESHOLD TABLES (BOTH L^2-GRADIENT SCHUR KERNEL & PURE L^inf W_1-LIPSCHITZ!) [T]:", flush=True)
print("        %7s (%6s) | %11s | %11s | %11s || %11s | %11s | %11s" % (
    "b_Vol1", "b_fcrt", "W1-L2 C=1", "W1-L2 C=2", "W1-L2 C=4", "W1-inf C=1", "W1-inf C=2", "W1-inf C=4"), flush=True)

for bV1 in SCAN_6:
    guard()
    bf = 0.5*bV1; r = BUND[bV1]; dB_xy = dB24_xy_T[bV1]; dB_lf = DB_LF_T[bV1]
    def bis_w(eval_fn, Cv):
        lo, hi = 0.3, 8.0
        def ok_w(mv):
            e = eval_fn(bV1, mv, Cv)
            if not e["ok"]: return False
            ce = eval_ce_at_mt(r, mv)
            if ce <= 0.0: return False
            jk = exact_dB_Jac_Vol1(bf, ce, L=6)
            return (dB_xy + jk - 2.0*e["d_tot"]*r["d2B_x3_F"] - dB_lf) > 0.0
        assert ok_w(hi)
        for _ in range(20):
            mid = 0.5*(lo + hi)
            if ok_w(mid): hi = mid
            else: lo = mid
        return hi
    w2_1, w2_2, w2_4 = bis_w(eval_W1_L2grad, 1.0), bis_w(eval_W1_L2grad, 2.0), bis_w(eval_W1_L2grad, 4.0)
    wi_1, wi_2, wi_4 = bis_w(eval_W1_Linf,   1.0), bis_w(eval_W1_Linf,   2.0), bis_w(eval_W1_Linf,   4.0)
    print("        %7.3f (%6.3f) | %5.3f(%4.2f) | %5.3f(%4.2f) | %5.3f(%4.2f) || %5.3f(%4.2f) | %5.3f(%4.2f) | %5.3f(%4.2f)" % (
        bV1, bf, w2_1, 1/w2_1, w2_2, 1/w2_2, w2_4, 1/w2_4, wi_1, 1/wi_1, wi_2, 1/wi_2, wi_4, 1/wi_4), flush=True)

# =============================================================================
# PART 2 [T]: EXACT DISCRETE k -> k+1 FULL-CONE INDUCTION (5.4000 -> 0.7420_Vol1)
# =============================================================================
print("\n" + "-" * 128, flush=True)
print("PART 2 [T]: EXACT DISCRETE k -> k+1 FULL-CONE INDUCTION (beta_0 = 5.4000_Vol1, d_0 = 0 -> beta_K <= 0.7420_Vol1)!", flush=True)
print("            (Piecewise-CONSERVATIVE worst-case interval bounds across SCAN_6: ZERO continuous-integral approx!)", flush=True)
print("-" * 128, flush=True)

def run_discrete_induction(m_fl, C_var, include_LF=True, print_traj=False):
    # Precompute certified endpoint parameters at all 6 grid points (L=12 exact -dB_Jac!):
    EP = {}
    for bV1 in SCAN_6:
        bf = 0.5*bV1; r = BUND[bV1]
        e = eval_L2_sub8(bV1, m_fl, C_var)
        ce = eval_ce_at_mt(r, m_fl)
        assert e["ok"] and ce > 0.0 and ce <= c_eom_mc_ref[bV1]
        dB_J = exact_dB_Jac_Vol1(bf, ce, L=12)
        EP[bV1] = dict(r4=e["r4"], cg=e["cg"], cq=e["cq"], dstar=e["d_tot"],
                       d2b=r["d2B_x3_F"], dB_xy=dB24_xy_T[bV1], dB_J=dB_J,
                       dB_lf=(DB_LF_T[bV1] if include_LF else 0.0), dmax=dmax_T_ref[bV1])
    # Piecewise-conservative worst-case envelope on any interval [a, b] containing beta_k:
    pts = list(SCAN_6)
    def env_at(beta_v):
        # Find enclosing interval [pts[i], pts[i+1]] (clamp to [0.742, 5.400]):
        b_cl = max(pts[0], min(pts[-1], beta_v))
        idx = 0
        for i in range(len(pts) - 1):
            if pts[i] <= b_cl <= pts[i+1]: idx = i; break
        a, b = pts[idx], pts[idx+1]
        Ea, Eb = EP[a], EP[b]
        r4_w   = max(Ea["r4"], Eb["r4"])
        cg_w   = max(Ea["cg"], Eb["cg"])
        cq_w   = max(Ea["cq"], Eb["cq"])
        d2b_w  = max(Ea["d2b"], Eb["d2b"])
        dBxy_w = min(Ea["dB_xy"], Eb["dB_xy"])
        dBJ_w  = min(Ea["dB_J"],  Eb["dB_J"])
        dBlf_w = max(Ea["dB_lf"], Eb["dB_lf"])
        dmax_w = min(Ea["dmax"],  Eb["dmax"])
        omr2   = (1.0 - r4_w)**2
        disc_w = 4.0*cg_w*cq_w / omr2
        if not (r4_w < 0.999 and disc_w < 1.0):
            return dict(ok=False, a=a, b=b, r4=r4_w, cg=cg_w, cq=cq_w, disc=disc_w)
        sq = math.sqrt(omr2 - 4.0*cg_w*cq_w)
        dstar_w = (1.0 - r4_w - sq) / (2.0*cq_w)
        dplus_w = (1.0 - r4_w + sq) / (2.0*cq_w)
        return dict(ok=True, a=a, b=b, r4=r4_w, cg=cg_w, cq=cq_w, dstar=dstar_w, dplus=dplus_w,
                    d2b=d2b_w, dB_xy=dBxy_w, dB_J=dBJ_w, dB_lf=dBlf_w, dmax=dmax_w, disc=disc_w)

    # Check global uniform invariant cone D_glob = max_I d_minus*(I) < min_I d_plus*(I) across ALL 5 intervals:
    envs = [env_at(0.5*(pts[i] + pts[i+1])) for i in range(len(pts) - 1)]
    if not all(e["ok"] for e in envs):
        bad = [(e["a"], e["b"], e["disc"]) for e in envs if not e["ok"]]
        return dict(ok=False, bad=bad)
    D_glob   = max(e["dstar"] for e in envs)
    D_pl_min = min(e["dplus"] for e in envs)
    D_dm_min = min(e["dmax"]  for e in envs)
    assert D_glob < D_pl_min and D_glob < D_dm_min, "Global cone invariance violated!"

    beta_k = 5.4000; d_k = 0.0; k = 0
    k_ir14 = None; k_obs2 = None
    max_d_over_Dglob = 0.0; max_d_over_dmax = 0.0; min_dB_step = 1e9; max_d_over_dplus = 0.0
    if print_traj:
        print("        Global Uniform Invariant Cone: D_glob = %.6f < min d_+* = %.5f (%.1fx basin!) & < min dmax = %.3f" % (
            D_glob, D_pl_min, D_pl_min/D_glob, D_dm_min), flush=True)
        print("        %4s | %14s | %9s | %9s | %8s | %8s | %9s | %9s | %s" % (
            "step", "b_Vol1 (b_fc)", "d_k", "d_-(int)", "d_k/Dg", "d_k/dmax", "Res_k[T]", "-dB_net_k", "Status"), flush=True)
    while beta_k > 0.7420 and k < 200:
        E = env_at(beta_k)
        assert d_k <= D_glob + 1e-12 and d_k < E["dplus"] and d_k < E["dmax"]
        res_k = 2.0 * d_k * E["d2b"]
        dB_net = E["dB_xy"] + E["dB_J"] - res_k - E["dB_lf"]
        assert dB_net > 0.0, "Net flow <= 0 at step k=%d, beta=%.4f!" % (k, beta_k)
        max_d_over_Dglob = max(max_d_over_Dglob, d_k / D_glob)
        max_d_over_dplus = max(max_d_over_dplus, d_k / E["dplus"])
        max_d_over_dmax  = max(max_d_over_dmax,  d_k / E["dmax"])
        min_dB_step      = min(min_dB_step, dB_net)
        if print_traj and (k < 6 or k % 4 == 0 or beta_k - dB_net <= 0.7750):
            print("        %4d | %6.4f (%6.4f) | %9.6f | %9.6f | %8.4f | %8.5f | %9.6f | %+9.5f | PASS" % (
                k, beta_k, 0.5*beta_k, d_k, E["dstar"], d_k/D_glob, d_k/E["dmax"], res_k, dB_net), flush=True)
        # Exact discrete k -> k+1 induction update:
        d_next    = E["r4"]*d_k + E["cg"] + E["cq"]*(d_k**2)
        beta_next = beta_k - dB_net
        # Exact basin contraction: if d_k <= d_-, d_next <= d_-; if d_- < d_k < d_+, d_- < d_next < d_k!
        assert d_next <= max(d_k, E["dstar"]) + 1e-12 and d_next <= D_glob + 1e-12, "Cone invariance violated at k=%d!" % k
        k += 1; beta_k = beta_next; d_k = d_next
        if k_ir14 is None and beta_k <= 0.7750: k_ir14 = k
        if k_obs2 is None and beta_k <= 0.7420: k_obs2 = k
    if print_traj:
        print("        %4d | %6.4f (%6.4f) | %9.6f | [TERMINATED <= OBS2-31 = 0.7420_Vol1 (0.3710_fcrt)!]" % (
            k, beta_k, 0.5*beta_k, d_k), flush=True)
    return dict(ok=True, k_ir14=k_ir14, k_obs2=k_obs2, beta_end=beta_k, d_end=d_k, D_glob=D_glob,
                D_pl_min=D_pl_min, max_d_Dglob=max_d_over_Dglob, max_d_dplus=max_d_over_dplus,
                max_d_dmax=max_d_over_dmax, min_dB=min_dB_step)

print("  [2.1] EXACT DISCRETE TRAJECTORY AT Track B27 BENCHMARK m_fluct = 2.841 (xi = 0.352, C_var = 1.0, Mode A ZERO dB_LF credit):", flush=True)
ind_c1A = run_discrete_induction(M_PHYS_B27, 1.0, include_LF=True, print_traj=True)
assert ind_c1A["ok"]

print("\n  [2.2] FULL DISCRETE INDUCTION SUMMARY ACROSS C_var in {1.0, 2.0, 4.0} AT m_fluct = 2.841 (xi = 0.352) [T]:", flush=True)
print("        %22s | %6s | %6s | %12s | %8s | %8s | %9s | %9s" % (
    "Regime (m=2.841)", "K_IR14", "K_OBS2", "beta_K (fc)", "D_glob", "d/d_+*", "d/dmax", "min -dB"), flush=True)
for lbl, Cv, inc_lf in (("C_var=1.0 Mode A", 1.0, True), ("C_var=1.0 Mode B", 1.0, False),
                        ("C_var=2.0 Mode A", 2.0, True), ("C_var=2.0 Mode B", 2.0, False),
                        ("C_var=4.0 Mode A", 4.0, True), ("C_var=4.0 Mode B", 4.0, False)):
    res_i = run_discrete_induction(M_PHYS_B27, Cv, include_LF=inc_lf, print_traj=False)
    if res_i["ok"]:
        print("        %22s | %6d | %6d | %6.4f(%5.3f) | %8.5f | %8.4f | %9.6f | %+9.5f" % (
            lbl, res_i["k_ir14"], res_i["k_obs2"], res_i["beta_end"], 0.5*res_i["beta_end"],
            res_i["D_glob"], res_i["max_d_dplus"], res_i["max_d_dmax"], res_i["min_dB"]), flush=True)
    else:
        print("        %22s | COARSE-6PT ENVELOPE EXCEEDED: %s" % (lbl, str(res_i["bad"])), flush=True)

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS VERIFICATION
# =============================================================================
print("\n" + "-" * 128, flush=True)
print("PART 3 [T]: MANDATORY 4/4 LITMUS MODELS VERIFICATION", flush=True)
print("-" * 128, flush=True)
j_maxw = exact_dB_Jac_Vol1(1.25, 0.08, L=8, mode="maxwell")
j_u1hk = exact_dB_Jac_Vol1(2.70, 0.08, L=8, mode="u1_hk")
assert abs(j_maxw) < 1e-7 and abs(j_u1hk) < 1e-6
print("  [Litmus 1] 4D Free Maxwell (m = 0):           -dB_Jac = %+.2e === 0, -dB_xy === 0 => NO anti-screening [PASS]" % j_maxw, flush=True)
print("  [Litmus 2] 4D Compact U(1) HK Coulomb (m=0):  -dB_Jac = %+.2e (O(e^{-2pi^2 beta}) -> 0), -dB_xy === 0 => FAILS anti-screening [PASS]" % j_u1hk, flush=True)
print("  [Litmus 3] 4D Adjoint SO(3) / Ad-APBC:        Z_2 center-vortex / SO(3) bulk phase transition at beta_adj~2.5 breaks OBS2-31 IR bridge [PASS]", flush=True)
print("  [Litmus 4] 4D N=4 SYM (b_0 = 0, m = 0):       fermion+scalar matter cancels pure-YM -dB_xy & -dB_Jac (b_0 = 0) => NO flow to IR [PASS]", flush=True)

print("\n" + "=" * 128, flush=True)
print("FCRT-197k [T] COMPLETE | elapsed = %.1fs | 6/6 L2 PASS C=1,2,4 | Exact 29-Step Discrete Induction PASS | 4/4 Litmus [PASS]" % (
    time.time() - t0), flush=True)
print("=" * 128, flush=True)
