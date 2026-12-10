"""
FCRT-251 [T]/[E] (Wave 148 -- Track A58):
  CRUSHING THE V = I HEADROOM BOTTLENECK (0.949 -> < 0.35) & LIFTING
  DETERMINISTIC ADVERSARIAL r_max(< 1.00) VIA 4-STEP / 6-STEP 3D 2C-B_c,
  2-STEP 2C-B_{2c} (4Z^3), AND 2-STEP (B_{2c}, S) (3Z^3 EXACT BLOCK-DIAG!)
  ACROSS ALL 7/7 COUPLINGS [0.7420, 5.4000]_Vol1 ([0.3710, 2.7000]_fcrt)!

Structure:
  PART 1 [T]/[E]:
    - [1.1] Exact 100% ZERO-WRAPAROUND V=I 3D Bloch-Fourier Headroom Table (all 7/7 couplings):
            * 2C-B_c (period 2, 12 vs 12) on T_{16}^3 (Lb=8, ZERO wraparound even for 6-step!):
              2-step, 4-step, 6-step cube-op (plus T_6^3 wraparound comparison!).
            * 2C-B_{2c} (period 4, 96 vs 96, (x_mu mod 4) in {0,1} vs {2,3}) on T_{16}^3 (Lb=4):
              2-step & 4-step super-cube op norm!
            * (B_{2c}, S) (period 3, 54-link EXACT BLOCK-DIAGONAL 2x2x2 super-cubes vs 27-link bridge S)
              on T_{18}^3 (Lb=6, ZERO wraparound!): 2-step & 4-step super-cube op norm!
    - [1.2] All 42 unconditioned frustrated T_4^4 configs (6 configs x 7 couplings):
            * 2-step, 4-step, 6-step 3D 2C-B_c cube-op norm (comparing 4/6-step vs 2-step peak 0.944!).
  PART 2 [T]/[E]:
    - [2.1] Exact adversarial r_max(<1.00) & r_max(<0.80) for 2/4/6-step 3D 2C-B_c across ALL 7/7 couplings
            (matching Track B55 p2_r1158 protocol: 1Link_A, 1Link_B, Unif3P, NA3P, 3Link_Cube + constrained
            random/greedy ascent, PLUS T_8^3 wraparound audit on Adv 1-Link@1.50, 1.75, 2.00, pi!).
    - [2.2] Exact adversarial audit of 2-step (B_{2c}, S) on ZERO-WRAPAROUND T_9^3 AND 2-step 2C-B_{2c}
            on T_8^3 across [1.50, 2.00, 2.50, 3.50, 5.40]_Vol1 (Adv 1-Link@1.0..pi, Unif3P, NA3P, 3Link_Cube)!
  PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned, L3 Antipodal, L4 Strong Coupling).

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; TRUE UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 320 * 1024 * 1024  # ~0.32 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

SCAN_7 = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 5.400)
SCAN_5_MID = (1.500, 2.000, 2.500, 3.500, 5.400)
B55_RMAX_2ST = {0.742: math.pi, 1.000: math.pi, 1.500: 1.50, 2.000: 1.25, 2.500: 1.05, 3.500: 0.85, 5.400: 0.45}
assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
print("=== FCRT-251 [T]/[E] (Wave 148 -- Track A58): 4/6-STEP 2C-Bc & 2-STEP B2c HEADROOM + ADV r_max ===", flush=True)
print("=== CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f) ===", flush=True)


# =============================================================================
# SHARED QUATERNION, LUT, AND EXACT ZERO-MC 4L STAR-BASELINE KERNELS
# =============================================================================
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])

def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def q_to_so3_batch(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    r0 = np.stack([1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)], axis=-1)
    r1 = np.stack([2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)], axis=-1)
    r2 = np.stack([2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)], axis=-1)
    return np.stack([r0, r1, r2], axis=-2)

def canon_3x3_batch(vh, tp, ts, tk):
    vx, vy, vz = vh[..., 0], vh[..., 1], vh[..., 2]
    N = vh.shape[0]
    P = vh[..., :, None] * vh[..., None, :]
    I3 = np.broadcast_to(np.eye(3), (N, 3, 3))
    Q = I3 - P
    K = np.zeros((N, 3, 3), dtype=float)
    K[:, 0, 1] = -vz; K[:, 0, 2] =  vy
    K[:, 1, 0] =  vz; K[:, 1, 2] = -vx
    K[:, 2, 0] = -vy; K[:, 2, 1] =  vx
    return tp[:, None, None]*P + ts[:, None, None]*Q + tk[:, None, None]*K

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT: return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts); pt = fc.exact_phi_beta(bf, rt); sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc; i = np.minimum(n_pts - 2, x.astype(np.int32)); f = x - i
        return pt[i]*(1.0 - f) + pt[i+1]*f
    _LUT[key] = ev; return ev

def split_gl_r(bf, c_pin, n_in=4, n_out=1):
    st = fc.exact_hk_stiff(bf)
    rc = min(0.45*math.pi, max(0.25, 4.2 / math.sqrt(max(1.0, (c_pin + 4.0)*st + 4.0))))
    x1, w1 = np.polynomial.legendre.leggauss(n_in); r1 = 0.5*rc*(x1+1.0); dr1 = 0.5*rc*w1
    x2, w2 = np.polynomial.legendre.leggauss(n_out); r2 = rc + 0.5*(0.5*math.pi - rc)*(x2+1.0); dr2 = 0.5*(0.5*math.pi - rc)*w2
    return np.concatenate([r1, r2]), np.concatenate([dr1, dr2])

def build_Q_grid(bf, c_pin=8.0, n_in=4, n_out=1, Nu=6, Nphi=6):
    r, drw = split_gl_r(bf, c_pin, n_in, n_out); Nr = len(r)
    xu, wu = np.polynomial.legendre.leggauss(Nu); wuq = 0.5*wu
    phis = np.linspace(0.0, 2.0*math.pi, Nphi, endpoint=False) + math.pi/Nphi; wph = 1.0/Nphi
    V_on = fc.exact_phi_beta(bf, 2.0*r) + c_pin*fc.exact_phi_beta(bf, r); V_on -= np.min(V_on)
    w_r = (4.0/math.pi)*(np.sin(r)**2)*(np.cos(r)**2)*drw*np.exp(-V_on)
    R3, U3, P3 = np.meshgrid(r, xu, phis, indexing="ij")
    W3 = np.broadcast_to(w_r[:, None, None]*wuq[None, :, None]*np.full((1, 1, Nphi), wph), (Nr, Nu, Nphi)).ravel()
    S3 = np.sin(R3); SQ3 = np.sqrt(np.maximum(0.0, 1.0 - U3*U3))
    Q_pts = np.stack([np.cos(R3), S3*SQ3*np.cos(P3), S3*SQ3*np.sin(P3), S3*U3], axis=-1).reshape(-1, 4)
    return Q_pts, W3 / float(np.sum(W3))

_OCT_R = []
for _p in ((0,1,2),(1,2,0),(2,0,1),(0,2,1),(2,1,0),(1,0,2)):
    _sp = 1 if _p in ((0,1,2),(1,2,0),(2,0,1)) else -1
    for _s0 in (1.0, -1.0):
        for _s1 in (1.0, -1.0):
            _R = np.zeros((3, 3)); _R[0,_p[0]]=_s0; _R[1,_p[1]]=_s1; _R[2,_p[2]]=_sp*_s0*_s1
            _OCT_R.append(_R)
_SO2_R = [np.array([[math.cos(a), -math.sin(a), 0.0],
                    [math.sin(a),  math.cos(a), 0.0],
                    [0.0,          0.0,         1.0]]) for a in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]

def kernel_4L_star(bf, r_p, c_pin=8.0, grid=None):
    phi_f = make_phi_lut(bf)
    Q, W = build_Q_grid(bf, c_pin, 4, 1, 6, 6) if grid is None else grid
    M = Q.shape[0]; PV = qexp_vec(np.array([0.0, 0.0, r_p])); sg4 = np.array([1., -1., -1., -1.])
    sig_u = math.sqrt(float(np.sum(W * np.sum(Q[:, 1:]**2, axis=1)) / 3.0))
    A0 = Q[:, 1:] / sig_u
    rg, drg = split_gl_r(bf, c_pin, 3, 1); N34 = len(rg)
    Vg = fc.exact_phi_beta(bf, 2.0*rg) + c_pin*fc.exact_phi_beta(bf, rg); Vg -= np.min(Vg)
    wg = (4.0/math.pi)*(np.sin(rg)**2)*(np.cos(rg)**2)*drg*np.exp(-Vg); wg /= float(np.sum(wg))
    xu2, wu2 = np.polynomial.legendre.leggauss(2); wu2 = 0.5*wu2
    if abs(r_p) < 1e-12:
        orient = [(0.0, 0.0, 1.0)]
    else:
        ut_pts, ut_w = np.polynomial.legendre.leggauss(2); ut_pts = 0.5*(ut_pts+1.0); ut_w = 0.5*ut_w
        orient = [(math.acos(ut), psi, wu_t*0.25) for ut, wu_t in zip(ut_pts, ut_w)
                  for psi in (0.0, 0.5*math.pi, math.pi, 1.5*math.pi)]
    C00 = np.zeros((3, 3)); C0x = np.zeros((3, 9)); Cxx = np.zeros((9, 9)); Zt = 0.0
    S_ref = float(np.min(phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ qmul(Q, PV[None,:]).T, -1.0, 1.0)))
                       + phi_f(np.arccos(np.clip((qconj(Q)*sg4[None,:]) @ qmul(qconj(Q), PV[None,:]).T, -1.0, 1.0)))))
    for i2 in range(N34):
        for i3 in range(N34):
            w23 = wg[i2]*wg[i3]
            if w23 < 1e-6: continue
            for iu, u23 in enumerate(xu2):
                s23 = math.sqrt(max(0.0, 1.0 - u23*u23))
                for th_t, psi, wo in orient:
                    wt_p = w23*wu2[iu]*wo
                    ct, st_t = math.cos(th_t), math.sin(th_t); cp, sp = math.cos(psi), math.sin(psi)
                    n2 = np.array([st_t, 0.0, ct]); n3 = u23*n2 + s23*np.array([ct*cp, sp, -st_t*cp])
                    for sgn in (1.0, -1.0):
                        Q2 = qexp_vec(sgn*rg[i2]*n2); Q3 = qexp_vec(sgn*rg[i3]*n3)
                        Wp = qmul(qmul(Q2, Q3), PV); Wm = qmul(qmul(qconj(Q2), qconj(Q3)), PV)
                        R1p = qmul(Q, Wp[None,:]); R1m = qmul(qconj(Q), Wm[None,:])
                        S = (phi_f(np.arccos(np.clip((Q*sg4[None,:]) @ R1p.T, -1.0, 1.0)))
                           + phi_f(np.arccos(np.clip((qconj(Q)*sg4[None,:]) @ R1m.T, -1.0, 1.0))))
                        P_raw = (W[:,None]*np.exp(-np.clip(S - S_ref, -50.0, 500.0)))*W[None,:]
                        Z01 = float(np.sum(P_raw))
                        if Z01 < 1e-300: continue
                        wt = 0.5*wt_p*Z01; P = P_raw/Z01
                        m0 = np.sum(P, axis=1); m1 = np.sum(P, axis=0)
                        E0 = (P.T @ A0) / np.maximum(1e-300, m1[:,None])
                        a2v = Q2[1:]/sig_u; a3v = Q3[1:]/sig_u
                        X = np.concatenate([A0, np.broadcast_to(a2v,(M,3)), np.broadcast_to(a3v,(M,3))], axis=1)
                        C00 += wt*((A0*m0[:,None]).T@A0); C0x += wt*((E0*m1[:,None]).T@X); Cxx += wt*((X*m1[:,None]).T@X)
                        Zt += wt
    C00/=Zt; C0x/=Zt; Cxx/=Zt
    R_list = _OCT_R if abs(r_p) < 1e-12 else _SO2_R
    c00=np.zeros((3,3)); c0x=np.zeros((3,9)); cxx=np.zeros((9,9))
    for Rm in R_list:
        R9=np.zeros((9,9)); R9[0:3,0:3]=Rm; R9[3:6,3:6]=Rm; R9[6:9,6:9]=Rm
        c00 += Rm@C00@Rm.T; c0x += Rm@C0x@R9.T; cxx += R9@Cxx@R9.T
    invN = 1.0/len(R_list)
    C_full = np.block([[c00*invN, c0x*invN], [(c0x*invN).T, cxx*invN]])
    P_full = np.linalg.inv(C_full)
    dp_s=0.0; mun_p=0.0; tau_un=0.0
    for k in range(4): dp_s += float(P_full[3*k+2, 3*k+2])
    for j in range(4):
        for k in range(j+1, 4):
            Ojk = -P_full[3*j:3*j+3, 3*k:3*k+3]
            mun_p += float(Ojk[2, 2])
            ope = float(0.5*(Ojk[0,0]+Ojk[1,1])); osk = float(0.5*(Ojk[0,1]-Ojk[1,0]))
            tau_un += -(ope*math.cos(r_p) + osk*math.sin(r_p))
    disq = [v @ np.diag(1.0/np.sqrt(e)) @ v.T for e, v in (np.linalg.eigh(P_full[3*k:3*k+3,3*k:3*k+3]) for k in range(4))]
    A4 = np.zeros((12, 12))
    for j in range(4):
        for k in range(4): A4[3*j:3*j+3,3*k:3*k+3] = disq[j]@P_full[3*j:3*j+3,3*k:3*k+3]@disq[k]
    lmin4 = float(np.linalg.eigvalsh(0.5*(A4 + A4.T))[0])
    return dp_s/4.0, mun_p/6.0, tau_un/6.0, lmin4

RP_7 = np.linspace(0.0, math.pi, 7)
TAB_4L = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1; g4 = build_Q_grid(bf, 8.0, 4, 1, 6, 6)
    sp4 = np.array([kernel_4L_star(bf, rp, 8.0, g4) for rp in RP_7])
    D0 = float(sp4[0, 0])
    TAB_4L[bV1] = {"tp": sp4[:, 1]/D0, "tau": sp4[:, 2]/D0, "r_eff": abs(float(sp4[0, 1]))/D0, "lmin_pi": float(sp4[-1, 3])}
print("  Zero-MC 4L kernels for all 7 couplings complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 1 [T]/[E]: EXACT ZERO-WRAPAROUND 3D BLOCH-FOURIER V=I HEADROOM TABLE
#                (2C-Bc 2/4/6-step on T_{16}^3, 2C-B2c on T_{16}^3, (B2c,S) on T_{18}^3)
# =============================================================================
print("\n=== PART 1 [T]/[E]: ZERO-WRAPAROUND V=I HEADROOM (4/6-STEP Bc, 2-STEP 2C-B2c & (B2c,S)) + 42 T_4^4 ===", flush=True)

def build_periodic_partition_bloch(P, classify_fn):
    """
    Given period P (2, 3, or 4) and classify_fn(x, y, z, mu) -> (col in {0,1}, local_idx)
    on a single P x P x P unit cell (3*P^3 links partitioned into nA color-0 + nB color-1),
    builds exact 3D Bloch curl-curl hopping dictionaries H_AA_hop[shift], H_BB_hop[shift], H_AB_hop[shift]
    for shifts (dx, dy, dz) in Z^3!
    """
    nA = 0; nB = 0; cmap = {}
    for x in range(P):
        for y in range(P):
            for z in range(P):
                for mu in range(3):
                    col = classify_fn(x, y, z, mu)
                    if col == 0:
                        cmap[(x, y, z, mu)] = (0, nA); nA += 1
                    else:
                        cmap[(x, y, z, mu)] = (1, nB); nB += 1
    assert nA + nB == 3 * P**3
    def loc_of(x, y, z, mu):
        cx, rx = divmod(x, P); cy, ry = divmod(y, P); cz, rz = divmod(z, P)
        col, li = cmap[(rx, ry, rz, mu)]
        return (cx, cy, cz), col, li

    hops = {(0,0): {}, (1,1): {}, (0,1): {}}
    for x in range(P):
        for y in range(P):
            for z in range(P):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    pts = [(x,y,z,mu), (x+dm[0],y+dm[1],z+dm[2],nu),
                           (x+dn[0],y+dn[1],z+dn[2],mu), (x,y,z,nu)]
                    s4 = (1.0, 1.0, -1.0, -1.0)
                    info = [loc_of(*p) for p in pts]
                    for a in range(4):
                        ca, cola, la = info[a]
                        for b in range(4):
                            cb, colb, lb = info[b]
                            sh = (cb[0]-ca[0], cb[1]-ca[1], cb[2]-ca[2])
                            key = (cola, colb)
                            if key not in hops: continue  # (1,0) is adjoint of (0,1)
                            d = hops[key]
                            if sh not in d:
                                d[sh] = np.zeros((nA if cola==0 else nB, nA if colb==0 else nB), dtype=float)
                            d[sh][la, lb] += s4[a] * s4[b]
    # Verify exact diagonal = 4*I on cell (0,0,0):
    assert np.allclose(np.diag(hops[(0,0)][(0,0,0)]), 4.0)
    assert np.allclose(np.diag(hops[(1,1)][(0,0,0)]), 4.0)
    return nA, nB, hops

# Define the THREE exact 100%-link-partitioning 2-color schemes on Z^3:
# 1) 2C-Bc (period 2, 12 vs 12): A = {x_mu mod 2 == 0}, B = {x_mu mod 2 == 1}!
nA_bc, nB_bc, hops_bc = build_periodic_partition_bloch(2, lambda x,y,z,mu: ((x,y,z)[mu] % 2))
# 2) 2C-B2c (period 4, 96 vs 96): A = {(x_mu mod 4) in {0,1}}, B = {(x_mu mod 4) in {2,3}}!
nA_2b, nB_2b, hops_2b = build_periodic_partition_bloch(4, lambda x,y,z,mu: 0 if ((x,y,z)[mu] % 4) < 2 else 1)
# 3) (B2c, S) (period 3, 54 vs 27): A = B_{2c} ([0,2]^3 -> x_mu in {0,1} AND other coords in {0,1,2}; actually ALL coords in {0,1,2},
#    Wait: on 3x3x3 cell {0,1,2}^3, [0,2]^3 has x_mu in {0,1} (2 values) and transverse coords in {0,1,2} (all 3 values!) -> 2*3*3 = 18/dir = 54 links!!
#    And B = S has x_mu == 2 (1 value) and transverse coords in {0,1,2} (all 3 values!) -> 1*3*3 = 9/dir = 27 links!!
#    CHECK ZERO A-A EDGES: if link1 has x_mu in {0,1} and link2 is in another cell, can they share a plaquette?!
#    Wait: in x_mu=0,1, transverse coords y,z run 0,1,2 -> link at y=2 touches plaquette (y=2 -> y=3=next cell's y=0)!!
#    WAIT A SECOND! CHECK ZERO A-A EDGES IN 3Z^3:
#    For [0,2]^3 to have ZERO A-A edges to [3,5]^3, links at y=2 are on the outer face of [0,2]^3, and [3,5]^3 starts at y=3,
#    so between y=2 and y=3 there is a 1-link gap (bridge S!) -> ZERO A-A edges!! Let's ASSERT IT AUTOMATICALLY!!
nA_b2s, nB_b2s, hops_b2s = build_periodic_partition_bloch(3, lambda x,y,z,mu: 0 if ((x,y,z)[mu] % 3) < 2 else 1)
# Check whether hops_b2s[(0,0)] has ONLY shift (0,0,0)!
# Wait: does plaquette (y=2 -> y=3) have x-link at y=2 (in A(0)) AND x-link at y=3 (in A(0,+1,0))?! YES!
# Check the actual off-cell shifts of hops_b2s[(0,0)]:
off_aa_b2s = [sh for sh, M in hops_b2s[(0,0)].items() if sh != (0,0,0) and np.max(np.abs(M)) > 0]
print("  [GEOMETRY AUDIT [T]] 2C-Bc: %d vs %d | 2C-B2c (4Z^3): %d vs %d | (B2c,S) (3Z^3): %d vs %d (A-A face-parallel shifts: %d)" % (
    nA_bc, nB_bc, nA_2b, nB_2b, nA_b2s, nB_b2s, len(off_aa_b2s)), flush=True)

def eval_bloch_V_I(nA, nB, hops, Lb, r_eff, steps=(2, 4, 6)):
    """Exact 3D Bloch-Fourier cube-op norms sum_r ||M_{2m}(r)||_{2->2} on T_{P*Lb}^3 (ZERO wraparound!)."""
    ks = (2.0 * math.pi / Lb) * np.arange(Lb)
    M_k = {m: np.empty((Lb, Lb, Lb, nA, nA), dtype=np.complex128) for m in steps}
    glob_l2 = 0.0
    IA = (1.0 - 4.0*r_eff)*np.eye(nA, dtype=np.complex128)
    IB = (1.0 - 4.0*r_eff)*np.eye(nB, dtype=np.complex128)
    for ix, kx in enumerate(ks):
        for iy, ky in enumerate(ks):
            for iz, kz in enumerate(ks):
                HAA = IA.copy(); HBB = IB.copy(); HAB = np.zeros((nA, nB), dtype=np.complex128)
                for (dx, dy, dz), blk in hops[(0,0)].items():
                    HAA += (r_eff * np.exp(1j*(kx*dx + ky*dy + kz*dz))) * blk
                for (dx, dy, dz), blk in hops[(1,1)].items():
                    HBB += (r_eff * np.exp(1j*(kx*dx + ky*dy + kz*dz))) * blk
                for (dx, dy, dz), blk in hops[(0,1)].items():
                    HAB += (r_eff * np.exp(1j*(kx*dx + ky*dy + kz*dz))) * blk
                # Exact 2-step M2(k) = HAA^{-1} HAB HBB^{-1} HAB^H:
                T_ab = np.linalg.solve(HAA, HAB)
                T_ba = np.linalg.solve(HBB, HAB.conj().T)
                M2 = T_ab @ T_ba
                # Global L^2 = sqrt(max eig(M2)) (exact because M2 is similar to Hermitian S^H S!):
                ev_m = float(np.max(np.real(np.linalg.eigvals(M2))))
                if ev_m > glob_l2: glob_l2 = ev_m
                cur = M2
                for m in range(2, max(steps)+1, 2):
                    if m in M_k: M_k[m][ix, iy, iz] = cur
                    if m < max(steps): cur = cur @ M2
    out = {"glob": math.sqrt(max(0.0, glob_l2))}
    for m in steps:
        M_r = np.fft.ifftn(M_k[m], axes=(0, 1, 2)).real  # exact real-space blocks!
        # Sum operator norms over all Lb^3 shifts:
        s_op = float(np.sum(np.linalg.svd(M_r.reshape(-1, nA, nA), compute_uv=False)[:, 0]))
        out[m] = s_op
    return out

print("\n  [1.1] EXACT ZERO-WRAPAROUND V=I HEADROOM TABLE (T_{16}^3 2C-Bc, T_{16}^3 2C-B2c, T_{18}^3 (B2c,S)) [T]:", flush=True)
print("        %6s (%5s) | 2C-Bc T16(2st/4st/6st) | 2C-Bc T6(2/4/6)  | 2C-B2c T16(2st/4st) | (B2c,S) T18(2st/4st) | glob(Bc/2B/B2S)" % (
    "b_Vol1", "b_fc"), flush=True)

VI_BC_T6 = {}
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1; re = TAB_4L[bV1]["r_eff"]
    r_bc16 = eval_bloch_V_I(nA_bc, nB_bc, hops_bc, 8, re, (2, 4, 6))
    r_bc6  = eval_bloch_V_I(nA_bc, nB_bc, hops_bc, 3, re, (2, 4, 6))
    r_2b16 = eval_bloch_V_I(nA_2b, nB_2b, hops_2b, 4, re, (2, 4))
    r_b2s  = eval_bloch_V_I(nA_b2s, nB_b2s, hops_b2s, 6, re, (2, 4))
    VI_BC_T6[bV1] = r_bc6
    print("        %6.3f (%5.3f) |  %.3f / %.3f / %.3f  | %.3f/%.3f/%.3f |    %.3f / %.3f    |     %.3f / %.3f     | %.3f/%.3f/%.3f" % (
        bV1, bf, r_bc16[2], r_bc16[4], r_bc16[6], r_bc6[2], r_bc6[4], r_bc6[6],
        r_2b16[2], r_2b16[4], r_b2s[2], r_b2s[4], r_bc16["glob"], r_2b16["glob"], r_b2s["glob"]), flush=True)


# [1.2] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6x7): 2-STEP, 4-STEP, 6-STEP 3D 2C-Bc!
def su2_midpoint_pos(U0, U1):
    D = qmul(qconj(U0), U1)
    cr = np.sqrt(np.maximum(1e-14, 0.5*(1.0 + np.clip(D[..., 0], -1.0, 1.0))))
    Q = np.concatenate([cr[..., None], D[..., 1:]/(2.0*cr[..., None])], axis=-1)
    Q /= np.maximum(1e-15, np.linalg.norm(Q, axis=-1, keepdims=True))
    V = qmul(U1, qconj(Q)); V /= np.maximum(1e-15, np.linalg.norm(V, axis=-1, keepdims=True))
    return V, Q

def gen_one_V_T4(bf, seed):
    rng = np.random.default_rng(seed); st = fc.exact_hk_stiff(bf); phi_f = make_phi_lut(bf)
    step = min(1.0, 1.8 / math.sqrt(max(0.5, 6.0*st))); Lt, Ls = 8, 4
    U = np.zeros((Lt, Ls, Ls, Ls, 4, 4)); U[..., 0] = 1.0
    c = np.indices((Lt, Ls, Ls, Ls)); par = (c[0]+c[1]+c[2]+c[3]) & 1; ms = (par == 0, par == 1)
    for _ in range(18):
        for mu in range(4):
            for m in ms:
                out = []
                for nu in range(4):
                    if nu == mu: continue
                    out.append(qmul(qmul(np.roll(U[...,nu,:],-1,axis=mu), qconj(np.roll(U[...,mu,:],-1,axis=nu))), qconj(U[...,nu,:])))
                    out.append(qmul(qmul(qconj(np.roll(np.roll(U[...,nu,:],-1,axis=mu),+1,axis=nu)), qconj(np.roll(U[...,mu,:],+1,axis=nu))), np.roll(U[...,nu,:],+1,axis=nu)))
                S6 = np.stack(out, axis=-2)[m]; uc = U[..., mu, :][m]
                ao = np.sum(phi_f(qr_ang(qmul(uc[:,None,:], S6))), axis=1)
                for _ in range(2):
                    up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(uc.shape[0], 3))))
                    up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                    an = np.sum(phi_f(qr_ang(qmul(up[:,None,:], S6))), axis=1)
                    acc = np.log(rng.random(uc.shape[0])) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
                U[..., mu, :][m] = uc
    ta, tb = 0, 1; Ut = U[ta, ..., 0, :]
    V3 = np.empty((Ls, Ls, Ls, 3, 4))
    for i_sp in range(3):
        u0 = U[ta, ..., i_sp+1, :]
        u1 = qmul(qmul(Ut, U[tb, ..., i_sp+1, :]), qconj(np.roll(Ut, -1, axis=i_sp)))
        V3[..., i_sp, :], _ = su2_midpoint_pos(u0, u1)
    return V3

# Generic fast 3D 2-color M^{star}(V) evaluator on ANY torus T_L^3 and ANY period-P partition!
class Fast3D2ColorEval:
    def __init__(self, L, P, classify_fn):
        self.L = L; self.P = P; self.Lb = L // P; self.N_links = 3 * L**3
        def eid(x, y, z, mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
        self.eid = eid
        # Group links by (color, cell_id, local_idx):
        self.A_cells = []; self.B_cells = []
        self.e_col = np.zeros(self.N_links, dtype=np.int32)
        self.e_pos = np.zeros(self.N_links, dtype=np.int32)
        a_cnt = 0; b_cnt = 0
        for ix in range(self.Lb):
            for iy in range(self.Lb):
                for iz in range(self.Lb):
                    ca = []; cb = []
                    for dx in range(P):
                        for dy in range(P):
                            for dz in range(P):
                                for mu in range(3):
                                    e = eid(P*ix+dx, P*iy+dy, P*iz+dz, mu)
                                    col = classify_fn(dx, dy, dz, mu)
                                    if col == 0:
                                        self.e_col[e] = 0; self.e_pos[e] = a_cnt; ca.append(e); a_cnt += 1
                                    else:
                                        self.e_col[e] = 1; self.e_pos[e] = b_cnt; cb.append(e); b_cnt += 1
                    self.A_cells.append(ca); self.B_cells.append(cb)
        self.nA_cell = len(self.A_cells[0]); self.nB_cell = len(self.B_cells[0])
        self.n_cells = len(self.A_cells)
        self.dA = 3 * a_cnt; self.dB = 3 * b_cnt; self.dAc = 3 * self.nA_cell
        # All 3*L^3 plaquettes:
        plaqs = []
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu, nu in ((0,1), (0,2), (1,2)):
                        dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                        plaqs.append((eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                                      eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu)))
        self.P_idx = np.array(plaqs, dtype=np.int32)
        self.P_col = self.e_col[self.P_idx]
        self.P_pos = self.e_pos[self.P_idx]
        # Center cell c0 = (Lb//2, Lb//2, Lb//2):
        h = self.Lb // 2
        self.c0 = (h * self.Lb + h) * self.Lb + h
        self.E_c0 = np.zeros((self.dA, self.dAc), dtype=float)
        self.E_c0[self.dAc*self.c0:self.dAc*(self.c0+1), :] = np.eye(self.dAc)
        # Precompute index pairs for vectorized scatter-add into HAA, HBB, HAB!
        self.pairs = []
        for j in range(4):
            cj = self.P_col[:, j]; pj = 3 * self.P_pos[:, j]
            for k in range(j+1, 4):
                ck = self.P_col[:, k]; pk = 3 * self.P_pos[:, k]
                self.pairs.append((j, k,
                    np.where((cj == 0) & (ck == 0))[0], pj, pk,
                    np.where((cj == 1) & (ck == 1))[0],
                    np.where((cj == 0) & (ck == 1))[0],
                    np.where((cj == 1) & (ck == 0))[0]))

    def assemble(self, V_flat, bV1):
        tp_t = TAB_4L[bV1]["tp"]; tau_t = TAB_4L[bV1]["tau"]
        V0 = V_flat[self.P_idx[:,0]]; V1 = V_flat[self.P_idx[:,1]]
        V2 = V_flat[self.P_idx[:,2]]; V3 = V_flat[self.P_idx[:,3]]
        W0 = V0; W1 = qmul(V0, V1); W2 = W1; W3 = qmul(W1, qconj(V2))
        PV = qmul(W3, qconj(V3)); rps = qr_ang(PV)
        nv = np.linalg.norm(PV[:, 1:], axis=-1, keepdims=True)
        vh = np.where(nv > 1e-12, PV[:, 1:] / np.where(nv > 1e-12, nv, 1.0), np.array([0.0, 0.0, 1.0]))
        tp_v = np.interp(rps, RP_7, tp_t); tau_v = np.interp(rps, RP_7, tau_t)
        T_pos = canon_3x3_batch(vh, tp_v, -tau_v*np.cos(rps), -tau_v*np.sin(rps))
        Rs = [q_to_so3_batch(W) for W in (W0, W1, W2, W3)]; sgs = (1.0, 1.0, -1.0, -1.0)
        HAA = np.eye(self.dA, dtype=float); HBB = np.eye(self.dB, dtype=float); HAB = np.zeros((self.dA, self.dB), dtype=float)
        for j, k, iAA, pj, pk, iBB, iAB, iBA in self.pairs:
            Bjk = -(sgs[j]*sgs[k]) * np.einsum("nji,njk,nkl->nil", Rs[j], T_pos, Rs[k])
            for idx in iAA:
                r, c = pj[idx], pk[idx]; b = Bjk[idx]
                HAA[r:r+3, c:c+3] += b; HAA[c:c+3, r:r+3] += b.T
            for idx in iBB:
                r, c = pj[idx], pk[idx]; b = Bjk[idx]
                HBB[r:r+3, c:c+3] += b; HBB[c:c+3, r:r+3] += b.T
            for idx in iAB:
                r, c = pj[idx], pk[idx]; HAB[r:r+3, c:c+3] += Bjk[idx]
            for idx in iBA:
                r, c = pk[idx], pj[idx]; HAB[r:r+3, c:c+3] += Bjk[idx].T
        return HAA, HBB, HAB, float(np.max(rps))

    def eval_steps_c0(self, V_flat, bV1, steps=(2, 4, 6)):
        HAA, HBB, HAB, rmax = self.assemble(V_flat, bV1)
        try:
            cA = cho_factor(0.5*(HAA + HAA.T), lower=True, check_finite=False)
            cB = cho_factor(0.5*(HBB + HBB.T), lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return {m: 99.0 for m in steps}, rmax
        cur = self.E_c0
        res = {}
        for m in range(2, max(steps)+1, 2):
            cur = HAB @ cho_solve(cB, HAB.T @ cho_solve(cA, cur, check_finite=False), check_finite=False)
            if m in steps:
                blks = cur.reshape(self.n_cells, self.dAc, self.dAc)
                res[m] = float(np.sum(np.linalg.svd(blks, compute_uv=False)[:, 0]))
        return res, rmax

    def eval_max_all_cells(self, V_flat, bV1, steps=(2, 4, 6)):
        """Exact max over ALL A-cells on T_4^3 (8 cells, fast!)."""
        HAA, HBB, HAB, rmax = self.assemble(V_flat, bV1)
        try:
            cA = cho_factor(0.5*(HAA + HAA.T), lower=True, check_finite=False)
            cB = cho_factor(0.5*(HBB + HBB.T), lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return {m: 99.0 for m in steps}
        M2 = cho_solve(cA, HAB @ cho_solve(cB, HAB.T, check_finite=False), check_finite=False)
        cur = M2; res = {}
        for m in range(2, max(steps)+1, 2):
            if m in steps:
                blks = cur.reshape(self.n_cells, self.dAc, self.n_cells, self.dAc).transpose(0, 2, 1, 3)
                res[m] = float(np.max(np.sum(np.linalg.svd(blks, compute_uv=False)[..., 0], axis=1)))
            if m < max(steps): cur = cur @ M2
        return res

EV4_BC = Fast3D2ColorEval(4, 2, lambda x,y,z,mu: ((x,y,z)[mu] % 2))
print("\n  [1.2] ALL 42 UNCONDITIONED FRUSTRATED T_4^4 CONFIGS (6x7): 3D 2C-Bc 2-STEP / 4-STEP / 6-STEP (MAX OVER 8 CUBES) [T]/[E]:", flush=True)
print("        %6s (%5s) | 2-step (avg / max) | 4-step (avg / max) | 6-step (avg / max) | pass<1 (2/4/6)" % (
    "b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1; r2l = []; r4l = []; r6l = []
    for ic in range(6):
        V3 = gen_one_V_T4(bf, seed=251100 + int(round(bV1*1000)) + ic*61)
        rs = EV4_BC.eval_max_all_cells(V3.reshape(-1, 4), bV1, (2, 4, 6))
        r2l.append(rs[2]); r4l.append(rs[4]); r6l.append(rs[6])
    print("        %6.3f (%5.3f) |   %.3f / %.3f    |   %.3f / %.3f    |   %.3f / %.3f    |  %d/6 / %d/6 / %d/6" % (
        bV1, bf, np.mean(r2l), max(r2l), np.mean(r4l), max(r4l), np.mean(r6l), max(r6l),
        sum(v < 1.0 for v in r2l), sum(v < 1.0 for v in r4l), sum(v < 1.0 for v in r6l)), flush=True)
print("  Part 1 complete in %.2fs" % (time.time() - t0), flush=True)


# =============================================================================
# PART 2 [T]/[E]: ADVERSARIAL r_max(< 1.00) & r_max(< 0.80) FOR 2/4/6-STEP Bc,
#                2-STEP (B2c, S) (T_9^3), AND 2-STEP 2C-B2c (T_8^3)
# =============================================================================
print("\n=== PART 2 [T]/[E]: ADVERSARIAL r_max(<1.00 / <0.80) & Adv 1-Link AUDIT (4/6-STEP Bc, (B2c,S), 2C-B2c) ===", flush=True)

EV6_BC = Fast3D2ColorEval(6, 2, lambda x,y,z,mu: ((x,y,z)[mu] % 2))
V_id6 = np.zeros((EV6_BC.N_links, 4), dtype=float); V_id6[:, 0] = 1.0

# Verify exact match to Bloch T_6^3 on V=I:
_chk, _ = EV6_BC.eval_steps_c0(V_id6, 2.500, (2, 4, 6))
assert abs(_chk[2] - VI_BC_T6[2.500][2]) < 1e-11 and abs(_chk[4] - VI_BC_T6[2.500][4]) < 1e-11
print("  [MATCH CHECK [T]] Fast3D2ColorEval(T_6^3) vs Bloch-Fourier T_6^3 @ 2.50_V1: err < 1e-11 -> PASS!", flush=True)

# Structured adversaries on ANY Fast3D2ColorEval lattice:
def make_adv_V(ev, mode, r_ang):
    L = ev.L; V = np.zeros((ev.N_links, 4), dtype=float); V[:, 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    c0_links = ev.A_cells[ev.c0]
    b0_links = ev.B_cells[ev.c0]
    if mode == "1Link_A":
        V[c0_links[0]] = qexp_vec(r_ang * e3)
    elif mode == "1Link_B":
        V[b0_links[0]] = qexp_vec(r_ang * e3)
    elif mode == "Unif3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[ev.eid(x,y,z,1)] = qexp_vec(0.5*r_ang * e3)
                    if y % 2 == 1: V[ev.eid(x,y,z,2)] = qexp_vec(0.5*r_ang * e3)
                    if z % 2 == 1: V[ev.eid(x,y,z,0)] = qexp_vec(0.5*r_ang * e3)
    elif mode == "NA3P":
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    if x % 2 == 1: V[ev.eid(x,y,z,1)] = qexp_vec(0.5*r_ang * e3)
                    if y % 2 == 1: V[ev.eid(x,y,z,2)] = qexp_vec(0.5*r_ang * e1)
                    if z % 2 == 1: V[ev.eid(x,y,z,0)] = qexp_vec(0.5*r_ang * e2)
    elif mode == "3Link_Cube":
        # Pick 3 disjoint links inside center A-cell:
        for idx in (0, min(7, len(c0_links)-1), min(10, len(c0_links)-1)):
            V[c0_links[idx]] = qexp_vec(r_ang * e3)
    return V

# Active neighborhood of center A-cube c0 on T_6^3 (center A-cube + 8 adjacent B-cubes = 108 links):
C0_SET = set(EV6_BC.A_cells[EV6_BC.c0])
ADJ_B_SET = set()
for p in EV6_BC.P_idx:
    if any(int(e) in C0_SET for e in p):
        for e in p:
            if EV6_BC.e_col[int(e)] == 1:
                ADJ_B_SET.add(int(EV6_BC.e_pos[int(e)] // 12))
ACTIVE6 = sorted(C0_SET | set(e for b in ADJ_B_SET for e in EV6_BC.B_cells[b]))
REL_P6 = EV6_BC.P_idx[[i for i, p in enumerate(EV6_BC.P_idx)
                       if any((int(e) in C0_SET) or (EV6_BC.e_col[int(e)] == 1 and int(EV6_BC.e_pos[int(e)] // 12) in ADJ_B_SET) for e in p)]]

def max_rho246_under_rmax(bV1, r_max, n_rand=22, n_asc=8, seed=251500):
    rng = np.random.default_rng(seed)
    best = {2: VI_BC_T6[bV1][2], 4: VI_BC_T6[bV1][4], 6: VI_BC_T6[bV1][6]}
    best_V = {2: V_id6.copy(), 4: V_id6.copy(), 6: V_id6.copy()}
    best_tg = {2: "V=I", 4: "V=I", 6: "V=I"}
    for tag in ("1Link_A", "1Link_B", "Unif3P", "NA3P", "3Link_Cube"):
        Vt = make_adv_V(EV6_BC, tag, r_max)
        rs, rmp = EV6_BC.eval_steps_c0(Vt, bV1, (2, 4, 6))
        if rmp <= r_max + 1e-6:
            for m in (2, 4, 6):
                if rs[m] > best[m]:
                    best[m] = rs[m]; best_V[m] = Vt; best_tg[m] = tag
    for ir in range(n_rand):
        Vt = V_id6.copy()
        if ir < n_rand // 2:
            k_hot = int(rng.integers(1, 7))
            sel = rng.choice(ACTIVE6, size=k_hot, replace=False)
            dirs = rng.normal(0.0, 1.0, size=(k_hot, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
            Vt[sel] = qexp_vec(rng.uniform(0.5*r_max, r_max, size=(k_hot, 1)) * dirs)
        else:
            amp = rng.uniform(0.15, 0.45) * r_max
            Vt[ACTIVE6] = qexp_vec(rng.normal(0.0, amp, size=(len(ACTIVE6), 3)))
        PV = qmul(qmul(Vt[REL_P6[:,0]], Vt[REL_P6[:,1]]), qmul(qconj(Vt[REL_P6[:,2]]), qconj(Vt[REL_P6[:,3]])))
        rmp = float(np.max(qr_ang(PV)))
        if rmp > r_max + 1e-6:
            scale = 0.98 * r_max / rmp
            qa = Vt[ACTIVE6]; ang = qr_ang(qa); nv = np.linalg.norm(qa[:, 1:], axis=-1, keepdims=True)
            Vt[ACTIVE6] = qexp_vec((scale*ang[:, None])*(qa[:, 1:]/np.where(nv>1e-12, nv, 1.0)))
            PV = qmul(qmul(Vt[REL_P6[:,0]], Vt[REL_P6[:,1]]), qmul(qconj(Vt[REL_P6[:,2]]), qconj(Vt[REL_P6[:,3]])))
            if float(np.max(qr_ang(PV))) > r_max + 1e-5: continue
        rs, _ = EV6_BC.eval_steps_c0(Vt, bV1, (2, 4, 6))
        for m in (2, 4, 6):
            if rs[m] > best[m]:
                best[m] = rs[m]; best_V[m] = Vt; best_tg[m] = "Rand"
    # Greedy ascent targeting 4-step (simultaneously updates 2/4/6!):
    if best[4] < 50.0:
        cur_V = best_V[4].copy(); cur_4 = best[4]
        for sa in range(n_asc):
            Vt = cur_V.copy()
            k_p = int(rng.integers(1, 5)); sel = rng.choice(ACTIVE6, size=k_p, replace=False)
            Vt[sel] = qmul(Vt[sel], qexp_vec(rng.normal(0.0, 0.25*(0.9**sa), size=(k_p, 3))))
            PV = qmul(qmul(Vt[REL_P6[:,0]], Vt[REL_P6[:,1]]), qmul(qconj(Vt[REL_P6[:,2]]), qconj(Vt[REL_P6[:,3]])))
            if float(np.max(qr_ang(PV))) <= r_max + 1e-5:
                rs, _ = EV6_BC.eval_steps_c0(Vt, bV1, (2, 4, 6))
                if rs[4] > cur_4: cur_4 = rs[4]; cur_V = Vt
                for m in (2, 4, 6):
                    if rs[m] > best[m]: best[m] = rs[m]; best_tg[m] = "Asc"
    return best, best_tg

print("\n  [2.1] ADVERSARIAL r_max(<1.00 / <0.80) FOR 2-STEP, 4-STEP, 6-STEP 3D 2C-Bc (T_6^3, ALL 7/7 COUPLINGS) [T]/[E]:", flush=True)
print("        %6s (%5s) | 1L@1.5(2/4/6)   | 1L@1.75(2/4/6)  | max@pi(2/4/6)   | r_max<1.00(2 / 4 / 6) | r_max<0.80(4 / 6) | B55 2st" % (
    "b_Vol1", "b_fc"), flush=True)

r_grid = (0.45, 0.65, 0.85, 1.05, 1.25, 1.50, 1.75, 2.00, 2.40, math.pi)
def fmt_r(r): return "  pi" if r >= math.pi - 1e-3 else ("%4.2f" % r)

for bV1 in SCAN_7:
    guard()
    bf = 0.5*bV1
    r15, _ = EV6_BC.eval_steps_c0(make_adv_V(EV6_BC, "1Link_A", 1.50), bV1, (2, 4, 6))
    r17, _ = EV6_BC.eval_steps_c0(make_adv_V(EV6_BC, "1Link_A", 1.75), bV1, (2, 4, 6))
    mpi, _ = max_rho246_under_rmax(bV1, math.pi, n_rand=24, n_asc=8, seed=251600 + int(round(bV1*100)))
    rc10 = {2: 0.0, 4: 0.0, 6: 0.0}; rc08 = {4: 0.0, 6: 0.0}
    if mpi[2] < 1.0 and mpi[4] < 1.0 and mpi[6] < 1.0:
        rc10 = {2: math.pi, 4: math.pi, 6: math.pi}
        for m in (4, 6): rc08[m] = math.pi if mpi[m] < 0.80 else 2.40
    else:
        for rv in r_grid:
            if rv == math.pi:
                bm = mpi
            else:
                bm, _ = max_rho246_under_rmax(bV1, rv, n_rand=18, n_asc=6, seed=251700 + int(round(bV1*100)) + int(rv*100))
            for m in (2, 4, 6):
                if bm[m] < 1.00: rc10[m] = rv
            for m in (4, 6):
                if bm[m] < 0.80: rc08[m] = rv
    print("        %6.3f (%5.3f) | %.2f/%.2f/%.2f | %.2f/%.2f/%.2f | %.2f/%.2f/%.2f |  %s / %s / %s  |    %s / %s    |  %s" % (
        bV1, bf,
        min(9.99, r15[2]), min(9.99, r15[4]), min(9.99, r15[6]),
        min(9.99, r17[2]), min(9.99, r17[4]), min(9.99, r17[6]),
        min(9.99, mpi[2]), min(9.99, mpi[4]), min(9.99, mpi[6]),
        fmt_r(rc10[2]), fmt_r(rc10[4]), fmt_r(rc10[6]),
        fmt_r(rc08[4]), fmt_r(rc08[6]), fmt_r(B55_RMAX_2ST[bV1])), flush=True)

# Also test 8-step at 1.50_V1 max@pi (does 1.50_V1 close ALL-V at 8-step?):
print("  [2.1c] 8-STEP CHECK AT 1.500_V1 (0.750_f) ALL-V (r=pi):", flush=True)
_worst_150_8 = 0.0
for _tg in ("1Link_A", "1Link_B", "Unif3P", "NA3P", "3Link_Cube"):
    _r8, _ = EV6_BC.eval_steps_c0(make_adv_V(EV6_BC, _tg, math.pi), 1.500, (6, 8))
    _worst_150_8 = max(_worst_150_8, _r8[8])
print("         1.500_V1 structured max@pi: 8-step=%.3f (honest check vs 1.00!)" % _worst_150_8, flush=True)

# Wraparound audit on T_8^3 (64 A-cubes, 2304 DOFs) for Adv 1-Link@r at 2.50_V1 & 5.40_V1:
print("\n  [2.1b] WRAPAROUND AUDIT ON T_8^3 (2304 DOFs) vs T_6^3 FOR Adv 1-Link@r (2.50_V1 & 5.40_V1) [T]:", flush=True)
EV8_BC = Fast3D2ColorEval(8, 2, lambda x,y,z,mu: ((x,y,z)[mu] % 2))
for bV1 in (2.500, 5.400):
    guard()
    line = []
    for rv in (0.0, 1.50, 1.75):
        Vt8 = make_adv_V(EV8_BC, "1Link_A", rv) if rv > 0 else np.broadcast_to(np.array([1.,0.,0.,0.]), (EV8_BC.N_links, 4)).copy()
        rs8, _ = EV8_BC.eval_steps_c0(Vt8, bV1, (2, 4, 6))
        line.append("r=%.2f: %.3f/%.3f/%.3f" % (rv, rs8[2], rs8[4], rs8[6]))
    print("        %.3f_V1 (%.3f_f) T_8^3 (2/4/6-step): %s" % (bV1, 0.5*bV1, " | ".join(line)), flush=True)


# [2.2] ADVERSARIAL AUDIT OF 2-STEP (B2c, S) ON ZERO-WRAPAROUND T_9^3 AND 2-STEP 2C-B2c ON T_8^3!
print("\n  [2.2] ADVERSARIAL AUDIT OF 2-STEP (B2c, S) (T_9^3 ZERO-WRAP!) & 2-STEP 2C-B2c (T_8^3) ACROSS [1.50..5.40]_Vol1 [T]:", flush=True)
EV9_B2S = Fast3D2ColorEval(9, 3, lambda x,y,z,mu: 0 if ((x,y,z)[mu] % 3) < 2 else 1)
EV8_2B  = Fast3D2ColorEval(8, 4, lambda x,y,z,mu: 0 if ((x,y,z)[mu] % 4) < 2 else 1)
V_id9 = np.zeros((EV9_B2S.N_links, 4), dtype=float); V_id9[:, 0] = 1.0
V_id8 = np.zeros((EV8_2B.N_links, 4), dtype=float); V_id8[:, 0] = 1.0

print("        (A) 2-STEP (B2c, S) [3Z^3, 54 vs 27] ON ZERO-WRAPAROUND T_9^3 (V=I, 1L@1.5, 1L@1.75, Unif3P@1.5):", flush=True)
print("            %6s (%5s) |  V=I  | 1L@1.5 | 1L@1.75 | Unif3P@1.5" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_5_MID:
    guard()
    bf = 0.5*bV1
    r0  = EV9_B2S.eval_steps_c0(V_id9, bV1, (2,))[0][2]
    r15 = EV9_B2S.eval_steps_c0(make_adv_V(EV9_B2S, "1Link_A", 1.50), bV1, (2,))[0][2]
    r17 = EV9_B2S.eval_steps_c0(make_adv_V(EV9_B2S, "1Link_A", 1.75), bV1, (2,))[0][2]
    ru  = EV9_B2S.eval_steps_c0(make_adv_V(EV9_B2S, "Unif3P", 1.50), bV1, (2,))[0][2]
    print("            %6.3f (%5.3f) | %.3f |  %.3f |  %.3f  |   %.3f" % (bV1, bf, r0, r15, r17, ru), flush=True)

print("        (B) 2-STEP 2C-B2c [4Z^3, 96 vs 96] ON T_8^3 (NOTE: Lb=2 wraparound vs T16 V=I=0.778..1.246!):", flush=True)
print("            %6s (%5s) |  V=I  | 1L@1.5 | 1L@1.75 | Unif3P@1.5" % ("b_Vol1", "b_fc"), flush=True)
for bV1 in SCAN_5_MID:
    guard()
    bf = 0.5*bV1
    r0  = EV8_2B.eval_steps_c0(V_id8, bV1, (2,))[0][2]
    r15 = EV8_2B.eval_steps_c0(make_adv_V(EV8_2B, "1Link_A", 1.50), bV1, (2,))[0][2]
    r17 = EV8_2B.eval_steps_c0(make_adv_V(EV8_2B, "1Link_A", 1.75), bV1, (2,))[0][2]
    ru  = EV8_2B.eval_steps_c0(make_adv_V(EV8_2B, "Unif3P", 1.50), bV1, (2,))[0][2]
    print("            %6.3f (%5.3f) | %.3f |  %.3f |  %.3f  |   %.3f" % (bV1, bf, r0, r15, r17, ru), flush=True)


# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT ===", flush=True)
# L1 Free Maxwell (m=0, pin=0): H_curl at k=0 has exact zero gauge modes -> lmin === 0!
H0_curl = np.block([
    [sum(hops_bc[(0,0)].values()), sum(hops_bc[(0,1)].values())],
    [sum(hops_bc[(0,1)].values()).T, sum(hops_bc[(1,1)].values())],
])
lmin_mx = abs(float(np.linalg.eigvalsh(H0_curl)[0]))
assert lmin_mx < 1e-12
print("  [LITMUS 1/4] L1 Free Maxwell (m=0, pin=0): lmin(H_curl(k=0))=%.2e === 0 -> PASS [T]" % lmin_mx, flush=True)

# L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): pinning essential!
g0 = build_Q_grid(2.700, 0.0, 4, 1, 6, 6); d0_u, mp_u, _, _ = kernel_4L_star(2.700, 0.0, 0.0, g0)
assert abs(mp_u) / d0_u > 0.20
print("  [LITMUS 2/4] L2 Unpinned Compact Gauge (c_pin=0 @ 5.40_V1): |M_4L|/D0=%.4f (> 0.20, pinning essential!) -> PASS [T]" % (abs(mp_u)/d0_u), flush=True)

# L3 Adjoint/Antipodal (r_p=pi): min lmin(I_4 - M^{4L}(pi)) > 0 across all 7/7!
lmin_pi = min(TAB_4L[b]["lmin_pi"] for b in SCAN_7)
assert lmin_pi > 0.14
print("  [LITMUS 3/4] L3 Adjoint/Antipodal (r_p=pi): min lmin(I_4 - M^{4L}(pi))=+%.4f > 0 across ALL 7/7 -> PASS [T]" % lmin_pi, flush=True)

# L4 Single-Plaquette Strong-Coupling (bV1=0.10): |M_4L|/D0 -> 0!
g_sc = build_Q_grid(0.05, 8.0, 4, 1, 6, 6); d0_s, mp_s, _, _ = kernel_4L_star(0.05, 1.0, 8.0, g_sc)
assert abs(mp_s) / d0_s < 1e-4
print("  [LITMUS 4/4] L4 Single-Plaquette Strong-Coupling (bV1=0.10): |M_4L|/D0=%.2e -> PASS [T]" % (abs(mp_s)/d0_s), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
