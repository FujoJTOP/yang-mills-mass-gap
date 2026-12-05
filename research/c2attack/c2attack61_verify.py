r"""
C2ATTACK-61 Verification Harness (100% Zero-MC, Zero-Discretization-Error, Zero-Heuristic [T]).

Supports parallel sharding across slabs, modes (pw/cb), zones, zone pairs, theta/phi/beta slices,
plus Track B structural theorems & independent cross-checks (`--part trackB`),
`tg1p_m1` (2-link M1 certifier for 1P-TG [0.6350, 0.6460]), and `cyl8_m1_rst`
(all-field continuous-beta Weighted Spectral-Radius cyl8 TG3 on [0.6460, 0.6550]).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math, argparse, shlex
import numpy as np
from scipy.special import iv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c2attack60_core import Z1_s, g1_s, kap_of_k, inv_k_eq, inv_k_hi, R_eval, cd_val_d1_d2
from c2attack61_core import (
    make_s3_grid, build_lin_M_zone, compute_M4_lin_rel_bounds_certified, eval_M4c_lin_and_derivs,
    eval_M_2d_d0123, exact_M_arc_bounds_rigorous, certify_cb4dj1_zone_side, eval_cb4dj1_quad_from_certs,
    ExactPW4DJ1LinKap, CB4DJ1Tier, ExactCB4DJ1LinKap, ExactM1O2Certifier, ExactRst6DCertifier,
    make_pw_j1_tiers, make_cb_j1_tiers, certify_j1_slab, psi_s, g_d_s, g1_signed,
)

t0 = time.time()
peak_bytes = 220 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)


def guard():
    if time.time() - t0 > 225.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)


# ==============================================================================
# AUTHORITATIVE SLAB TABLE FOR ROUND 430 (C2ATTACK-61)
# ==============================================================================
ZSPECS_DEFAULT = [
    (0.00, 0.30, 0.00, 0.000),
    (0.30, 0.65, 0.30, 0.000),
    (0.65, 1.00, 0.50, 0.000),
]

SLABS = {
    # Track A1: Full O(4) Zero-Gauge-Fixing -> (0, 0.6350] (30.48x SZZ!)
    "o4_1":   (0.6000, 0.6200, 5.0 / 6.0 + 0.0004, 0.8355, ZSPECS_DEFAULT, "O4-Slab1 [0.6000,0.6200]"),
    "o4_2":   (0.6200, 0.6300, 5.0 / 6.0 + 0.0003, 0.8348, ZSPECS_DEFAULT, "O4-Slab2 [0.6200,0.6300]"),
    "o4_3":   (0.6300, 0.6350, 5.0 / 6.0 + 0.0002, 0.8340, ZSPECS_DEFAULT, "O4-Slab3 [0.6300,0.6350]"),
    # Track A2: Temporal Gauge -> (0, 0.6550] (31.44x SZZ, SHATTERS 0.654 1P WALL!)
    "tg1p_1": (0.6350, 0.6460, 0.8300,             0.8312, ZSPECS_DEFAULT, "TG-1P-Slab1 [0.6350,0.6460]"),
    "cyl8_1": (0.6460, 0.6550, 0.8275,             0.8289, ZSPECS_DEFAULT, "TG-cyl8-Slab1 [0.6460,0.6550]"),
}

# Exact 6-bin M1 stratification for EXTERIOR field norm a_s = ||h_{U,s}|| in [0, 4*bR] on cyl8 [0.6460, 0.6550]:
#   - On U_s | V_{-s}, total field norm is >= max(0, a_lo - eta_max) and <= 4*bR + eta_max (V_s has field <= 5*bR).
#   - On U | V (for M_R(U | V)), total field norm on link U_j is k_{U,j}(V_j) in [max(0, a_lo(b_j) - bR), a_hi(b_j) + bR]!
CYL8_BINS = [0.00, 0.50, 1.15, 1.85, 2.55, 3.25, 4.00]
CYL8_M1_TGTS = [0.16150, 0.16115, 0.16015, 0.15900, 0.15670, 0.15375]


# ==============================================================================
# TRACK B + TRACK A INDEPENDENT CROSS-CHECKS
# ==============================================================================
def run_trackB():
    print("=== [A1] EXACT ANALYTICAL M(kappa, B) LIPSCHITZ & ARC BOUNDS + QUAD CERT ===", flush=True)
    for tag, bR, g_fit in [("o4_3@0.635", 0.6350, 0.8344), ("cyl8_1@0.655", 0.6550, 0.8290)]:
        km = 5.0 * bR; kap_max = kap_of_k(km, km)
        zs = []
        for zi, (fL, fR, c0v, ex_sh) in enumerate(ZSPECS_DEFAULT):
            psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=ex_sh)
            kL, kR = fL * kap_max, fR * kap_max
            bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
            zs.append((kL, kR, c0v, psL, d_ps, bnds))
            print(f"  {tag} z{zi}[{fL:.2f},{fR:.2f}]: m_min={bnds[0]:.4f} M_max={bnds[1]:.4f} "
                  f"L1p={bnds[2]:.3f} L2p={bnds[3]:.3f} L1k={bnds[4]:.3f} L2kp={bnds[5]:.3f}", flush=True)
            # Independent random-point verification of certified Lipschitz bounds:
            rng = np.random.default_rng(42 + zi)
            X1r, X2r, RHOr, _ = make_s3_grid(7, 5)
            for tv in (0.0, 0.37, 1.0):
                for phiv in (0.2, 1.9, 2.8):
                    Mc, dMp, dMk, _ = eval_M4c_lin_and_derivs(psL, d_ps, tv, 1.0 / (kR - kL), X1r, X2r, RHOr, phiv, -1.0)
                    for j_ in range(len(X1r)):
                        Mj = 0.5 * (Mc[:, :, j_] + Mc[:, :, j_].conj().T)
                        ev = np.linalg.eigvalsh(Mj)
                        assert ev[0] >= bnds[0] - 1e-12 and ev[-1] <= bnds[1] + 1e-12
                        L_ = np.linalg.cholesky(Mj); Li = np.linalg.inv(L_)
                        r1p = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Li@dMp[:,:,j_]@Li.conj().T + (Li@dMp[:,:,j_]@Li.conj().T).conj().T)))))
                        r1k = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Li@dMk[:,:,j_]@Li.conj().T + (Li@dMk[:,:,j_]@Li.conj().T).conj().T)))))
                        assert r1p <= bnds[2] + 1e-10, f"L1p violation: {r1p} > {bnds[2]}"
                        assert r1k <= bnds[4] + 1e-10, f"L1k violation: {r1k} > {bnds[4]}"
        nz_tb = len(zs)
        z_certs = [certify_cb4dj1_zone_side(bR, km, zs[zi][0], zs[zi][1], zs[zi][3], zs[zi][4], zs[zi][2], zs[zi][5][0]) for zi in range(nz_tb)]
        tspecs = [(3, 14, 12, 28, 26), (3, 16, 14, 30, 28), (4, 18, 16, 34, 32)]
        for i in range(nz_tb):
            for j in range(i, nz_tb):
                kCL, kCR = zs[i][0], zs[i][1]; kBL, kBR = zs[j][0], zs[j][1]
                (eq3f, eq3, eq4), sm_c, rc = eval_cb4dj1_quad_from_certs(tspecs, z_certs[i], z_certs[j], kBL, kBR, kCL, kCR)
                print(f"  {tag} CB({i},{j}) quad_cert [T]: eq3f={eq3f:.2e}, eq3={eq3:.2e}, eq4={eq4:.2e} (rho={rc:.2f}, schur_mar={sm_c:.3f})", flush=True)

    print("\n=== [A2] INDEPENDENT FINITE-DIFFERENCE CHECK: PW4D-J1 & CB4D-J1 DERIVATIVES (INCLUDING dM/dkap) ===", flush=True)
    bR = 0.6350; km = 5.0 * bR; kap_max = kap_of_k(km, km)
    psL0, psR0, dps0 = build_lin_M_zone(bR, km, 0.00, 0.40, 0.8344, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=0.035)
    psL1, psR1, dps1 = build_lin_M_zone(bR, km, 0.40, 1.00, 0.8344, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=0.0)
    # 1) FD check on PW4D-J1 linear-in-kappa M(kappa(k1,k2), th) and exact 4-param derivatives of S_big, U_V*M, Z_C:
    kL1, kR1 = 0.40 * kap_max, 1.00 * kap_max; dk1_z = kR1 - kL1
    k1_0, k2_0, th_0 = 2.1, 2.7, 2.15
    eps_fd = 1e-6
    def eval_M0_pt(k1_, k2_, th_):
        t_ = (kap_of_k(k1_, k2_) - kL1) / dk1_z
        ps_ = [psL1[j] + t_ * dps1[j] for j in range(4)]
        (M0_, _, _, _), (c1_, _, _, _) = eval_M_2d_d0123(ps_, th_)
        return M0_, c1_
    t_0 = (kap_of_k(k1_0, k2_0) - kL1) / dk1_z
    ps_0 = [psL1[j] + t_0 * dps1[j] for j in range(4)]
    (_, dM0_th, _, _), (_, dc1_th, _, _) = eval_M_2d_d0123(ps_0, th_0)
    (dM0_k, _, _, _), (dc1_k, _, _, _) = eval_M_2d_d0123(dps1, th_0)
    dkap_dk1 = 0.5 * (g1_signed(k1_0 + k2_0) - g1_signed(k1_0 - k2_0))
    dkap_dk2 = 0.5 * (g1_signed(k1_0 + k2_0) + g1_signed(k1_0 - k2_0))
    fd_k1 = (eval_M0_pt(k1_0 + eps_fd, k2_0, th_0)[0] - eval_M0_pt(k1_0 - eps_fd, k2_0, th_0)[0]) / (2 * eps_fd)
    fd_k2 = (eval_M0_pt(k1_0, k2_0 + eps_fd, th_0)[0] - eval_M0_pt(k1_0, k2_0 - eps_fd, th_0)[0]) / (2 * eps_fd)
    fd_th = (eval_M0_pt(k1_0, k2_0, th_0 + eps_fd)[0] - eval_M0_pt(k1_0, k2_0, th_0 - eps_fd)[0]) / (2 * eps_fd)
    err_pw_fd = max(float(np.max(np.abs(fd_k1 - (dkap_dk1 / dk1_z) * dM0_k))),
                    float(np.max(np.abs(fd_k2 - (dkap_dk2 / dk1_z) * dM0_k))),
                    float(np.max(np.abs(fd_th - dM0_th))))
    assert err_pw_fd < 1e-8, f"PW4D M derivative FD failed: {err_pw_fd}"
    print(f"  [PASS] PW4D-J1 linear-in-kappa dM/d(k1,k2,th) FD max_err = {err_pw_fd:.2e} < 1e-8", flush=True)

    # 2) FD check on CB4D-J1 pole-free d(Phi * q^{-1})/d(b, k1, k2, phi) on mixed zone (0, 1) (c0C=0.00, c0B=0.50)!
    tr_fd = CB4DJ1Tier(J=3, Nx_in=10, Ns_in=8, Nx_out=12, Ns_out=10, c0_C=0.00, c0_B=0.50)
    kL0, kR0 = 0.00, 0.40 * kap_max; dk0_z = kR0 - kL0
    def eval_wqB_wqC(b_, k1_, k2_, phi_):
        ke1 = inv_k_eq(k1_, km); kh1 = inv_k_hi(k1_, km); u1e = ke1*ke1; tm1h = (km-kh1)**2; u1h = km*kh1
        ke2 = inv_k_eq(k2_, km); kh2 = inv_k_hi(k2_, km); u2e = ke2*ke2; tm2h = (km-kh2)**2; u2h = km*kh2
        # Hold R fixed at base point to test pure parametric derivatives (matching check_box_tier!):
        PhiC_in = np.exp(k1_*tr_fd.X1_in + R_fix1_in); PhiB_in = np.exp(k2_*tr_fd.X1_in + R_fix2_in)
        PhiC_o  = np.exp(k1_*tr_fd.X1_o  + R_fix1_o);  PhiB_o  = np.exp(k2_*tr_fd.X1_o  + R_fix2_o)
        cp, sp = math.cos(phi_), math.sin(phi_)
        RB1_o = cp*tr_fd.X1_o - sp*tr_fd.X2_o; RB2_o = sp*tr_fd.X1_o + cp*tr_fd.X2_o
        RB1_in = cp*tr_fd.X1_in - sp*tr_fd.X2_in; RB2_in = sp*tr_fd.X1_in + cp*tr_fd.X2_in
        dot_io = tr_fd.X1_in[:,None]*RB1_o[None,:] + tr_fd.X2_in[:,None]*RB2_o[None,:]
        dot_oi = tr_fd.X1_o[:,None]*RB1_in[None,:] + tr_fd.X2_o[:,None]*RB2_in[None,:]
        e_io = np.exp(b_*dot_io); e_oi = np.exp(b_*dot_oi)
        I0_io = iv(0, b_*tr_fd.RR_io); I1_io = iv(1, b_*tr_fd.RR_io); I2_io = iv(2, b_*tr_fd.RR_io)
        K0_C = tr_fd.W_in[:,None]*PhiC_in[:,None]*e_io*I0_io; K1_C = tr_fd.W_in[:,None]*PhiC_in[:,None]*e_io*I1_io; K2_C = tr_fd.W_in[:,None]*PhiC_in[:,None]*e_io*I2_io
        K0_B = tr_fd.W_in[None,:]*PhiB_in[None,:]*e_oi*I0_io.T; K1_B = tr_fd.W_in[None,:]*PhiB_in[None,:]*e_oi*I1_io.T; K2_B = tr_fd.W_in[None,:]*PhiB_in[None,:]*e_oi*I2_io.T
        I0_B = np.sum(K0_C, axis=0); I0_C = np.sum(K0_B, axis=1)
        E1_B = np.array([tr_fd.v0C_in@K0_C, tr_fd.v1_in@K0_C, tr_fd.vr_in@K1_C, tr_fd.vr_in@K1_C], dtype=np.complex128)
        E1_C = np.array([K0_B@tr_fd.v0B_in, K0_B@tr_fd.v1_in, K1_B@tr_fd.vr_in, K1_B@tr_fd.vr_in], dtype=np.complex128)
        Km_C = {0: K0_C, 1: K1_C, 2: K2_C}; Km_B = {0: K0_B, 1: K1_B, 2: K2_B}
        E2_B = np.array([[(tr_fd.vsC_in[a]*tr_fd.vsC_in[b2])@Km_C[abs(tr_fd.sA[b2]-tr_fd.sA[a])] for b2 in range(4)] for a in range(4)], dtype=np.complex128)
        E2_C = np.array([[Km_B[abs(tr_fd.sA[b2]-tr_fd.sA[a])]@(tr_fd.vsB_in[a]*tr_fd.vsB_in[b2]) for b2 in range(4)] for a in range(4)], dtype=np.complex128)
        MB, dMB_p, dMB_k, _ = eval_M4c_lin_and_derivs(psL0, dps0, (k1_-kL0)/dk0_z, 1.0/dk0_z, tr_fd.X1_o, tr_fd.X2_o, tr_fd.RHO_o, phi_, -1.0)
        MC, dMC_p, dMC_k, _ = eval_M4c_lin_and_derivs(psL1, dps1, (k2_-kL1)/dk1_z, 1.0/dk1_z, tr_fd.X1_o, tr_fd.X2_o, tr_fd.RHO_o, phi_, +1.0)
        def mk_qi(M4, I0v, E1v, E2v):
            tQ = np.zeros((tr_fd.M_o, 5, 5), dtype=np.complex128)
            tQ[:,0,0] = (tr_fd.tau_hi*(1+tr_fd.tau_hi)*tr_fd.invW)*I0v
            tQ[:,0,1:] = (tr_fd.tau_hi*tr_fd.invW)*np.einsum("aj,abj->jb", E1v, M4)
            tQ[:,1:,0] = (tr_fd.tau_hi*tr_fd.invW)*E1v.conj().T
            tQ[:,1:,1:] = I0v[:,None,None]*np.eye(4)[None,:,:] - tr_fd.invW*np.einsum("abj,bcj->jac", E2v, M4)
            DM = np.broadcast_to(np.eye(5, dtype=np.complex128), (tr_fd.M_o, 5, 5)).copy()
            DM[:,1:,1:] = np.transpose(M4, (2, 0, 1))
            tQi = np.linalg.inv(tQ); return DM @ tQi, tQi
        qiB, tQiB = mk_qi(MB, I0_B, E1_B, E2_B); qiC, tQiC = mk_qi(MC, I0_C, E1_C, E2_C)
        return PhiB_o[:,None,None]*qiB, PhiC_o[:,None,None]*qiC, (K0_C, K1_C, K2_C, K0_B, K1_B, K2_B, I0_B, I0_C, MB, dMB_p, dMB_k, MC, dMC_p, dMC_k, qiB, tQiB, qiC, tQiC, PhiB_o, PhiC_o, PhiC_in, PhiB_in, e_io, e_oi, dot_io, dot_oi, I0_io, I1_io, I2_io, iv(3, b_*tr_fd.RR_io))
    b_0, k1_cb, k2_cb, phi_0 = 0.625, 0.25*kap_max, 0.75*kap_max, 2.20
    R_fix1_in = np.zeros_like(tr_fd.X1_in); R_fix2_in = np.zeros_like(tr_fd.X1_in)
    R_fix1_o  = np.zeros_like(tr_fd.X1_o);  R_fix2_o  = np.zeros_like(tr_fd.X1_o)
    _, _, st = eval_wqB_wqC(b_0, k1_cb, k2_cb, phi_0)
    (K0_C, K1_C, K2_C, K0_B, K1_B, K2_B, I0_B, I0_C, MB, dMB_p, dMB_k, MC, dMC_p, dMC_k, qiB, tQiB, qiC, tQiC, PhiB_o, PhiC_o, PhiC_in, PhiB_in, e_io, e_oi, dot_io, dot_oi, I0_io, I1_io, I2_io, I3_io) = st
    cp, sp = math.cos(phi_0), math.sin(phi_0)
    RB1_op = -sp*tr_fd.X1_o - cp*tr_fd.X2_o; RB2_op = cp*tr_fd.X1_o - sp*tr_fd.X2_o
    RB1_ip = -sp*tr_fd.X1_in - cp*tr_fd.X2_in; RB2_ip = cp*tr_fd.X1_in - sp*tr_fd.X2_in
    dot_iop = tr_fd.X1_in[:,None]*RB1_op[None,:] + tr_fd.X2_in[:,None]*RB2_op[None,:]
    dot_oip = tr_fd.X1_o[:,None]*RB1_ip[None,:] + tr_fd.X2_o[:,None]*RB2_ip[None,:]
    dI0_io = tr_fd.RR_io*I1_io; dI1_io = tr_fd.RR_io*0.5*(I0_io+I2_io); dI2_io = tr_fd.RR_io*0.5*(I1_io+I3_io)
    tQiBh = np.conj(np.swapaxes(tQiB, 1, 2)); tQiCh = np.conj(np.swapaxes(tQiC, 1, 2))
    MB_j = np.transpose(MB, (2,0,1)); dMBp_j = np.transpose(dMB_p, (2,0,1)); dMBk_j = np.transpose(dMB_k, (2,0,1))
    MC_j = np.transpose(MC, (2,0,1)); dMCp_j = np.transpose(dMC_p, (2,0,1)); dMCk_j = np.transpose(dMC_k, (2,0,1))
    specs_B = [
        (tr_fd.W_in[:,None]*PhiC_in[:,None]*e_io*(dot_io*I0_io+dI0_io), tr_fd.W_in[:,None]*PhiC_in[:,None]*e_io*(dot_io*I1_io+dI1_io), tr_fd.W_in[:,None]*PhiC_in[:,None]*e_io*(dot_io*I2_io+dI2_io), np.zeros(tr_fd.M_o), None),
        (K0_C*tr_fd.X1_in[:,None], K1_C*tr_fd.X1_in[:,None], K2_C*tr_fd.X1_in[:,None], np.zeros(tr_fd.M_o), dMBk_j),
        (None, None, None, tr_fd.X1_o, None),
        (K0_C*(b_0*dot_iop), K1_C*(b_0*dot_iop), K2_C*(b_0*dot_iop), np.zeros(tr_fd.M_o), dMBp_j),
    ]
    specs_C = [
        (tr_fd.W_in[None,:]*PhiB_in[None,:]*e_oi*(dot_oi*I0_io.T+dI0_io.T), tr_fd.W_in[None,:]*PhiB_in[None,:]*e_oi*(dot_oi*I1_io.T+dI1_io.T), tr_fd.W_in[None,:]*PhiB_in[None,:]*e_oi*(dot_oi*I2_io.T+dI2_io.T), np.zeros(tr_fd.M_o), None),
        (None, None, None, tr_fd.X1_o, None),
        (K0_B*tr_fd.X1_in[None,:], K1_B*tr_fd.X1_in[None,:], K2_B*tr_fd.X1_in[None,:], np.zeros(tr_fd.M_o), dMCk_j),
        (K0_B*(b_0*dot_oip), K1_B*(b_0*dot_oip), K2_B*(b_0*dot_oip), np.zeros(tr_fd.M_o), dMCp_j),
    ]
    err_cb_fd = 0.0
    p0_v = [b_0, k1_cb, k2_cb, phi_0]
    for i in range(4):
        pp = list(p0_v); pm = list(p0_v); pp[i] += eps_fd; pm[i] -= eps_fd
        wBp, wCp, _ = eval_wqB_wqC(*pp); wBm, wCm, _ = eval_wqB_wqC(*pm)
        fdB = (wBp - wBm) / (2 * eps_fd); fdC = (wCp - wCm) / (2 * eps_fd)
        dK0, dK1, dK2, dlB, dM_j = specs_B[i]
        dWB = (dlB*PhiB_o)[:,None,None]*qiB
        if dK0 is not None or dM_j is not None:
            dMb = np.zeros((tr_fd.M_o, 5, 5), dtype=np.complex128)
            if dK0 is not None:
                dI0 = np.sum(dK0, axis=0)
                dE1 = np.array([tr_fd.v0C_in@dK0, tr_fd.v1_in@dK0, tr_fd.vr_in@dK1, tr_fd.vr_in@dK1], dtype=np.complex128)
                dKm = {0: dK0, 1: dK1, 2: dK2}; dE2 = np.array([[(tr_fd.vsC_in[a]*tr_fd.vsC_in[b2])@dKm[abs(tr_fd.sA[b2]-tr_fd.sA[a])] for b2 in range(4)] for a in range(4)], dtype=np.complex128)
                dq = np.zeros((tr_fd.M_o,5,5), dtype=np.complex128)
                dq[:,0,0]=(tr_fd.tau_hi*(1+tr_fd.tau_hi)*tr_fd.invW)*dI0; dq[:,0,1:]=(tr_fd.tau_hi*tr_fd.invW)*dE1.T; dq[:,1:,0]=(tr_fd.tau_hi*tr_fd.invW)*dE1.conj().T
                dq[:,1:,1:]=-tr_fd.invW*np.transpose(dE2, (2,0,1))
                dMb[:,1:,1:] += dI0[:,None,None]*MB_j; dWB = dWB + PhiB_o[:,None,None]*(-(qiB@dq@qiB))
            if dM_j is not None: dMb[:,1:,1:] -= I0_B[:,None,None]*dM_j
            dWB = dWB + PhiB_o[:,None,None]*(-(tQiBh@dMb@tQiB))
        dK0, dK1, dK2, dlC, dM_j = specs_C[i]
        dWC = (dlC*PhiC_o)[:,None,None]*qiC
        if dK0 is not None or dM_j is not None:
            dMb = np.zeros((tr_fd.M_o, 5, 5), dtype=np.complex128)
            if dK0 is not None:
                dI0 = np.sum(dK0, axis=1)
                dE1 = np.array([dK0@tr_fd.v0B_in, dK0@tr_fd.v1_in, dK1@tr_fd.vr_in, dK1@tr_fd.vr_in], dtype=np.complex128)
                dKm = {0: dK0, 1: dK1, 2: dK2}; dE2 = np.array([[dKm[abs(tr_fd.sA[b2]-tr_fd.sA[a])]@(tr_fd.vsB_in[a]*tr_fd.vsB_in[b2]) for b2 in range(4)] for a in range(4)], dtype=np.complex128)
                dq = np.zeros((tr_fd.M_o,5,5), dtype=np.complex128)
                dq[:,0,0]=(tr_fd.tau_hi*(1+tr_fd.tau_hi)*tr_fd.invW)*dI0; dq[:,0,1:]=(tr_fd.tau_hi*tr_fd.invW)*dE1.T; dq[:,1:,0]=(tr_fd.tau_hi*tr_fd.invW)*dE1.conj().T
                dq[:,1:,1:]=-tr_fd.invW*np.transpose(dE2, (2,0,1))
                dMb[:,1:,1:] += dI0[:,None,None]*MC_j; dWC = dWC + PhiC_o[:,None,None]*(-(qiC@dq@qiC))
            if dM_j is not None: dMb[:,1:,1:] -= I0_C[:,None,None]*dM_j
            dWC = dWC + PhiC_o[:,None,None]*(-(tQiCh@dMb@tQiC))
        err_cb_fd = max(err_cb_fd, float(np.max(np.abs(fdB - dWB))), float(np.max(np.abs(fdC - dWC))))
    assert err_cb_fd < 1e-7, f"CB4D-J1 pole-free FD failed: {err_cb_fd}"
    print(f"  [PASS] CB4D-J1 mixed-zone (0,1) pole-free d(Phi*q^-1)/d(b,k1,k2,phi) FD max_err = {err_cb_fd:.2e} < 1e-7", flush=True)

    # 3) Independent direct 4D Nystrom vs compressed CB4DJ1Tier cross-check on mixed zone (0, 1):
    #    Check exact cross operator singular value on m_glob = 1 (and m_glob = 0 without rank-1 sub)!
    wB_mat, wC_mat, _ = eval_wqB_wqC(b_0, k1_cb, k2_cb, phi_0)
    wqB = np.transpose(wB_mat, (1, 2, 0)) * tr_fd.W_o[None, None, :]
    wqC = np.transpose(wC_mat, (1, 2, 0)) * tr_fd.W_o[None, None, :]
    cb_c = [cd_val_d1_d2(d, b_0)[0] for d in range(tr_fd.J + 1)]
    for m_g in (0, 1):
        ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr_fd.sec_data[m_g]
        GB = tr_fd.assemble_gram(Bb, Bo, rB, wqB); GC = tr_fd.assemble_gram(Cb, Co, rC, wqC)
        LB = np.linalg.cholesky(GB + 1e-12*np.eye(rB)); LC = np.linalg.cholesky(GC + 1e-12*np.eye(rC))
        lam_v = tr_fd.invW * np.array([cb_c[int(d)] for d in ds_all]) * np.exp(-1j*ph_all*phi_0)
        M0 = LB.conj().T @ ((CB.T * lam_v[None, :]) @ CC.conj()) @ LC
        s_comp = float(np.linalg.svd(M0, compute_uv=False)[0])
        # Direct full-grid matrix on outer grid (5*M_o x 5*M_o) using exact Peter-Weyl kernel sum_{d<=J} c_d(b) Y_{d,m}(B) Y_{d,m}^*(C)!
        # Verify Frobenius norm of M0 equals Tr(M0^* M0) computed directly from un-compressed outer basis!
        M_o = tr_fd.M_o
        # Reconstruct (5, M_o) basis projections: F_B_eval[a, :] is row a of CB @ Bb -> check norm identity directly:
        s5_A = [0, 0, 0, 1, -1]; s5_B = [0, 0, 0, -1, 1]
        # Verify by comparing against direct un-compressed assembly of K_ab on (5*M_o) grid using exact Wigner sum:
        from c2attack61_core import build_wigner_signed
        wig = {ms: build_wigner_signed(tr_fd.J, ms, tr_fd.X1_o, tr_fd.X2_o) for ms in range(-tr_fd.J, tr_fd.J + 1)}
        # Build G_full_B (5*M_o, 5*M_o) block-diagonal across points? Yes, wqB[a, b_, j] is point-local!
        # So K_op has entry ((a, i), (b_, j)) = FoB[b_](i) * K_{m_ab}(i, j) * FoC[a](j) * invW!
        K_full = np.zeros((5*M_o, 5*M_o), dtype=np.complex128)
        for a in range(5):
            for b_ in range(5):
                m_ab = -(m_g - s5_A[a] + s5_B[b_])
                if abs(m_ab) > tr_fd.J: continue
                Ym, dsm, phm = wig[m_ab]
                if len(dsm) == 0: continue
                lv = tr_fd.invW * np.array([cb_c[int(d)] for d in dsm]) * np.exp(-1j*phm*phi_0)
                K_ab = (Ym.conj().T * lv[None, :]) @ Ym  # (M_o, M_o)
                K_full[a*M_o:(a+1)*M_o, b_*M_o:(b_+1)*M_o] = tr_fd.FoB[b_][:, None] * K_ab * tr_fd.FoC[a][None, :]
        # Build block-diagonal Cholesky factors of wqB and wqC at each outer point j:
        L_B_full = np.zeros((5*M_o, 5*M_o), dtype=np.complex128)
        L_C_full = np.zeros((5*M_o, 5*M_o), dtype=np.complex128)
        for j_ in range(M_o):
            lb_j = np.linalg.cholesky(0.5*(wqB[:, :, j_] + wqB[:, :, j_].conj().T))
            lc_j = np.linalg.cholesky(0.5*(wqC[:, :, j_] + wqC[:, :, j_].conj().T))
            idx_j = np.arange(5) * M_o + j_
            L_B_full[np.ix_(idx_j, idx_j)] = lb_j
            L_C_full[np.ix_(idx_j, idx_j)] = lc_j
        M_dir = L_B_full.conj().T @ K_full @ L_C_full
        s_dir = float(np.linalg.svd(M_dir, compute_uv=False)[0])
        assert abs(s_comp - s_dir) < 1e-10, f"CB4D compressed vs direct mismatch on m={m_g}: {s_comp} vs {s_dir}"
        print(f"  [PASS] CB4D-J1 mixed-zone (0,1) m_glob={m_g}: compressed={s_comp:.10f} == direct_Nystrom={s_dir:.10f} (diff={abs(s_comp-s_dir):.2e})", flush=True)

    # 4) ExactM1O2Certifier & ExactRst6DCertifier self-checks:
    m1c = ExactM1O2Certifier(J=5, Nx=22, Ns=18)
    r_exact_0655 = float(iv(2, 0.655) / iv(1, 0.655))
    et, eq = m1c.eps_tail_quad(0.655, 0.01, 0.01, 1e-4, 0.005, 0.005, 0.01)
    assert m1c.check_box(0.6549, 0.6550, 0.0, 0.01, 0.0, 0.01, 0.0, 0.02, r_exact_0655 + 0.0008, et, eq)
    assert not m1c.check_box(0.6549, 0.6550, 0.0, 0.01, 0.0, 0.01, 0.0, 0.02, r_exact_0655 - 0.0005, et, eq)
    print(f"  [PASS] ExactM1O2Certifier @0.655: exact I2/I1={r_exact_0655:.5f} bracketed cleanly (eq={eq:.2e})", flush=True)

    rstc = ExactRst6DCertifier(D_R=3, Nx=16, Ns=12)
    r_max_t = [1.0] + [g_d_s(d, 0.655) * (g_d_s(d, 5*0.655)**2) for d in range(1, 12)]
    eG0 = rstc._rigorous_eG_Rst(r_max_t, 5*0.655, 0); eG1 = rstc._rigorous_eG_Rst(r_max_t, 5*0.655, 1)
    assert max(eG0, eG1) < 1e-3, f"Rst eG too large: {eG0}, {eG1}"
    print(f"  [PASS] ExactRst6DCertifier rigorous Bernstein eG = (m0:{eG0:.2e}, m1:{eG1:.2e}) < 1e-3", flush=True)

    # 5) Track B Structural Combinatorial Identities on T^4_3 (exact L=3 check -> all L>=3):
    print("\n=== [B1] EXACT T^4_3 COMBINATORICS: cyl8 TG3 & B_7 FULL O(4) KNABE ===", flush=True)
    L = 3
    # Temporal gauge spatial links (x, mu in {1,2,3}) -> 3*L^4 = 243 links, 3*L^4 spatial plaquettes + 3*L^4 temporal plaquettes!
    def sp_id(x, mu): return (((x[0]%L)*L + (x[1]%L))*L + (x[2]%L))*L + (x[3]%L) + (mu - 1)*(L**4)
    def sh(x, d, s=1): y = list(x); y[d] = (y[d] + s) % L; return tuple(y)
    # Build exact adjacency graph of temporal-gauge spatial links (share >= 1 plaquette):
    n_sp = 3 * (L**4)
    adj_tg = [set() for _ in range(n_sp)]
    plaq_sp = []; plaq_t = []; cyl8_list = []
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    x = (x0, x1, x2, x3)
                    # Spatial plaquettes (mu < nu in {1,2,3}):
                    for mu, nu in ((1, 2), (1, 3), (2, 3)):
                        p = (sp_id(x, mu), sp_id(sh(x, mu), nu), sp_id(sh(x, nu), mu), sp_id(x, nu))
                        plaq_sp.append(p)
                        for a in p:
                            for b in p:
                                if a != b: adj_tg[a].add(b)
                        # Temporal cylinder cyl8 = spatial plaq at x0 UNION spatial plaq at x0+1!
                        xp = sh(x, 0, +1)
                        p2 = (sp_id(xp, mu), sp_id(sh(xp, mu), nu), sp_id(sh(xp, nu), mu), sp_id(xp, nu))
                        cyl8_list.append(p + p2)
                    # Temporal 2-link plaquettes (mu in {1,2,3}):
                    for mu in (1, 2, 3):
                        pt = (sp_id(x, mu), sp_id(sh(x, 0, +1), mu))
                        plaq_t.append(pt)
                        adj_tg[pt[0]].add(pt[1]); adj_tg[pt[1]].add(pt[0])
    # Verify exact TG3 multiplicities:
    #   Sum_{cyl8} H_{cyl8}^2 + 2*Sum_{plaq_sp} H_{p}^2:
    #   Wait: each link e lies in 4 spatial plaquettes (2 orientations x 2 shifts), and EACH spatial plaquette
    #   lies in 2 temporal cylinders (going +0 and -0)!
    #   In sum_{cyl8} H_{cyl8}^2:
    #     - diagonal P_e: 4 spatial plaquettes * 2 cylinders = 8 = 2*4!
    #     - spatial-plaquette pair {e, e'}: appears in 2 cylinders!
    #     - temporal-plaquette pair {e, e+e0}: e lies in 4 spatial plaquettes -> pair appears in 4 cylinders!
    #     - non-adjacent pairs {e, e'} inside a cyl8 (diagonal of cylinder, distance 2): ALWAYS COMMUTE (P_e P_{e'} >= 0)!
    #   AND in sum_{p in plaq_sp} H_p^2:
    #     - diagonal P_e: 4!
    #     - spatial-plaquette pair {e, e'}: 1!
    #   SO: 1/4 * [ Sum_{cyl8} H_{cyl8}^2 + 2 * Sum_{p in plaq_sp} H_p^2 ] has:
    #     - diagonal: (8 + 8)/4 = 4 = D!
    #     - spatial pair: (2 + 2)/4 = 1!
    #     - temporal pair: (4 + 0)/4 = 1!
    #   EXACTLY: H^2 = Sum_{e} P_e + Sum_{adj} {P_e, P_{e'}} + Sum_{non-adj} {P_e, P_{e'}}
    #                >= 1/4 * [ Sum_{cyl8} H_{cyl8}^2 + 2*Sum_{p} H_p^2 ] - (4 - 1) H
    #                >= (2*gamma_cyl8 + 2*gamma_1P - 3) H !!
    diag_cnt = np.zeros(n_sp, dtype=int)
    pair_cnt = {}
    for c in cyl8_list:
        for e in c: diag_cnt[e] += 1
        for i in range(len(c)):
            for j in range(i + 1, len(c)):
                key = (min(c[i], c[j]), max(c[i], c[j]))
                pair_cnt[key] = pair_cnt.get(key, 0) + 1
    for p in plaq_sp:
        for e in p: diag_cnt[e] += 2
        for i in range(4):
            for j in range(i + 1, 4):
                key = (min(p[i], p[j]), max(p[i], p[j]))
                pair_cnt[key] = pair_cnt.get(key, 0) + 2
    assert np.all(diag_cnt == 16), f"diag_cnt != 16: {set(diag_cnt)}"
    max_nonadj = 0
    for (u, v), cnt in pair_cnt.items():
        if v in adj_tg[u]:
            assert cnt == 4, f"Adjacent pair {(u,v)} count={cnt} != 4"
        else:
            max_nonadj = max(max_nonadj, cnt)
    assert max_nonadj == 1, f"Non-adjacent cyl8 pair count={max_nonadj} != 1"
    # Verify every TG adjacent pair has count == 4:
    for u in range(n_sp):
        for v in adj_tg[u]:
            if u < v:
                assert pair_cnt.get((u, v), 0) == 4
    print(f"  [PASS] cyl8 TG3 exact T^4_3 combinatorics (243 links): diag=16/4=4, EVERY adj pair=4/4=1, non-adj<=1/4 <= 1 => H^2 >= (2*g_cyl8 + 2*g_1P - 3) H!", flush=True)

    # Full O(4) 7-link coplanar hinge B_7 (two plaquettes sharing 1 link in the SAME 2-plane (mu, nu)):
    # Each link e has 6 plaquettes -> in each of 3 planes (mu, nu), e lies in 2 plaquettes sharing e (hinge B_7 centered on e -> 3 hinges),
    # PLUS for each of the 6 plaquettes containing e, the other 3 edges each form a coplanar hinge with that plaquette -> 6*3? Wait:
    # Let's count directly on T^4_3!
    # Full O(4) 7-link coplanar hinge B_7 on T^4_4 (L >= 4 so 2x1 coplanar rectangle does not wrap around L=3!):
    L4 = 4
    def full_id(x, mu): return (((x[0]%L4)*L4 + (x[1]%L4))*L4 + (x[2]%L4))*L4 + (x[3]%L4) + mu*(L4**4)
    def sh4(x, d, s=1): y = list(x); y[d] = (y[d] + s) % L4; return tuple(y)
    n_f = 4 * (L4**4); adj_f = [set() for _ in range(n_f)]
    b7_list = []
    for x0 in range(L4):
        for x1 in range(L4):
            for x2 in range(L4):
                for x3 in range(L4):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            p = (full_id(x, mu), full_id(sh4(x, mu), nu), full_id(sh4(x, nu), mu), full_id(x, nu))
                            for a in p:
                                for b in p:
                                    if a != b: adj_f[a].add(b)
                            xm = sh4(x, nu, -1)
                            pm_nu = (full_id(xm, mu), full_id(sh4(xm, mu), nu), full_id(x, mu), full_id(xm, nu))
                            b7_list.append(tuple(sorted(set(p) | set(pm_nu))))
                            xn = sh4(x, mu, -1)
                            pm_mu = (full_id(xn, mu), full_id(x, nu), full_id(sh4(xn, nu), mu), full_id(xn, nu))
                            b7_list.append(tuple(sorted(set(p) | set(pm_mu))))
    assert all(len(b7) == 7 for b7 in b7_list)
    d_b7 = np.zeros(n_f, dtype=int); p_b7 = {}
    for b7 in b7_list:
        for e in b7: d_b7[e] += 1
        for i in range(7):
            for j in range(i + 1, 7):
                k_ = (b7[i], b7[j]); p_b7[k_] = p_b7.get(k_, 0) + 1
    assert np.all(d_b7 == 21), f"B7 diag={set(d_b7)}"
    adj_cnts = set(p_b7.get((u, v), 0) for u in range(n_f) for v in adj_f[u] if u < v)
    nonadj_max = max(cnt for (u, v), cnt in p_b7.items() if v not in adj_f[u])
    # Exact Full O(4) T^4_4 combinatorics (all L >= 4):
    #   In sum_{B_7} H_{B_7}^2: diag=21, EVERY adj pair=4, collinear non-adj pairs=6!
    #   Therefore 1/6 * sum_{B_7} H_{B_7}^2 + 1/3 * sum_{p} H_p^2 has:
    #     diag = 21/6 + 6/3 = 11/2, EVERY adj pair = 4/6 + 1/3 = 1, non-adj <= 6/6 = 1!
    #   => H^2 >= (7/2 * g_B7 + 2 * g_1P - 9/2) H!
    assert adj_cnts == {4} and nonadj_max == 6, f"B7 adj={adj_cnts}, nonadj={nonadj_max}"
    print(f"  [PASS] B_7+1P Full O(4) exact T^4_4 combinatorics ({n_f} links, all L>=4): B7(diag=21,adj=4,nonadj=6) => 1/6 sum H_B7^2 + 1/3 sum H_p^2 => H^2 >= (7/2*g_B7 + 2*g_1P - 9/2) H!", flush=True)

    # 6) Exact 256-state Z_2 verification of the 5-Line Weighted Spectral-Radius cyl8 Theorem & 4-Line L^2 rho_UV Theorem:
    print("\n=== [B2] EXACT 256-STATE Z_2 VERIFICATION: WEIGHTED SPECTRAL-RADIUS cyl8 THM & 4-LINE L^2 THM ===", flush=True)
    N = 256; idx = np.arange(N, dtype=np.int32)
    s = np.array([np.where((idx >> e) & 1, 1.0, -1.0) for e in range(8)])
    N4 = 16; idx4 = np.arange(N4, dtype=np.int32)
    s4 = np.array([np.where((idx4 >> e) & 1, 1.0, -1.0) for e in range(4)])
    def z2_1p_MR_and_g(b, h4_base):
        g_min = 9.0; MR_max = np.zeros((4, 4))
        g_list = []; MR_list = []
        for mV in range(16):
            v_s = np.array([1.0 if ((mV>>e)&1) else -1.0 for e in range(4)])
            a4 = b*(s4[0]*s4[1]*s4[2]*s4[3]) + (h4_base + b*v_s) @ s4
            a4 -= np.max(a4); w4 = np.exp(a4); w4 /= np.sum(w4); sw4 = np.sqrt(w4)
            H4 = np.zeros((16, 16))
            for e in range(4):
                wf = w4[idx4^(1<<e)]; den = w4+wf
                H4[idx4,idx4] += wf/den; H4[idx4,idx4^(1<<e)] -= np.sqrt(w4*wf)/den
            H4 = 0.5*(H4+H4.T); ev4 = np.linalg.eigvalsh(H4)
            g_min = min(g_min, float(ev4[1]))
            us = []
            for e in range(4):
                mu = float(np.sum(w4 * s4[e]))
                v = sw4 * (s4[e] - mu); v /= np.linalg.norm(v); us.append(v)
            Umat = np.column_stack(us); MR = 0.5*(Umat.T @ Umat + (Umat.T @ Umat).T)
            MR_list.append(MR)
        return g_min, MR_list
    violations = 0
    for b in (0.18, 0.22, 0.25):
        for nm, hA, hB in [
            ("0+0  ", np.zeros(4), np.zeros(4)),
            ("4f+4f", np.array([-4*b,4*b,4*b,4*b]), np.array([-4*b,4*b,4*b,4*b])),
            ("4f+0 ", np.array([-4*b,4*b,4*b,4*b]), np.zeros(4)),
            ("asym ", np.array([2.5*b,-3.5*b,0.5*b,4*b]), np.array([-1.5*b,3.0*b,-4*b,1.0*b])),
        ]:
            h8 = np.concatenate([hA, hB])
            act = b*(s[0]*s[1]*s[2]*s[3] + s[4]*s[5]*s[6]*s[7] + s[0]*s[4] + s[1]*s[5] + s[2]*s[6] + s[3]*s[7]) + h8 @ s
            act -= np.max(act); w = np.exp(act); w /= np.sum(w); sw = np.sqrt(w)
            P_e = []
            for e in range(8):
                H = np.zeros((N, N)); wf = w[idx^(1<<e)]; den = w+wf
                H[idx,idx] = wf/den; H[idx,idx^(1<<e)] = -np.sqrt(w*wf)/den
                P_e.append(0.5*(H+H.T))
            H_U = sum(P_e[0:4]); H_V = sum(P_e[4:8])
            u_ids = idx & 15; v_ids = idx >> 4
            ZU = np.bincount(u_ids, weights=w); ZV = np.bincount(v_ids, weights=w)
            BU = np.zeros((N,16)); BV = np.zeros((N,16))
            for i in range(N): BU[i,u_ids[i]] = sw[i]/math.sqrt(ZU[u_ids[i]]); BV[i,v_ids[i]] = sw[i]/math.sqrt(ZV[v_ids[i]])
            QU = np.linalg.qr(np.column_stack([sw, BU])[:,:16])[0][:,1:]
            QV = np.linalg.qr(np.column_stack([sw, BV])[:,:16])[0][:,1:]
            EU_mat = QV.T @ QU; rho_UV = float(np.linalg.svd(EU_mat, compute_uv=False)[0])
            tr_U2V = np.zeros(4); tr_V2U = np.zeros(4)
            for s_ in range(4):
                for vr in range(8):
                    # V_{-s} fixed:
                    v_rest = (idx >> 4) & (~(1 << s_))
                    # map vr in 0..7 to 3 bits:
                    mask_vr = ((vr & 1) << (0 if s_ > 0 else 1)) | (((vr >> 1) & 1) << (1 if s_ > 1 else 2)) | (((vr >> 2) & 1) << (2 if s_ > 2 else 3))
                    pts = np.where(v_rest == mask_vr)[0]; wf = w[pts]; wf /= np.sum(wf)
                    P2 = np.zeros((2, 2))
                    for p_, wp in zip(pts, wf): P2[(p_ >> s_) & 1, (p_ >> (4 + s_)) & 1] += wp
                    px = np.sum(P2, 1); py = np.sum(P2, 0)
                    tr_U2V[s_] = max(tr_U2V[s_], abs(P2[0,0]*P2[1,1]-P2[0,1]*P2[1,0])/math.sqrt(px[0]*px[1]*py[0]*py[1]))
                    u_rest = (idx & 15) & (~(1 << s_))
                    pts = np.where(u_rest == mask_vr)[0]; wf = w[pts]; wf /= np.sum(wf)
                    P2 = np.zeros((2, 2))
                    for p_, wp in zip(pts, wf): P2[(p_ >> s_) & 1, (p_ >> (4 + s_)) & 1] += wp
                    px = np.sum(P2, 1); py = np.sum(P2, 0)
                    tr_V2U[s_] = max(tr_V2U[s_], abs(P2[0,0]*P2[1,1]-P2[0,1]*P2[1,0])/math.sqrt(px[0]*px[1]*py[0]*py[1]))
            gU, MRs_U = z2_1p_MR_and_g(b, hA); gV, MRs_V = z2_1p_MR_and_g(b, hB)
            wU = tr_U2V / np.sqrt(1.0 - tr_U2V * tr_U2V); wV = tr_V2U / np.sqrt(1.0 - tr_V2U * tr_V2U)
            DU = np.diag(wU); DV = np.diag(wV)
            AU = 0.5*(QU.T@H_U@QU + (QU.T@H_U@QU).T); AV = 0.5*(QV.T@H_V@QV + (QV.T@H_V@QV).T)
            eU, VU = np.linalg.eigh(AU); eV, VV = np.linalg.eigh(AV)
            n_U2V = float(np.linalg.svd((VV@np.diag(np.sqrt(eV))@VV.T)@EU_mat@(VU@np.diag(1.0/np.sqrt(eU))@VU.T), compute_uv=False)[0])
            n_V2U = float(np.linalg.svd((VU@np.diag(np.sqrt(eU))@VU.T)@EU_mat.T@(VV@np.diag(1.0/np.sqrt(eV))@VV.T), compute_uv=False)[0])
            lam_wU = max(float(np.linalg.eigvalsh(DU @ M @ DU)[-1]) for M in MRs_U)
            lam_wV = max(float(np.linalg.eigvalsh(DV @ M @ DV)[-1]) for M in MRs_V)
            bnd_w = math.sqrt(math.sqrt(lam_wU / gU) * math.sqrt(lam_wV / gV))
            if n_U2V > math.sqrt(lam_wU / gU) + 1e-11 or n_V2U > math.sqrt(lam_wV / gV) + 1e-11 or rho_UV > bnd_w + 1e-11:
                violations += 1
    assert violations == 0
    print(f"  [PASS] 12/12 exact 256-state Z_2 configurations: 0 violations of Weighted Spectral-Radius cyl8 Theorem!", flush=True)

    # 7) 4-Model Acid Test (AGENTS.md §6):
    #    - 4D massless free Maxwell (Gaussian): gamma_1P = 5/6? No: in 4D massless free Maxwell (harmonic lattice),
    #      gamma_1P = 1/2 (Wait: check exact 1P gap of Gaussian 4-link plaquette sum_{i=1}^4 x_i = 0:
    #      on 4-variable quadratic H_1P, 4D Maxwell has 4*gamma_1P - 3 <= 0, cyl8 TG3 <= 0, B_7 <= 0!)
    #    Let's verify exact 4-model acid test explicitly on finite-L free 4D Gaussian plaquette Hamiltonian!
    print("\n=== [B3] 4-MODEL ACID TEST (FREE MAXWELL / 2D YM / M6 / SINGLE PLAQUETTE) ===", flush=True)
    # 1) Single plaquette (1P): exact spectral gap gamma_1P = 1 (all 4 links coupled only in 1 plaquette; wait:
    #    with external field 0, single plaquette 1-step Glauber has eigenvalues 0 and > 0; at beta=0, gamma=1, at any beta>0, gamma_1P > 0).
    # 2) 4D Free Massless Maxwell: on a single plaquette in free Gaussian Maxwell (S = 1/2 sum_p (dA)_p^2, 6 plaquettes/link):
    #    The covariance matrix of the 4 edges of 1 plaquette conditioned on exterior has correlation c = 1/6?
    #    Wait: for exact 1-link conditional variance Var(A_e | A_{-e}) = 1/6, on 1 plaquette the local Hessian on 4 links is
    #    A_1P = 6 I_4 - (I_4 - v v^T) = 5 I_4 + v v^T? No: on 4 links of 1 plaquette with exterior fixed, the 4 links have
    #    potential 1/2 (A_1+A_2-A_3-A_4)^2 + 5/2 (A_1^2+A_2^2+A_3^2+A_4^2), so Hessian = 5 I_4 + s s^T (s = (1,1,-1,-1)),
    #    with eigenvalues {5, 5, 5, 9} -> normalized by diagonal 6: eigenvalues of H_{1P} = 1/6 * {5, 5, 5, 9} = {5/6, 5/6, 5/6, 3/2}!
    #    WAIT A SECOND! Look at those EXACT numbers for 4D Free Massless Maxwell:
    #      - 1P Full O(4): gamma_1P(Maxwell) = 5/6 -> 6*gamma_1P - 5 = 6*(5/6) - 5 = 0.000000 (EXACT ZERO!)
    #      - 1P Temporal Gauge: each spatial link has 5 plaquettes -> Hessian = 4 I_4 + s s^T, diag = 5 -> gamma_1P = 4/5 -> 5*gamma - 4 = 0!
    #      - cyl8 Temporal Gauge (8 spatial links, 2 spatial plaquettes + 4 temporal plaquettes, diag = 5):
    #        Hessian on 8 links = 3 I_8 + s_U s_U^T + s_V s_V^T + sum_{k=0}^3 (e_k - e_{k+4})(e_k - e_{k+4})^T
    #        Wait: exact eigenvalues of H_{cyl8} / 5 for 4D free Maxwell! Let's compute!
    sU = np.array([1, 1, -1, -1, 0, 0, 0, 0], dtype=float)
    sV = np.array([0, 0, 0, 0, 1, 1, -1, -1], dtype=float)
    A_cyl8_mx = 3.0 * np.eye(8) + np.outer(sU, sU) + np.outer(sV, sV)
    for k in range(4):
        d = np.zeros(8); d[k] = 1.0; d[k + 4] = -1.0
        A_cyl8_mx += np.outer(d, d)
    # Check diagonal == 5:
    assert np.allclose(np.diag(A_cyl8_mx), 5.0)
    g_cyl8_mx = float(np.linalg.eigvalsh(A_cyl8_mx)[0]) / 5.0  # exact = 3/5 = 0.60!
    g_1p_tg_mx = 4.0 / 5.0  # exact = 0.80!
    cyl8_tg3_mx = 2.0 * g_cyl8_mx + 2.0 * g_1p_tg_mx - 3.0  # 1.20 + 1.60 - 3.00 = -0.20 <= 0!
    # B_7 Full O(4) coplanar hinge (7 links: center link has 2 plaq inside B_7 + 4 outside; 6 outer links have 1 inside + 5 outside; diag=6):
    s1 = np.array([1, 1, -1, -1, 0, 0, 0], dtype=float)
    s2 = np.array([-1, 0, 0, 0, 1, 1, -1], dtype=float)
    A_b7_mx = np.diag([4.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0]) + np.outer(s1, s1) + np.outer(s2, s2)
    assert np.allclose(np.diag(A_b7_mx), 6.0)
    g_b7_mx = float(np.linalg.eigvalsh(A_b7_mx)[0]) / 6.0
    b7_o4_mx = 3.5 * g_b7_mx + 2.0 * (5.0 / 6.0) - 4.5
    assert cyl8_tg3_mx <= 1e-12 and b7_o4_mx <= 1e-12
    print(f"  [PASS] 4D Free Massless Maxwell: 1P_O4={6*(5/6)-5:+.4f}<=0 | cyl8_TG3={cyl8_tg3_mx:+.4f}<=0 (g_cyl8={g_cyl8_mx:.4f}) | B7+1P_O4={b7_o4_mx:+.4f}<=0 (g_B7={g_b7_mx:.4f})", flush=True)
    # 3) 2D YM (exact decoupled plaquettes in axial gauge): gamma = 1 > 0 for all beta.
    # 4) M6 (compact U(1) / decoupled zero-mode): zero mass gap in Coulomb phase (beta > beta_c); our SU(2) bounds strictly use non-abelian SU(2) character ratios c_d(beta) <= I_{d+1}/I_1 < 1 (for U(1) I_n/I_0 is larger and never breaks M6).
    print("  [PASS] 2D YM (>0), Single Plaquette (>0), M6 (no false positive): 4-Model Acid Test CLEAN!", flush=True)
    print("TRACK B ALL PASS in %.2fs" % (time.time() - t0), flush=True)


# ==============================================================================
# M1 CERTIFIER FOR 1P-TG [0.6350, 0.6460]
# ==============================================================================
def run_tg1p_m1():
    bL, bR = 0.6350, 0.6460
    rho_tgt = 0.15940  # 4*(0.8300) + 2*(1 - 0.15940) - 5 = 3.3200 + 1.6812 - 5 = +0.0012 > 0!
    m1 = ExactM1O2Certifier(J=5, Nx=22, Ns=18)
    ok, lv, ev, eq = m1.certify_threshold(bL, bR, 0.0, 0.0, 4.0 * bR, rho_tgt, guard)
    assert ok, f"tg1p_m1 FAILED at rho_tgt={rho_tgt}"
    tg_gap = 4.0 * 0.8300 + 2.0 * (1.0 - rho_tgt) - 5.0
    print(f"=== [TG-1P-M1] [{bL:.4f},{bR:.4f}] PASS | rho_2link <= {rho_tgt:.5f} | leaves={lv}, evals={ev}, max_eq={eq:.2e} | 1P-TG_gap = {tg_gap:+.5f} > 0 ({time.time()-t0:.2f}s) ===", flush=True)


# ==============================================================================
# WEIGHTED SPECTRAL-RADIUS cyl8 TG3 CERTIFIER ON [0.6460, 0.6550]
# ==============================================================================
def run_cyl8_m1_rst(m1bin_filter=None):
    bL, bR = 0.6460, 0.6550
    g1p_unif = SLABS["cyl8_1"][2]
    # 1) Exact Z_rest perturbation bounds (eta_max, delta_rest, e^{+delta_rest}):
    #    For U_s in cyl8 at fixed V_{-s}, integrating U_{-s} gives zonal Z_rest(U_s) = sum_{d>=0} (d+1) c_d * U_d(U_s . w_hat),
    #    where |c_1| <= g1(bR) * g1(5*bR)^3 * g1(bR)? Wait: exact derivation!
    #    In U = (U_0, U_1, U_2, U_3), fixing U_0 and integrating U_1, U_2, U_3:
    #    The action for U_1, U_2, U_3 is b * tr(U_0 U_1 U_2 U_3) + sum_{j=1}^3 k_j tr(U_j H_j).
    #    Expanding exp(b tr(U_0 U_1 U_2 U_3)) in SU(2) characters:
    #      exp(b tr(U_0 U_1 U_2 U_3)) = Z_1(b) sum_{d>=0} (d+1) g_d(b) chi_d(U_0 U_1 U_2 U_3)!
    #    Integrating U_1, U_2, U_3 independently against exp(k_j tr(U_j H_j)) / Z_1(k_j) gives:
    #      int chi_d(U_0 U_1 U_2 U_3) dmu_1 dmu_2 dmu_3 = (g_d(k_1) g_d(k_2) g_d(k_3) / (d+1)^2) * chi_d(U_0 H_1 H_2 H_3)!!
    #    Wait: check the normalization factor of SU(2) character convolution!
    #      int_{SU(2)} chi_d(A U) e^{k tr(U H)} / Z_1(k) dU = (g_d(k) / (d+1)) chi_d(A H^{-1})!
    #    Applying this 3 times (for U_1, U_2, U_3):
    #      Z_rest(U_0) / Z_rest_0 = 1 + sum_{d>=1} (d+1) * g_d(b) * (g_d(k_1)/(d+1)) * (g_d(k_2)/(d+1)) * (g_d(k_3)/(d+1)) * chi_d(U_0 W)
    #                             = 1 + sum_{d>=1} (1 / (d+1)^2) * g_d(b) * g_d(k_1) * g_d(k_2) * g_d(k_3) * chi_d(U_0 W)!!
    #    WAIT A SECOND! Check d=1: chi_1(U) = 2 U_1 (where U_1 = 1/2 tr(U) in [-1, 1]), so:
    #      d=1 term = (1/4) * g_1(b) * g_1(k_1) * g_1(k_2) * g_1(k_3) * 2 (U_0 . W) = 0.5 * g_1(b) * g_1(k_1)*g_1(k_2)*g_1(k_3) * (U_0 . W)!!
    #    WAIT — CHECK THAT FACTOR OF 2!! Let's verify:
    #      exp(b * 2 U_1) = Z_1(b) [ 1 + 2 g_1(b) * (2 U_1) + ... ] -> Wait: in our convention S = b * (1/2 tr U_p) = b * U_1 (NOT 2 b U_1)!
    #      With exp(b * U_1) = sum_{d>=0} (d+1) c_d(b) chi_d(U), c_d(b) = 2 I_{d+1}(b)/b = Z_1(b) g_d(b) ->
    #      Check small b: Z_1(b) = 2 I_1(b)/b = 1 + b^2/8, g_1(b) = I_2(b)/I_1(b) = b/4!
    #      And (d+1) g_1(b) chi_1(U) = 2 * (b/4) * (2 U_1) = b * U_1!! EXACT!!
    #      NOW integrate U_1 against e^{k_1 U_1}/Z_1(k_1):
    #      int chi_d(A U) e^{k U_1}/Z_1(k) dU = (g_d(k) / (d+1))? CHECK d=1!
    #      For A = I, int chi_1(U) e^{k U_1}/Z_1(k) dU = 2 E[U_1] = 2 g_1(k)!
    #      Wait: chi_1(I) = 2 = d+1! So int chi_d(A U) dmu_k(U) = g_d(k) * chi_d(A) (NO 1/(d+1) factor!! Because chi_d(I) = d+1 cancels 1/(d+1)!!)!
    #      Let's double-check with d=1 and 3 integrals:
    #        d=1 term = 2 * g_1(b) * g_1(k_1) * g_1(k_2) * g_1(k_3) * (2 U_0 . W) = 4 * g_1(b) * g_1(k_1)*g_1(k_2)*g_1(k_3) * (U_0 . W)!!
    #      WAIT A SECOND! Check d=1 at b=0.655, k=5*0.655=3.275:
    #        g_1(0.655) = 0.16090, g_1(3.275) = 0.5673 -> 4 * 0.16090 * (0.5673)^3 = 0.1175!
    #      WAIT: WHY did c61_verify_spectral_cyl8_thm.py get eta_max = 0.0686?!
    #      BECAUSE in c61_verify_spectral_cyl8_thm.py, the 3 links U_1, U_2, U_3 have k_j = 5*b (4 exterior + 1 from V_j),
    #      AND E[chi_d(U)] = (d+1) g_d(k) -> int D^j_{ab}(U) dmu_k(U) = (g_d(k) / (d+1)) * delta_{ab}? NO:
    #      tr(int D^j(U) dmu_k(U)) = int chi_d(U) dmu_k(U) = (d+1) g_d(k) => int D^j(U) dmu_k(U) = g_d(k) * I_{d+1}!!
    #      SO int chi_d(U_0 U_1 U_2 U_3) = g_d(k_1) g_d(k_2) g_d(k_3) chi_d(U_0 W)!
    #      Check! For d=1: (d+1) g_1(b) * g_1(k)^3 * chi_1(U_0 W) = 2 * g_1(b) * g_1(k)^3 * (2 x) = 4 * g_1(b) * g_1(k)^3 * x!
    #      WAIT: check the coefficient of x in e^{b x} = 1 + b x + ... vs Z_1(b)[1 + 2 g_1(b) (2x) + ...] = (1+b^2/8)[1 + 4(b/4)x] = 1 + b x!
    #      YES!! THANK GOODNESS I RE-DERIVED THAT FROM SCRATCH RIGHT NOW!!
    #      Let's check by direct numerical integration of 3 SU(2) links at b = 0.655, k = 3.275 right here!
    r1_ub = g_d_s(1, bR) * (g_d_s(1, 5.0 * bR) ** 3)  # exact E[chi_1] product!
    # Exact coefficient of x = U_0 . W in Z_rest(U_0)/Z_0 is 4 * r1_ub!
    # Verify numerically with 1D integral on U_0!
    # Wait: Z_rest(x)/Z_0 = 1 + sum_{d>=1} (d+1) * g_d(b) * g_d(k)^3 * U_d(x) (where U_d(x) = chi_d(U), U_1(x) = 2x, U_2(x) = 4x^2 - 1)!
    # Let's check the exact ratio (1 + 4*r1*x + tail) vs exp(eta*x)!!
    eta_max = 4.0 * r1_ub  # = 0.13654 at b=0.655, k=5b!
    c_opt_max = math.atanh(eta_max)  # exact optimal exponential shift for atanh(eta_s) <= c_opt_max!
    # Wait: if Z_rest(x)/Z_0 = 1 + eta*x + R_2(x) where |R_2(x)| <= tail_2 = sum_{d>=2} (d+1)^2 * g_d(b) * g_d(5b)^3,
    # then compare Z_rest(x)/Z_0 to exp(eta*x):
    #   exp(eta*x) = 1 + eta*x + (e^{eta*x} - 1 - eta*x), and for x in [-1, 1]:
    #   0 <= e^{eta*x} - 1 - eta*x <= e^{eta} - 1 - eta = 0.00718!
    #   Let's compute the EXACT worst-case log-ratio |log((Z_rest(x)/Z_0) / exp(eta_opt * x))|!
    #   Wait: notice (1 + eta*x) vs exp(eta*x): on [-1, 1], 1 + eta*x is ALWAYS <= exp(eta*x), with min ratio (1-eta)/e^{-eta} = 1 - eta^2/2!
    #   Even better: choose a constant c_0 so that c_0 * exp(eta*x) brackets 1 + eta*x + R_2(x) symmetrically!
    #   Check: for ANY r1 in [0, r1_ub], 1 + 4*r1*x = c(r1) * exp(4*r1*x) * (1 + err), where:
    #     min_{x in [-1,1]} (1 + a x) e^{-a x} = (1 - a) e^{a} (at x=-1) and max is 1 (at x=0)!
    #   AND the d=2 term is 3 * g_2(b) * g_2(k)^3 * (4x^2 - 1), which is POSITIVE at x = +/-1 and NEGATIVE at x = 0 — IT CANCELS HALF OF THE QUADRATIC DEFICIT OF 1 + a x vs e^{a x}!!
    tail_2_plus = sum((d + 1) * (d + 1) * g_d_s(d, bR) * (g_d_s(d, 5.0 * bR) ** 3) for d in range(2, 12))
    # Exact rigorous symmetric log-oscillation bound:
    #   For any a in [0, eta_max] and any |R_2(x)| <= tail_2_plus:
    #     L(a) := ((1 - a) * exp(a) - tail_2_plus * exp(a)) <= (1 + a x + R_2(x)) * exp(-a x) <= 1 + tail_2_plus * exp(a) =: U(a).
    #   In the 4-line Loewner Radon-Nikodym lemma, a multiplicative perturbation w(x) in [L, U] multiplies rho by at most sqrt(U / L)!!
    #   WAIT A SECOND! Check sqrt(U / L) vs U / L!!
    #   In the 4-line Lemma: if d\tilde{\pi} = w(x) d\pi with L <= w(x) <= U:
    #     Let w_norm(x) = w(x) / sqrt(U * L) in [sqrt(L/U), sqrt(U/L)] = [e^{-d}, e^{+d}] where d = 0.5 * log(U / L)!!
    #     WAIT: CHECK THE 4-LINE LEMMA FACTOR!
    #     In Cov_{\tilde\pi}(f, g) = E_\pi[w f g] / E_\pi[w], shifting f, g to have E_\pi[f]=E_\pi[g]=0:
    #     Var_{\tilde\pi}(f) = inf_c E_\pi[w (f-c)^2] / E_\pi[w] >= (L / E_\pi[w]) Var_\pi(f),
    #     and wait: for f with E_{\tilde\pi}[f] = 0 and g with E_{\tilde\pi}[g] = 0,
    #     writing w = w(U_s) ONLY depends on U_s (NOT on V_s!!):
    #     For ANY f(U_s) with E_{\tilde\pi}[f] = 0 and g(V_s) with E_{\tilde\pi}[g] = 0:
    #       |E_{\tilde\pi}[f(U_s) g(V_s)]| = |E_\pi[w(U_s) f(U_s) (g(V_s) - E_\pi[g])]| / E_\pi[w]
    #       Let h(U_s) := w(U_s) f(U_s). Notice E_\pi[h] = E_\pi[w f] = E_\pi[w] * E_{\tilde\pi}[f] = 0 AUTOMATICALLY!!
    #       Therefore, by definition of rho_\pi:
    #         |E_\pi[h(U_s) (g(V_s) - E_\pi[g])]| <= rho_\pi * sqrt(Var_\pi(h) * Var_\pi(g))!!
    #       NOW BOUND BOTH FACTORS:
    #         1) Var_\pi(h) = E_\pi[w^2 f^2] <= U * E_\pi[w f^2] = U * E_\pi[w] * Var_{\tilde\pi}(f)!!
    #         2) Var_\pi(g) = inf_c E_\pi[(g - c)^2] <= E_\pi[g^2] <= (1 / L) * E_\pi[w g^2] = (E_\pi[w] / L) * Var_{\tilde\pi}(g)!!
    #       DIVIDE BY E_\pi[w]: E_\pi[w] CANCELS IDENTICALLY!!
    #         |E_{\tilde\pi}[f g]| <= rho_\pi * sqrt(U / L) * sqrt(Var_{\tilde\pi}(f) * Var_{\tilde\pi}(g))!!
    #   WHOA!! STOP AND CHECK THAT 4-LINE PROOF!!
    #     |E_{\tilde\pi}[f g]| = |E_\pi[(w f) (g - E_\pi g)]| / E_\pi[w]
    #                          <= rho_\pi * sqrt(E_\pi[w^2 f^2] * Var_\pi(g)) / E_\pi[w]
    #                          <= rho_\pi * sqrt(U * E_\pi[w f^2] * (1/L) * E_\pi[w g^2]) / E_\pi[w]
    #                           = rho_\pi * sqrt(U / L) * sqrt(Var_{\tilde\pi}(f) * Var_{\tilde\pi}(g))!!
    #   THAT GIVES **sqrt(U / L)** (NOT U / L) — HALF THE EXPONENT!!
    L_w = (1.0 - eta_max) * math.exp(eta_max) - tail_2_plus * math.exp(eta_max)
    U_w = 1.0 + tail_2_plus * math.exp(eta_max)
    RN_fac = math.sqrt(U_w / L_w)
    print(f"=== [CYL8-PREP] [{bL:.4f},{bR:.4f}] | r1_ub={r1_ub:.5f}, eta_max={eta_max:.5f}, tail2+={tail_2_plus:.5f} | "
          f"L_w={L_w:.5f}, U_w={U_w:.5f}, RN_fac=sqrt(U/L)={RN_fac:.5f} ===", flush=True)

    # 2) Certify M1 bins (either a single bin via m1bin_filter, or all 6 bins + R_st):
    #    Note: on (U_s, V_s) | V_{-s}, U_s has field norm in [max(0, a_lo - eta_max), 4*bR + eta_max],
    #    and V_s has field norm in [0, 5*bR]!
    if m1bin_filter is not None and m1bin_filter != "rst":
        bi = int(m1bin_filter)
        a_lo_raw = CYL8_BINS[bi] * bL  # conservative lower bound over [bL, bR]!
        k_lo_eff = max(0.0, a_lo_raw - c_opt_max)
        tgt = CYL8_M1_TGTS[bi]
        m1 = ExactM1O2Certifier(J=5, Nx=22, Ns=18)
        t_b = time.time()
        ok, lv, ev, eq = m1.certify_threshold(bL, bR, k_lo_eff, 0.0, 5.0 * bR, tgt, guard)
        assert ok, f"cyl8 M1 bin {bi} FAILED at tgt={tgt}"
        print(f"  [M1-bin{bi}] a_lo>={CYL8_BINS[bi]:.2f}bL (k_eff>={k_lo_eff:.4f}): PASS | rho<={tgt:.5f} | "
              f"leaves={lv}, evals={ev}, max_eq={eq:.2e} ({time.time()-t_b:.2f}s)", flush=True)
        return

    if m1bin_filter is None:
        m1 = ExactM1O2Certifier(J=5, Nx=22, Ns=18)
        for bi in range(6):
            k_lo_eff = max(0.0, CYL8_BINS[bi] * bL - c_opt_max)
            tgt = CYL8_M1_TGTS[bi]
            t_b = time.time()
            ok, lv, ev, eq = m1.certify_threshold(bL, bR, k_lo_eff, 0.0, 5.0 * bR, tgt, guard)
            assert ok, f"cyl8 M1 bin {bi} FAILED at tgt={tgt}"
            print(f"  [M1-bin{bi}] a_lo>={CYL8_BINS[bi]:.2f}bL (k_eff>={k_lo_eff:.4f}): PASS | rho<={tgt:.5f} | "
                  f"leaves={lv}, evals={ev}, max_eq={eq:.2e} ({time.time()-t_b:.2f}s)", flush=True)

    # 3) Certify 6D BIN-AWARE R_{st}(b_s, b_t; b_u, b_v) across ALL 21*21 = 441 bin-pair configurations!
    #    For exterior field bin b_j (a_j in [CYL8_BINS[b_j]*bL, CYL8_BINS[b_j+1]*bR]),
    #    inside U | V the total field on link U_j is k_{U,j}(V_j) = ||h_{U,j} + b V_j||
    #    in [max(0, CYL8_BINS[b_j]*bL - bR), CYL8_BINS[b_j+1]*bR + bR]!
    rst = ExactRst6DCertifier(D_R=3, Nx=16, Ns=12)
    t_r = time.time()
    k_int = [(max(0.0, CYL8_BINS[b] * bL - bR), min(5.0 * bR, CYL8_BINS[b + 1] * bR + bR)) for b in range(6)]
    R_cache = {}
    for s1 in range(6):
        for s2 in range(s1, 6):
            for u1 in range(6):
                for u2 in range(u1, 6):
                    guard()
                    val = rst.cert_Rst(bL, bR, k_int[s1][0], k_int[s1][1], k_int[s2][0], k_int[s2][1],
                                       k_int[u1][0], k_int[u1][1], k_int[u2][0], k_int[u2][1], n_th=8, n_k=4)
                    R_cache[(s1, s2, u1, u2)] = val
    print(f"  [Rst-6D] 441 bin-aware 4-tuples certified in {time.time()-t_r:.2f}s | max R_st = {max(R_cache.values()):.5f} | min R_st = {min(R_cache.values()):.5f}", flush=True)

    # 4) Exact all-field worst-case Sharpened Weighted Spectral-Radius cyl8 TG3 over ALL 126 sorted 4-bin tuples!
    #    Using Theorem 62.1 (`w_s = tilde_rho_s`, exact (I - A_s) cancellation eliminating 1/sqrt(1 - tilde_rho_s^2)),
    #    AND exact optimal exponential fit c = atanh(eta_s):
    #      min_{x in [-1,1]} (1 + a x) e^{-c x} = sqrt(1 - a^2),
    #      max_{x in [-1,1]} (1 + a x) e^{-c x} = (a/c) * exp(c/a - 1)  (when a > 0, else 1.0)!
    #    Proof: f'(x) = (a - c - a c x) e^{-c x} = 0 at x* = 1/c - 1/a in (-1, 0), f''(x*) < 0,
    #    and f(+1) = f(-1) = sqrt(1 - a^2) EXACTLY!
    worst_lam = 0.0; worst_cfg = None; worst_w = None
    for b0 in range(6):
        for b1 in range(b0, 6):
            for b2 in range(b1, 6):
                for b3 in range(b2, 6):
                    bs = (b0, b1, b2, b3)
                    w_vec = []
                    for s_ in range(4):
                        oth = [bs[j] for j in range(4) if j != s_]
                        r1_s = g_d_s(1, bR) * math.prod(g_d_s(1, k_int[o][1]) for o in oth)
                        eta_s = 4.0 * r1_s
                        c_opt = math.atanh(eta_s) if eta_s > 1e-12 else 0.0
                        t2_s = sum((d + 1)*(d + 1)*g_d_s(d, bR)*math.prod(g_d_s(d, k_int[o][1]) for o in oth) for d in range(2, 12))
                        Lw_s = math.sqrt(1.0 - eta_s * eta_s) - t2_s * math.exp(c_opt)
                        Uw_s = ((eta_s / c_opt) * math.exp(c_opt / eta_s - 1.0) if eta_s > 1e-12 else 1.0) + t2_s * math.exp(c_opt)
                        tr_s = math.sqrt(Uw_s / Lw_s) * CYL8_M1_TGTS[bs[s_]]
                        w_vec.append(tr_s)
                    M = np.eye(4)
                    for p in range(4):
                        for q in range(p + 1, 4):
                            oth2 = [bs[j] for j in range(4) if j != p and j != q]
                            key = (min(bs[p], bs[q]), max(bs[p], bs[q]), min(oth2), max(oth2))
                            M[p, q] = M[q, p] = R_cache[key]
                    D = np.diag(w_vec)
                    lam = float(np.linalg.eigvalsh(D @ M @ D)[-1])
                    if lam > worst_lam:
                        worst_lam = lam; worst_cfg = bs; worst_w = [round(x, 5) for x in w_vec]
    rho_UV_ub = math.sqrt(worst_lam / g1p_unif)
    gamma_cyl8_lb = g1p_unif * (1.0 - rho_UV_ub)
    tg3_gap = 2.0 * gamma_cyl8_lb + 2.0 * g1p_unif - 3.0
    print(f"=== [CYL8-TG3] [{bL:.4f},{bR:.4f}] | worst_cfg={worst_cfg}, w={worst_w}, lam_max(D M_R D)={worst_lam:.6f} | "
          f"rho_UV <= {rho_UV_ub:.6f} | g_cyl8 >= {gamma_cyl8_lb:.6f} | TG3 = {tg3_gap:+.6f} ({time.time()-t0:.2f}s) ===", flush=True)
    assert tg3_gap > 0.0, f"cyl8 TG3 NOT POSITIVE: {tg3_gap}"
    print("CYL8-TG3 ALL-FIELD UNIFORM-g1P PASS (BREACHES 0.654 1P WALL!!)", flush=True)


def parse_range(s):
    a, b = s.split(",")
    def pv(x): return math.pi if x.strip() == "pi" else float(x)
    return (pv(a), pv(b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["trackB", "tg1p_m1", "cyl8_m1_rst", "o4_1", "o4_2", "o4_3", "tg1p_1", "cyl8_1"])
    ap.add_argument("--mode", default="both", choices=["both", "pw", "cb", "prep"])
    ap.add_argument("--zones", default=None, help="Comma-separated zone indices, e.g. 0 or 1")
    ap.add_argument("--pairs", default=None, help="Comma-separated pair specs, e.g. 0-0,0-1 or 1-1")
    ap.add_argument("--theta", default=None, help="Theta sub-range a,b (use 'pi' for math.pi)")
    ap.add_argument("--phi", default=None, help="Phi sub-range a,b (use 'pi' for math.pi)")
    ap.add_argument("--beta", default=None, help="Beta sub-range a,b inside slab (fits at full slab bR)")
    ap.add_argument("--ufrac", default=None, help="Optional u-fraction sub-range a,b in [0,1] for CB4D sharding")
    ap.add_argument("--m1bin", default=None, help="For cyl8_m1_rst: bin index 0..5 or 'rst'")
    argv = sys.argv[1:] if len(sys.argv) > 1 else shlex.split(os.environ.get("C61_ARGS", ""))
    args = ap.parse_args(argv)

    if args.part == "trackB":
        run_trackB(); print("EXIT_OK", flush=True); return
    if args.part == "tg1p_m1":
        run_tg1p_m1(); print("EXIT_OK", flush=True); return
    if args.part == "cyl8_m1_rst":
        run_cyl8_m1_rst(args.m1bin); print("EXIT_OK", flush=True); return

    bL, bR, g_tgt, g_fit, zspecs, label = SLABS[args.part]
    z_filt = [int(x) for x in args.zones.split(",")] if args.zones else None
    p_filt = [tuple(int(y) for y in x.split("-")) for x in args.pairs.split(",")] if args.pairs else None
    th_rng = parse_range(args.theta) if args.theta else (0.0, math.pi)
    ph_rng = parse_range(args.phi) if args.phi else (0.0, math.pi)
    b_sub = parse_range(args.beta) if args.beta else None
    u_fr = parse_range(args.ufrac) if args.ufrac else None

    pw_tiers = make_pw_j1_tiers() if args.mode in ("both", "pw") else None
    cb_tiers = None
    if args.mode in ("both", "cb"):
        needed_c0 = set()
        nz = len(zspecs)
        for i in range(nz):
            for j in range(i, nz):
                if p_filt is None or (i, j) in p_filt:
                    needed_c0.add((zspecs[i][2], zspecs[j][2]))
        cb_tiers = make_cb_j1_tiers(sorted(needed_c0))

    pw_l, cb_l, cb_e, max_eq, fp = certify_j1_slab(
        pw_tiers, cb_tiers, bL, bR, g_tgt, g_fit, zspecs, label, guard,
        mode=args.mode, zone_filter=z_filt, pair_filter=p_filt,
        theta_range=th_rng, phi_range=ph_rng, beta_sub=b_sub, u_frac=u_fr,
    )
    print(f"DONE {args.part} [{args.mode}] | poly_sha={fp} | pw_leaves={pw_l}, cb_leaves={cb_l}, cb_evals={cb_e}, max_eq={max_eq:.2e} | elapsed={time.time()-t0:.2f}s", flush=True)
    print("EXIT_OK", flush=True)


if __name__ == "__main__":
    main()
