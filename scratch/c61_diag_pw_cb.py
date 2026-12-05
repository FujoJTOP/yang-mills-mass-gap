import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, inv_k_eq, inv_k_hi, R_eval, Z1_arr, psi_arr, g1_s
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, eval_M_2d_d0123,
    ExactPW4DJ1LinKap, ExactCB4DJ1LinKap, PrecomputedArcBounds,
    make_pw_j1_tiers, make_cb_j1_tiers, certify_cb4dj1_zone_side, g1_signed,
)
from c2attack61_verify import SLABS

t0 = time.time()
peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)
def guard():
    if time.time() - t0 > 120.0: raise SystemExit(3)

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58
zones = []
for fL, fR, c0v, ex_sh in zspecs:
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=ex_sh)
    kL, kR = fL * kap_max, fR * kap_max
    bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
    zones.append((kL, kR, c0v, psL, psR, d_ps, bnds))

# --- DIAG 1: PW4D eta_eff term-by-term breakdown on z0, z1, z2 ---
print("\n=== [DIAG 1] PW4D eta_eff BREAKDOWN ===", flush=True)
pw = ExactPW4DJ1LinKap(J=5, Nx=20, Ns=16)
mu = 2.0 - g_tgt - 1e-4; lam_hi = g_tgt * tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C
for nm, zi, box in [
    ("z0_lo_d0.1", 0, (0.610, 0.620, 0.40, 0.60, 0.60, 0.80, 0.30, 0.50)),
    ("z0_lo_d0.03", 0, (0.610, 0.620, 0.47, 0.53, 0.67, 0.73, 0.37, 0.43)),
    ("z2_hi_d0.1", 2, (0.610, 0.620, 2.30, 2.50, 2.50, 2.70, 2.60, 2.80)),
    ("z2_hi_d0.03", 2, (0.610, 0.620, 2.37, 2.43, 2.57, 2.63, 2.67, 2.73)),
]:
    kL, kR, _, psL, psR, d_ps, _ = zones[zi]
    arc = PrecomputedArcBounds(psL, psR, d_ps)
    b0, b1, k1L, k1R, k2L, k2R, th0, th1 = box
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(k1L+k1R), 0.5*(k1R-k1L)
    k2c, d2 = 0.5*(k2L+k2R), 0.5*(k2R-k2L); thc, dth = 0.5*(th0+th1), 0.5*(th1-th0)
    inv_dk = 1.0/(kR-kL); kap_c = kap_of_k(k1c, k2c); tc = min(1.0, max(0.0, (kap_c-kL)*inv_dk))
    dt_box = max(abs(min(kR,kap_of_k(k1R,k2R))-kap_c), abs(kap_c-max(kL,kap_of_k(k1L,k2L))))*inv_dk
    t_rem2 = ((d1+d2)**2)*0.125*inv_dk
    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = arc.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = arc.query_bounds(tc, th0, th1)
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    g1_C = g1_s(k1R+k2R); vpp_B = 2*db*dth + b1*dth*dth
    gp_C = db + b1*dth + g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2)
    gp_eB = db + b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1+d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*pw.X1 + sB*pw.X2; dotBp = -sB*pw.X1 + cB*pw.X2
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*pw.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    wC = pw.W*eB/Z1_rC; weB = pw.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw)); pC = psi_arr(rC)
    dp_raw = [dotB*p_raw, (k1c+k2c*pw.X1)*pC*p_raw, (k2c+k1c*pw.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    Y = pw.sec[0][0]; GC_0 = (Y.conj()*wC[None,:])@Y.T; GC_0 = 0.5*(GC_0+GC_0.conj().T); LC = np.linalg.cholesky(GC_0)
    barV = (p_raw @ pw.V_raw0)/Z_C; Vc = pw.V_raw0 - barV[None,:]; d_barV = [(dp_raw[i]@Vc)/Z_C for i in range(4)]
    C0 = (Vc.T*p_raw[None,:])@Vc; C0 = 0.5*(C0+C0.T); nC0 = float(np.linalg.norm(C0, 2))
    UV0 = (Y.conj()*weB[None,:])@Vc; S0 = tau_hi*Z_C*M0c + alpha*(M0c@C0@M0c); S0 = 0.5*(S0+S0.T)
    LS = np.linalg.cholesky(S0); LSi = np.linalg.inv(LS); VM0 = UV0@M0c; Z0 = np.linalg.solve(S0, VM0.conj().T)
    Geff_0 = GC_0 - kc*(VM0@Z0); Geff_0 = 0.5*(Geff_0+Geff_0.conj().T)
    L_eff = np.linalg.cholesky(Geff_0); L_eff_i = np.linalg.inv(L_eff)
    tZ0 = LSi@VM0.conj().T@L_eff_i.conj().T; ntZ0 = float(np.linalg.svd(tZ0, compute_uv=False)[0])
    n_LeLC = float(np.linalg.svd(L_eff_i@LC, compute_uv=False)[0]); nLSi = float(np.linalg.svd(LSi, compute_uv=False)[0])
    nM0_w = float(np.linalg.svd(M0c@LSi.T, compute_uv=False)[0]); n_UV0_w = float(np.linalg.svd(L_eff_i@UV0, compute_uv=False)[0])
    deltas = [db, d1, d2, dth]
    v_l1 = float(np.sum(p_raw*np.linalg.norm(Vc, axis=1)))
    dZC_abs = sum(abs(float(np.sum(dp_raw[i])))*deltas[i] for i in range(4))/Z_C + eta_p
    relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
    n_dbarV = relg_1/(1-dZC_abs); R2_barV = (eta_p*(v_l1/Z_C) + dZC_abs*relg_1)/(1-dZC_abs)
    u1_0 = Y.conj()@weB; n_u1_w = float(np.linalg.norm(L_eff_i@u1_0)); d1_u1_w = d1_eB*n_LeLC*math.sqrt(Z_C)
    d1_UV0_w = d1_eB*n_LeLC*math.sqrt(nC0); R2_UV0_w = eta_eB*n_LeLC*math.sqrt(nC0)
    d1_UV_w = d1_UV0_w + (n_u1_w+d1_u1_w)*n_dbarV; R2_UV_w = R2_UV0_w + n_u1_w*R2_barV + d1_u1_w*n_dbarV
    dC_mean = Z_C*(1+d1_p)*n_dbarV**2
    r2S_w = eta_p + tau_hi*Z_C*nLSi**2*(M0_rem2+d1_p*M0_dev1) + 2*alpha*nLSi*nM0_w*(nC0*(M0_rem2+d1_p*M0_dev1)+dC_mean*M0_dev1) + alpha*nLSi**2*nC0*(1+d1_p)*M0_dev1**2
    r2VM_w = n_UV0_w*nLSi*M0_rem2 + R2_UV_w*nM0_w + d1_UV_w*nLSi*M0_dev1
    eta_eff = eta_C*n_LeLC**2 + kc*(2*r2VM_w*ntZ0 + ntZ0**2*r2S_w)
    e5, q5, ee5 = pw.eps_pw_be(b1, k1R, k2R, g_tgt*tau_hi, db, d1, d2, dth)
    ok_pw = pw.check_4d_j1(b0, b1, k1L, k1R, k2L, k2R, th0, th1, g_tgt, tau_hi, psL, d_ps, kL, kR, e5, q5, ee5, arc_tbl=arc)
    print(f"  {nm}: ok={ok_pw} eta_eff={eta_eff:.4f} [eC*n2={eta_C*n_LeLC**2:.4f}, 2kc*r2VM*nt={2*kc*r2VM_w*ntZ0:.4f}, kc*nt2*r2S={kc*ntZ0**2*r2S_w:.4f}] | nLeLC={n_LeLC:.2f} ntZ0={ntZ0:.2f} M0d1={M0_dev1:.3f} M0r2={M0_rem2:.4f} r2VM={r2VM_w:.4f} r2S={r2S_w:.4f}", flush=True)

# --- DIAG 2: CB4D-J1 exact speed & leaf count on small slices of pair(0,0) and pair(2,2) ---
print("\n=== [DIAG 2] CB4D-J1 SPEED & LEAF BENCHMARK ON o4_1 ===", flush=True)
c0_pairs = sorted({(zspecs[i][2], zspecs[j][2]) for i in range(len(zspecs)) for j in range(i, len(zspecs))})
tiers = make_cb_j1_tiers(c0_pairs)
z_certs = [certify_cb4dj1_zone_side(bR, km, zones[zi][0], zones[zi][1], zones[zi][3], zones[zi][5], zones[zi][2], zones[zi][6][0]) for zi in range(len(zones))]
for nm, iC, iB, p_lo, p_hi in [
    ("pair(0,0) phi=[0,1.0]", 0, 0, 0.0, 1.0),
    ("pair(0,0) phi=[2.5,pi]", 0, 0, 2.5, math.pi),
    ("pair(2,2) phi=[0,1.0]", 2, 2, 0.0, 1.0),
    ("pair(2,2) phi=[2.5,pi]", 2, 2, 2.5, math.pi),
]:
    zC_in = (zones[iC][0], zones[iC][1], zones[iC][2], zones[iC][3], zones[iC][5], zones[iC][6])
    zB_in = (zones[iB][0], zones[iB][1], zones[iB][2], zones[iB][3], zones[iB][5], zones[iB][6])
    eng = ExactCB4DJ1LinKap(km, zC_in, zB_in, bR, tiers, cert_C=z_certs[iC], cert_B=z_certs[iB])
    eng.t3f.evals = eng.t3.evals = eng.t4.evals = 0; leaves = [0]; t1 = time.time()
    same_z = (iC == iB)
    def rec(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
        if time.time() - t1 > 20.0: raise TimeoutError("20s cap")
        if same_z and u0 > v1: return True
        use_3f = (p1_ < 2.25 and eng.eq_3f <= 0.012)
        if use_3f:
            if eng.check_box_tier(eng.t3f, eng.eq_3f, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
            if depth >= 14 and eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
        else:
            if eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
            if p1_ >= 2.50 and (p1_-p0_) < 0.08 and (u1-u0) < 0.12 and (v1-v0) < 0.12:
                if eng.check_box_tier(eng.t4, eng.eq_4, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
        if depth >= 22: return False
        wb = 6.0*(b1-b0); wu = 2.5*(u1-u0); wv = 2.5*(v1-v0); wp = 1.6*(p1_-p0_)
        mx = max(wb, wu, wv, wp)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1) and rec(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wu: m=0.5*(u0+u1); return rec(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1) and rec(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wv: m=0.5*(v0+v1); return rec(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1) and rec(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
        else: m=0.5*(p0_+p1_); return rec(b0,b1,u0,u1,v0,v1,p0_,m,depth+1) and rec(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
    try:
        ok = rec(0.610, 0.620, zC_in[0], zC_in[1], zB_in[0], zB_in[1], p_lo, p_hi, 0)
        dt = time.time() - t1; ev = eng.t3f.evals + eng.t3.evals + eng.t4.evals
        print(f"  {nm}: ok={ok} dt={dt:.2f}s leaves={leaves[0]} evals=(3f:{eng.t3f.evals}, 3:{eng.t3.evals}, 4:{eng.t4.evals}) ms/ev={1e3*dt/max(1,ev):.2f}", flush=True)
    except TimeoutError:
        dt = time.time() - t1; ev = eng.t3f.evals + eng.t3.evals + eng.t4.evals
        print(f"  {nm}: TIMEOUT@20s leaves={leaves[0]} evals=(3f:{eng.t3f.evals}, 3:{eng.t3.evals}, 4:{eng.t4.evals}) ms/ev={1e3*dt/max(1,ev):.2f}", flush=True)
