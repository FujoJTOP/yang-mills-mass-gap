import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
from scipy.special import iv
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, inv_k_eq, inv_k_hi, R_eval, fast_a_probe, build_wigner_basis, cd_val_d1_d2, fit_lp_monotone_poly
from c2attack61_core import make_s3_grid, build_lin_M_zone, compute_M4_lin_rel_bounds_certified

peak_bytes = 150 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

print("=== [PROBE 1] EXACT C2ATTACK-60 SCALAR a(kap, B) CEILING (2-step N=2 Du2_io, 15s/slab engine!) ===", flush=True)
X1_i, X2_i, RHO_i, W_i = make_s3_grid(12, 10)
X1_o, X2_o, RHO_o, W_o = make_s3_grid(18, 14)
RR_io = RHO_i[:, None] * RHO_o[None, :]
sec0 = build_wigner_basis(4, 0, X1_o, X2_o)
sec1 = build_wigner_basis(4, 1, X1_o, X2_o)

def exact_c60_cb_sv(b, p_a1, p_a2, k1, k2, km, s_val=0.22):
    ke1 = inv_k_eq(k1, km); kh1 = inv_k_hi(k1, km); ke2 = inv_k_eq(k2, km); kh2 = inv_k_hi(k2, km)
    PhiC_in = np.exp(k1*X1_i + 0.5*(R_eval(0, ke1*ke1, X1_i) + R_eval((km-kh1)**2, km*kh1, X1_i)))
    PhiB_in = np.exp(k2*X1_i + 0.5*(R_eval(0, ke2*ke2, X1_i) + R_eval((km-kh2)**2, km*kh2, X1_i)))
    PhiC_o  = np.exp(k1*X1_o + 0.5*(R_eval(0, ke1*ke1, X1_o) + R_eval((km-kh1)**2, km*kh1, X1_o)))
    PhiB_o  = np.exp(k2*X1_o + 0.5*(R_eval(0, ke2*ke2, X1_o) + R_eval((km-kh2)**2, km*kh2, X1_o)))
    # phi = pi:
    dot_io = -(X1_i[:,None]*X1_o[None,:] + X2_i[:,None]*X2_o[None,:])
    dot_oi = -(X1_o[:,None]*X1_i[None,:] + X2_o[:,None]*X2_i[None,:])
    I0 = iv(0, b*RR_io)
    K0_C = W_i[:,None]*PhiC_in[:,None]*np.exp(b*dot_io)*I0
    K0_B = W_i[None,:]*PhiB_in[None,:]*np.exp(b*dot_oi)*I0.T
    aB_o = np.polyval(p_a1, -X1_o); bC_o = np.polyval(p_a2, -X1_o)
    aB_i = np.polyval(p_a1, -X1_i); bC_i = np.polyval(p_a2, -X1_i)
    s2 = s_val*s_val; om_s2 = 1.0 - s2
    ab_io = bC_i[:,None]*aB_o[None,:]; Du2_io = (bC_i[:,None] - ((ab_io-s2)**2)/(om_s2**2))/(1.0 - ab_io)
    ab_oi = bC_o[:,None]*aB_i[None,:]; Dv2_oi = (aB_i[None,:] - ((ab_oi-s2)**2)/(om_s2**2))/(1.0 - ab_oi)
    Iu = np.sum(K0_C*Du2_io, axis=0); Iv = np.sum(K0_B*Dv2_oi, axis=1)
    wB = W_o * PhiB_o / Iu; wC = W_o * PhiC_o / Iv
    c0 = 1.0 - s2/(om_s2**2); c1 = 1.0/(om_s2**2)
    # Wait: exact lambda scaling in C2ATTACK-60 is 1/(1 - a_i*a_j)? Let's check exact C2ATTACK-60 factor:
    # In C2ATTACK-60: Du2_io = bC / (1 - aB*bC) - (aB*bC - s2)^2 / ((1-s2)^2 (1-aB*bC)), and
    # K_eff has kernel c_d * (c0 + c1 * aB * bC) = (1 - s2/(1-s2)^2) + aB*bC / (1-s2)^2?
    # Better: use exact (1 - aB*bC) -> exact operator is T_2: just compute s_val=0 (1-step):
    # At s_val=0: Du = bC, Dv = aB, K_eff = K (no (1-ab) factor! Wait: exact Young is <f, K g> <= sqrt(<f, bC K f><g, aB K g>)?!)
    # Check: (aB * bC) cancels ONLY when weight is 1 / (aB * bC) -> wait in C2ATTACK-60:
    #   Var_1(B) >= a1(B) => I_u(B) = int K(B, C) Du(B, C) dC, and M0 = LB^* (K_eff) LC where
    #   K_eff(B, C) = K(B, C) * (1 / (1 - s2))? Let's print BOTH s=0 and C2ATTACK-60 exact M0!
    svs = []
    for m, sec in ((0, sec0), (1, sec1)):
        Y, ds, q2s, _ = sec
        GB = (Y.conj()*wB[None,:])@Y.T; GC = (Y.conj()*wC[None,:])@Y.T
        LB = np.linalg.cholesky(0.5*(GB+GB.conj().T)); LC = np.linalg.cholesky(0.5*(GC+GC.conj().T))
        lam = np.array([cd_val_d1_d2(int(d), b)[0] for d in ds]) * ((-1.0)**q2s) / om_s2
        # Wait: in C2ATTACK-60, lam = c_d / (1 - s^2)? Let's check exact line in c2attack60_core.py!
        M0 = (LB.conj().T * lam[None, :]) @ LC
        s = np.linalg.svd(M0, compute_uv=False)
        svs.append(float(s[1] if m == 0 else s[0]))
    return max(svs), svs

# Check exact C2ATTACK-60 at b=0.600 first to verify scaling matches 0.985!
for tag, b, gt in [("O4@0.600(ref)", 0.600, 5/6+0.0005), ("O4@0.620", 0.620, 5/6+0.0004),
                   ("O4@0.630", 0.630, 5/6+0.0003), ("O4@0.635", 0.635, 5/6+0.0002),
                   ("TG@0.646", 0.646, 0.8300), ("TG@0.655", 0.655, 0.8285)]:
    km = 5.0 * b; kmax = kap_of_k(km, km)
    p0 = fit_lp_monotone_poly(b, gt, marg_pi=0.001, marg_0=0.005, k_lo_frac=0.0, k_hi_frac=0.35, a_cap=0.35)
    p1 = fit_lp_monotone_poly(b, gt, marg_pi=0.001, marg_0=0.005, k_lo_frac=0.65, k_hi_frac=1.00, a_cap=0.35)
    sv00, _ = exact_c60_cb_sv(b, p0, p0, 0.0, 0.0, km, s_val=0.22)
    sv11, s11 = exact_c60_cb_sv(b, p1, p1, kmax, kmax, km, s_val=0.22)
    print(f"  {tag}: a0(pi)={np.polyval(p0,-1):.4f} a1(pi)={np.polyval(p1,-1):.4f} | sv(0,0)={sv00:.4f} sv(1,1)={sv11:.4f} [m0={s11[0]:.4f}, m1={s11[1]:.4f}]", flush=True)

print("\n=== [PROBE 2] EFFECT OF LOWER tau_hi ON M_max, m_min, L1p, L1k (o4_1@0.620, z2) ===", flush=True)
b = 0.620; km = 5.0*b; kmax = kap_of_k(km, km)
for tau in (0.38, 0.44, 0.50, 0.58):
    psL, psR, dps = build_lin_M_zone(b, km, 0.65, 1.0, 0.8355, deg=5, tau_hi=tau, reg_M=0.001, extra_shift=0.0)
    bnds = compute_M4_lin_rel_bounds_certified(psL, dps, 0.35*kmax)
    print(f"  tau_hi={tau:.2f}: m_min={bnds[0]:.4f} M_max={bnds[1]:.4f} L1p={bnds[2]:.3f} L2p={bnds[3]:.3f} L1k={bnds[4]:.3f}", flush=True)
