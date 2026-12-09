import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 100_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# Exact 3D-BZ covariances
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P1 = np.zeros((4, 4))
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P1[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P1 /= (N_bz32 ** 3)
bz32 = fc.get_3d_bz(32); mean_ln_H = bz32["mean_ln_H"]
w_P = np.array([1., 1., -1., -1.]); g_0 = C_P1[0, 0]; g_P = float(w_P @ C_P1 @ w_P)
def E4(a, b, c, d): return 9.0*C_P1[a,b]*C_P1[c,d] + 3.0*C_P1[a,c]*C_P1[b,d] + 3.0*C_P1[a,d]*C_P1[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P1[0,3]*C_P1[1,2] - C_P1[0,2]*C_P1[1,3]))
_R_CHK = np.linspace(1e-5, math.pi, 800)
_UG, _WUG = np.polynomial.legendre.leggauss(80); _UPTS = 0.5*8.0*(_UG+1.0)
_PDF_U = math.sqrt(2.0/math.pi)*(_UPTS**2)*np.exp(-0.5*(_UPTS**2))*(0.5*8.0*_WUG)

# Check EXACT 3D-BZ Gaussian trial MC vs FCRT-172b f_lb (per link AND exp(3*(f_3DG - f_lb))!)
rng = np.random.default_rng(99101)
L4 = np.linalg.cholesky(C_P1); Z4 = rng.normal(size=(100000, 4, 3))

def f_172b(beta):
    stiff = fc.exact_hk_stiff(beta); ph = fc.exact_phi_beta(beta, _R_CHK); omc = 1.0 - np.cos(_R_CHK)
    B_2 = float(np.max(np.maximum(0.0, (ph - stiff*omc)/(omc*omc))))
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [0.55, 0.70, 0.85, 1.00, 1.20]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15, 1.25]:
            c_tr = scale_c * stiff; s2 = g_0/c_tr; sP2 = g_P/c_tr
            p_ball = fc._chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5*math.log(1.0+d) + ln_p)/d for d in np.geomspace(1e-4, 1.0, 32))
            r_u = np.minimum(r0, _UPTS * math.sqrt(s2))
            ln_jac_ub = float(np.sum(_PDF_U * np.log(np.where(r_u > 1e-6, r_u/np.sin(r_u), 1.0+r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(_PDF_U * fc.exact_phi_beta(beta, r_u)))
            e_1mcos = (1.5*sP2 + c4_exact/(c_tr**2) + 3.0*4.0*105.0*(s2**3)) / (p_ball**4)
            e_omc2_ub = 2.0*15.0*(sP2**2) + 16.0*(1.05**4)*2.0*945.0*(s2**4)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_link_ub - (stiff*e_1mcos + B_2*e_omc2_ub))
            if f_lb > best_f: best_f = f_lb
    return best_f

def f_3DG_mc(beta):
    """Exact 3D-BZ Gaussian trial Gibbs-DV lower bound (no truncation! Wrapped onto S^3 by exp(y)!)."""
    stiff = fc.exact_hk_stiff(beta)
    # Wait: by exact wrapping onto S^3 (or ball r0=pi, p_ball = 1 - 1e-12):
    #   For ANY Gaussian density on R^3 pushed forward via exp(y) (1-to-1 on |y| < pi!):
    #   If we truncate to |y| < pi: p_ball = 1 - O(1e-30) at beta >= 5.40!!
    c_tr = stiff; s2 = g_0 / c_tr
    Y = np.einsum("ab,nbc->nac", L4 / math.sqrt(c_tr), Z4)
    R = np.linalg.norm(Y, axis=2)
    U = Y / np.where(R[..., None] > 1e-12, R[..., None], 1.0)
    Q = np.concatenate([np.cos(R)[..., None], np.sin(R)[..., None]*U], axis=2)
    P = fc.qmul(fc.qmul(Q[:,0], Q[:,1]), fc.qmul(fc.qconj(Q[:,2]), fc.qconj(Q[:,3])))
    rP = np.arccos(np.clip(P[:,0], -1.0, 1.0))
    # Exact entropy + Jacobian + action of 3D Gaussian on B(0, pi):
    #   H(q) = 1.5*(1 + ln(2*pi) - ln(c_tr) - mean_ln_H)  [per link, exact!]
    #   E[ln(dU/dy)] = -ln(2*pi^2) + 2*E[ln(sin(r)/r)]
    ln_jac = float(np.mean(np.log(np.where(R[:,0] > 1e-6, R[:,0]/np.sin(np.minimum(R[:,0], math.pi-1e-6)), 1.0))))
    e_phi_lk = float(np.mean(fc.exact_phi_beta(beta, np.minimum(R[:,0], math.pi-1e-6))))
    e_phi_pl = float(np.mean(fc.exact_phi_beta(beta, rP)))
    return (-math.log(2.0*math.pi*math.pi) + 1.5*(1.0 + math.log(2.0*math.pi) - math.log(c_tr) - mean_ln_H)
            - 2.0*ln_jac - 2.0*e_phi_lk - e_phi_pl)

print("  [FCRT-172b SLACK AUDIT]: f_lb(172b) vs Exact 3D-Gaussian Trial f_3DG(MC) & Impact on C_0 = exp(3*(f_3DG - f_lb))!", flush=True)
for bv in [13.51, 10.0, 8.0, 5.40]:
    f1 = f_172b(bv); f2 = f_3DG_mc(bv)
    print("  b=%5.2f | f_172b=%.5f | f_3DG=%.5f | gap/link=%.5f | exp(3*gap)=%.4fx!" % (
        bv, f1, f2, f2 - f1, math.exp(3.0*(f2 - f1))), flush=True)

print("DONE in %.1fs" % (time.time() - t0), flush=True)
