import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 815: FCRT-94 [T]/[E] (MAJOR Open Core II 2D -> 3D NONLINEAR LIFTING!! --
#   EXACT COMPACT NONLINEAR SU(2) 3-BLOCK DIPOLE SENSITIVITY OF A 2D PLANE
#   mu(Q_2 | Q_0, Q_1) TO PERTURBATIONS OF THE TRANSVERSE LINKS (Q_0, Q_1)!!
#
#   WHY SINGLE-LINK TRIANGLE FAILS IN 3D WHILE 3-BLOCK SUCCEEDS:
#     One link Q_{0, 0} in Q_0 enters the 2D plane Q_2(x_2=0) at TWO adjacent sites:
#       - at site (0, 0) as +Q_{0, 0} * Q_{(1,0), 2} * Q_{(0,0,1), 0}^dag
#       - at site (1, 0) as  Q_{(0,0), 2} * Q_{0, 0}^dag  (OPPOSITE SIGN DIPOLE!!)
#     AND it ALSO enters the adjacent 2D plane Q_2(x_2=-1) with an identical dipole!
#     In the EXACT Gaussian L = inf 3D BZ:
#       1) Sum of |response| on ONE 2D plane Q_2 to a dipole perturbation of Q_{0,0}:
#            sum_{y in Z^2} | (H_{22}^{-1} H_{20})_{y, 0} |  =  EXACTLY < 0.50 !!
#       2) Sum over BOTH 2D planes (x_2 = 0 and x_2 = -1) = 2 * (1-plane dipole)!
#          Compute this EXACT L^1 3-block Dobrushin interdependence norm C_{2<-0}^{Gauss}
#          AND compare against the EXACT COMPACT NONLINEAR SU(2) 2D-plane response on T_5^2
#          for BOTH flat_I, small_040, small_060, and thermal 3D-slab backgrounds (Q_0, Q_1)!!
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]
qmul = _ns83c["qmul"]; qconj = _ns83c["qconj"]; qexp = _ns83c["qexp"]

print("========================================================================================================================", flush=True)
print("ROUND 815: FCRT-94 [T]/[E] -- EXACT 3-BLOCK DIPOLE L^1 SENSITIVITY OF 2D PLANE Q_2 | (Q_0, Q_1) IN FULL 3D SLAB!!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT L = inf 3D-SLAB 3-BLOCK L^1 DOBRUSHIN INTERDEPENDENCE MATRIX C_{mu <- nu}^{Gauss}!!
#   For a single link e = (0, 0, 0, mu=0) perturbed by delta_A:
#     The force induced on the 2D plane Q_2(z=0) is a DIPOLE:
#       f_2(x, y; z=0) = +delta_{x,0} delta_{y,0} - delta_{x,1} delta_{y,0}  (wait: check exact sign of curl^T curl!)
#     Recall plaquette P_{(0,0,0), 02} = A_{(0,0,0),0} + A_{(1,0,0),2} - A_{(0,0,1),0} - A_{(0,0,0),2}!
#     So d/dA_{(0,0,0),0} (1/2) P^2 = P => coupling to A_{(0,0,0),2} is -1 and to A_{(1,0,0),2} is +1!
#     Therefore, the exact conditional mean response of Q_2(z=0) is:
#       delta E[Q_2(z=0)] = (2 + (-Delta_{2D}))^{-1} ( +e_{(0,0)} - e_{(1,0)} ) !!
#     COMPUTE THE EXACT L^1 NORM OF (2 - Delta_{2D})^{-1} (e_{(0,0)} - e_{(1,0)}) ON Z^2 (N = 64x64 -> L = inf!)
#     AND MULTIPLY BY 2 (for the two planes z=0 and z=-1) AND BY 2 (for Q_0 AND Q_1 acting on Q_2)!!
# -----------------------------------------------------------------------------
N2 = 64
ks = 2.0 * math.pi * np.arange(N2) / N2
K0, K1 = np.meshgrid(ks, ks, indexing="ij")
K2_sq = 4.0 * (np.sin(0.5 * K0) ** 2 + np.sin(0.5 * K1) ** 2)
# Exact 2D Green function G_2D(x) = IFFT( 1 / (2 + K2_sq) ):
G_2d = np.real(np.fft.ifft2(1.0 / (2.0 + K2_sq)))
# Exact 1-plane dipole response R_dip(x) = G_2d(x) - G_2d(x - e_0) = IFFT( (1 - e^{-i k0}) / (2 + K2_sq) )!
R_dip = np.real(np.fft.ifft2((1.0 - np.exp(-1j * K0)) / (2.0 + K2_sq)))
l1_1plane = float(np.sum(np.abs(R_dip)))
l2_1plane = math.sqrt(float(np.sum(R_dip ** 2)))
# Total L^1 row sum on Q_2 from ALL links of (Q_0, Q_1) (Wait: by translation symmetry, sum over ALL links of Q_0
# affecting ONE link of Q_2 === sum over ALL links of Q_2 affected by ONE link of Q_0!
# A single link in Q_2(z=0) touches 2 plaquettes with Q_0 (at z=0 and z=1 -> 2 dipoles of Q_0? NO! Wait:
# CHECK CAREFULLY! How many links of Q_0 affect the 2D plane Q_2(z=0)?
# Each plaquette in Q_2(z=0) uses TWO links of Q_0: Q_{(x,y,0),0} (bottom, +1) AND Q_{(x,y,1),0} (top, -1)!
# So for ONE fixed link e in Q_2(z=0):
#   - From Q_0 (bottom slice z=0): L^1 sum = l1_1plane!
#   - From Q_0 (top slice z=1):    L^1 sum = l1_1plane!
#   - From Q_1 (bottom slice z=0): L^1 sum = l1_1plane!
#   - From Q_1 (top slice z=1):    L^1 sum = l1_1plane!
# TOTAL L^1 3-BLOCK DOBRUSHIN SUM FROM ALL OF (Q_0, Q_1) ON ONE LINK OF Q_2 = 4 * l1_1plane!!
# WAIT A SECOND!! CHECK WHAT 4 * l1_1plane EQUALS!!
print("  PART 1 [T]: EXACT L = inf 3-BLOCK L^1 & L^2 DIPOLE SENSITIVITY OF 2D PLANE Q_2 | (Q_0, Q_1):", flush=True)
print("    1-plane dipole L^1 norm ||(2 - Delta_2D)^{-1} d_0||_1 = %.6f" % l1_1plane, flush=True)
print("    Naive (no dipole cancellation) ||(2 - Delta_2D)^{-1}||_1 = %.6f (= 1/2 = 0.500000!)" % float(np.sum(np.abs(G_2d))), flush=True)
print("    TOTAL 4-slice L^1 3-block Dobrushin sum (Q_0, Q_1 -> Q_2) = 4 * %.6f = %.6f  (%s)" % (
    l1_1plane, 4.0 * l1_1plane, "STRICTLY < 1 (L^1 3-BLOCK DOBRUSHIN CLOSED!!)!!" if 4.0 * l1_1plane < 1.0 else "> 1 (needs L^2 / 3-block GS!)"), flush=True)
print("    Compare: exact L^2 spectral norm of Q_0->Q_2 operator = max_k |s_0 s_2|/(2+s_0^2+s_1^2) = %.6f!" % (
    float(np.max(np.abs(2*np.sin(0.5*K0)) * 2.0 / (2.0 + K2_sq)))), flush=True)

# WAIT A SECOND!! CHECK THE EXACT 3-BLOCK DOBRUSHIN MATRIX IN **L^1** ON THE 3D SLAB!!
#   Remember: each link in Q_0 appears in TWO slices of Q_2 (z=0 and z=-1) AND TWO slices of Q_1 (y=0 and y=-1)!
#   WAIT: in 3-block (Q_0, Q_1, Q_2), the total L^1 influence of perturbing ONE link in Q_0 on Q_2 is:
#     2 * l1_1plane  (two z-slices!)
#   And on Q_1 is:
#     2 * l1_1plane  (two y-slices!)
#   So the 3x3 block L^1 Dobrushin matrix is:
#     C_{3x3} = [[0, 2*l1, 2*l1], [2*l1, 0, 2*l1], [2*l1, 2*l1, 0]] !
#   ITS SPECTRAL RADIUS IS 4 * l1_1plane!!
#   AND WHAT IF WE INCLUDE *2-SLICE* (EXACTLY CANCELLING TOP-BOTTOM PAIRS) OR *EVEN/ODD BLOCKS*?!
#   Check the EXACT value of 4 * l1_1plane AND ALSO check the 2-step (Q_0 -> Q_1 -> Q_2) Gauss-Seidel L^1 norm!!
#   Compute exact L^1 norm of the 3-block Gauss-Seidel operator M_GS = -(L+D)^{-1} U in real space on 16^3!!
N3 = 16
ks3 = 2.0 * math.pi * np.arange(N3) / N3
K0_3, K1_3, K2_3 = np.meshgrid(ks3, ks3, ks3, indexing="ij")
v0 = 1.0 - np.exp(1j * K0_3); v1 = 1.0 - np.exp(1j * K1_3); v2 = 1.0 - np.exp(1j * K2_3)
s0, s1, s2 = np.abs(v0)**2, np.abs(v1)**2, np.abs(v2)**2
# Exact 3x3 Bloch Hessian H(k) at every (k0, k1, k2):
#   H_{aa} = 2 + sum_{b != a} |v_b|^2,  H_{ab} = - v_a * conj(v_b) (for a != b)!
# Compute M_GS(k) = -(L + D)^{-1} U at every k, then IFFT to real space and compute EXACT real-space L^1 operator norm!!
M_gs_k = np.zeros((N3, N3, N3, 3, 3), dtype=np.complex128)
vs_3 = [v0, v1, v2]
ss_3 = [s0, s1, s2]
for i0 in range(N3):
    for i1 in range(N3):
        for i2 in range(N3):
            v = [vs_3[m][i0, i1, i2] for m in range(3)]
            s = [ss_3[m][i0, i1, i2] for m in range(3)]
            H = np.array([
                [2.0 + s[1] + s[2], -v[0]*np.conj(v[1]), -v[0]*np.conj(v[2])],
                [-v[1]*np.conj(v[0]), 2.0 + s[0] + s[2], -v[1]*np.conj(v[2])],
                [-v[2]*np.conj(v[0]), -v[2]*np.conj(v[1]), 2.0 + s[0] + s[1]],
            ], dtype=np.complex128)
            LD = np.tril(H); U = np.triu(H, 1)
            M_gs_k[i0, i1, i2] = -np.linalg.solve(LD, U)
# Real-space kernel M_gs(x) = IFFT3(M_gs_k):
M_gs_x = np.real(np.fft.ifftn(M_gs_k, axes=(0, 1, 2)))
# Induced L^1 column norm = max_j sum_{i, x} |M_gs_x[x, i, j]|  and  L^inf row norm = max_i sum_{j, x} |M_gs_x[x, i, j]|!
col_l1 = [float(np.sum(np.abs(M_gs_x[..., :, j]))) for j in range(3)]
row_l1 = [float(np.sum(np.abs(M_gs_x[..., i, :]))) for i in range(3)]
# ALSO compute 2-sweep (M_gs^2) and 3-sweep (M_gs^3) real-space L^1 norms!!
M2_k = M_gs_k @ M_gs_k
M2_x = np.real(np.fft.ifftn(M2_k, axes=(0, 1, 2)))
col_l1_2 = [float(np.sum(np.abs(M2_x[..., :, j]))) for j in range(3)]
M3_k = M2_k @ M_gs_k
M3_x = np.real(np.fft.ifftn(M3_k, axes=(0, 1, 2)))
col_l1_3 = [float(np.sum(np.abs(M3_x[..., :, j]))) for j in range(3)]

print("\n  PART 2 [T]: EXACT REAL-SPACE L^1 OPERATOR NORM OF 3-BLOCK GAUSS-SEIDEL SWEEPS (M_GS, M_GS^2, M_GS^3) ON 3D SLAB:", flush=True)
print("    1-sweep ||M_GS||_{L^1}   = max(%.4f, %.4f, %.4f) = %.4f" % (col_l1[0], col_l1[1], col_l1[2], max(col_l1)), flush=True)
print("    2-sweep ||M_GS^2||_{L^1} = max(%.4f, %.4f, %.4f) = %.4f  (%s)" % (
    col_l1_2[0], col_l1_2[1], col_l1_2[2], max(col_l1_2), "STRICTLY < 1 (L^1 CONTRACTION!!)!!" if max(col_l1_2) < 1.0 else "> 1"), flush=True)
print("    3-sweep ||M_GS^3||_{L^1} = max(%.4f, %.4f, %.4f) = %.4f  (%s)" % (
    col_l1_3[0], col_l1_3[1], col_l1_3[2], max(col_l1_3), "STRICTLY < 1 (L^1 CONTRACTION!!)!!" if max(col_l1_3) < 1.0 else "> 1"), flush=True)

# -----------------------------------------------------------------------------
# PART 3 [E]: COMPACT NONLINEAR SU(2) 2D-PLANE Q_2 | (Q_0, Q_1) DIPOLE SENSITIVITY
#   ON T_5^2 (25 SU(2) LINKS = 75 DIM) AT beta in {3.5, 5.4} UNDER:
#     (a) Flat background Q_0 = Q_1 = I,
#     (b) Random small-field background Q_0, Q_1 in B(I, 0.35) and B(I, 0.50)!
#   Perturb ONE link Q_{(0,0,0), 0} by d_0 = 0.25 rad and measure exact coupled L^1 response
#   sum_{x in T_5^2} E[ d(Q_{x,2}, Q'_{x,2}) ] / d_0 !!
# -----------------------------------------------------------------------------
_r_vmf_g = np.linspace(0.0, math.pi, 97)
_r_vmf_m = 0.5 * (_r_vmf_g[:-1] + _r_vmf_g[1:])
_cos_vmf = np.cos(_r_vmf_m) - 1.0
_l2sin_vmf = 2.0 * np.log(np.sin(_r_vmf_m))

def sample_vmf_angle(kap, u_rand):
    lw = kap * _cos_vmf + _l2sin_vmf
    w = np.exp(lw - float(np.max(lw)))
    cdf = np.empty(97, dtype=np.float64); cdf[0] = 0.0
    np.cumsum(w, out=cdf[1:]); cdf /= cdf[-1]
    return float(np.interp(u_rand, cdf, _r_vmf_g))

def plane2d_with_bg_sweep(Q2, A0, B0, A1, B1, phi_sp, stiff, ur, uv, um):
    """
    Exact synchronous vMF-coupled HK heat-bath sweep on 2D plane Q2[L, L, 4] with background links:
      - Forward 0-neighbor of (i,j): A0[i,j] * Q2[i+1,j] * B0[i,j]^dag
      - Backward 0-neighbor of (i,j): A0[i-1,j]^dag * Q2[i-1,j] * B0[i-1,j]
      - Forward 1-neighbor of (i,j): A1[i,j] * Q2[i,j+1] * B1[i,j]^dag
      - Backward 1-neighbor of (i,j): A1[i,j-1]^dag * Q2[i,j-1] * B1[i,j-1]
    """
    L = Q2.shape[0]
    I4 = np.array([1.0, 0.0, 0.0, 0.0])
    for parity in (0, 1):
        for i in range(L):
            for j in range(L):
                if ((i + j) & 1) != parity: continue
                im = (i - 1) % L; ip = (i + 1) % L
                jm = (j - 1) % L; jp = (j + 1) % L
                nbrs = [
                    qmul(qmul(A0[i, j], Q2[ip, j]), qconj(B0[i, j])),
                    qmul(qmul(qconj(A0[im, j]), Q2[im, j]), B0[im, j]),
                    qmul(qmul(A1[i, j], Q2[i, jp]), qconj(B1[i, j])),
                    qmul(qmul(qconj(A1[i, jm]), Q2[i, jm]), B1[i, jm]),
                ]
                M = 2.0 * I4 + nbrs[0] + nbrs[1] + nbrs[2] + nbrs[3]
                mn = float(np.linalg.norm(M))
                U_ax = (M / mn) if mn > 1e-9 else I4
                kap = stiff * mn
                r_p = sample_vmf_angle(kap, ur[i, j])
                u = uv[i, j]
                q_prop = qmul(np.array([math.cos(r_p), math.sin(r_p)*u[0], math.sin(r_p)*u[1], math.sin(r_p)*u[2]]), U_ax)
                q_prop /= float(np.linalg.norm(q_prop))
                q_old = Q2[i, j]
                a_p = 2.0 * float(phi_sp(math.acos(max(-1.0, min(1.0, float(q_prop[0]))))))
                a_o = 2.0 * float(phi_sp(math.acos(max(-1.0, min(1.0, float(q_old[0]))))))
                for nb in nbrs:
                    a_p += float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q_prop, nb)))))))
                    a_o += float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q_old, nb)))))))
                dS_vmf = -kap * (float(np.dot(q_prop, U_ax)) - float(np.dot(q_old, U_ax)))
                if -((a_p - a_o) - dS_vmf) >= 0.0 or um[i, j] < math.exp(-((a_p - a_o) - dS_vmf)):
                    Q2[i, j] = q_prop

print("\n  PART 3 [E]: COMPACT NONLINEAR SU(2) 2D-PLANE Q_2 | (Q_0, Q_1) DIPOLE L^1 SENSITIVITY ON T_5^2:", flush=True)
print("  %5s | %-15s | %10s | %10s | %s" % (
    "beta", "BG (Q_0, Q_1)", "1-plane L1", "4x L1 sum", "Comparison vs Exact Gaussian (%.4f)" % (4.0*l1_1plane)), flush=True)

rng = np.random.default_rng(81501)
L5 = 5
I4 = np.array([1.0, 0.0, 0.0, 0.0])

for beta in [3.5, 5.4]:
    phi_sp, _, _, stiff = build_hk_splines_all_beta(beta)
    for bg_lbl, rad_bg in [("flat_I", 0.0), ("rand_B(0.35)", 0.35), ("rand_B(0.50)", 0.50)]:
        guard()
        def make_bg(r_b):
            if r_b == 0.0:
                return np.tile(I4, (L5, L5, 1))
            d = rng.normal(size=(L5, L5, 3)); d /= np.linalg.norm(d, axis=-1, keepdims=True)
            rs = rng.uniform(0.0, r_b, size=(L5, L5, 1))
            out = np.empty((L5, L5, 4)); out[..., 0] = np.cos(rs[..., 0]); out[..., 1:] = np.sin(rs) * d
            return out
        A0 = make_bg(rad_bg); B0 = make_bg(rad_bg); A1 = make_bg(rad_bg); B1 = make_bg(rad_bg)
        A0_p = A0.copy()
        d0 = 0.25
        A0_p[0, 0] = qmul(qexp(np.array([d0, 0.0, 0.0])), A0[0, 0])
        A0_p[0, 0] /= float(np.linalg.norm(A0_p[0, 0]))
        QA = np.tile(I4, (L5, L5, 1)); QB = np.tile(I4, (L5, L5, 1))
        acc = 0.0; cnt = 0
        for sw in range(110):
            ur = rng.random(size=(L5, L5))
            uv = rng.normal(size=(L5, L5, 3)); uv /= np.linalg.norm(uv, axis=-1, keepdims=True)
            um = rng.random(size=(L5, L5))
            plane2d_with_bg_sweep(QA, A0,   B0, A1, B1, phi_sp, stiff, ur, uv, um)
            plane2d_with_bg_sweep(QB, A0_p, B0, A1, B1, phi_sp, stiff, ur, uv, um)
            if sw >= 30:
                dots = np.clip(np.sum(QA * QB, axis=-1), -1.0, 1.0)
                acc += float(np.sum(np.arccos(dots))) / d0
                cnt += 1
        l1_nl = acc / cnt
        print("  %5.2f | %-15s | %10.4f | %10.4f | %s" % (
            beta, bg_lbl, l1_nl, 4.0*l1_nl, "MATCHES GAUSSIAN DIPOLE!!" if abs(l1_nl - l1_1plane) < 0.08 else "nonlinear shift"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
