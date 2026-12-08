import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
import math, pathlib
import numpy as np

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src_8 = pathlib.Path(__file__).with_name("p2_r588_hurt_exact_orbit_jacobian_bound.py").read_text(encoding="utf-8")
_defs_8 = _src_8.split("# --- TEST 0")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r588_hurt_exact_orbit_jacobian_bound.py"))}
exec(_defs_8, _ns)

WALL_LINKS = _ns["WALL_LINKS"]
N_WV = _ns["N_WV"]
D_W = _ns["D_W"]
D_G = _ns["D_G"]
build_N_and_G = _ns["build_N_and_G"]
apply_wall_flux = _ns["apply_wall_flux"]
qrot_mat = _ns["qrot_mat"]

# Split Flat U=I into:
#   (A) Cartan channel (index 2 mod 3: pure Abelian U(1)!)
#   (B) Charged channels (indices 0, 1 mod 3: non-Abelian sigma_1, sigma_2!)
U_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U_flat[..., 0] = 1.0
dP = 0.08
U_fl_p = apply_wall_flux(U_flat, dP)

N0, G0 = build_N_and_G(U_flat)
N1, G1 = build_N_and_G(U_fl_p)

# Build U_Phi on flat U=I (g_phi === I!)
U_Phi = np.zeros((D_W, D_W), dtype=np.float64)
for e_idx, (x0, x1, x2, x3, mu, i1, i2) in enumerate(WALL_LINKS):
    se = slice(3*e_idx, 3*e_idx+3)
    if mu == 1:
        ang = (x0 - 2.0) / 16.0 * dP
        U_Phi[se, se] = qrot_mat(np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)]))
    else:
        U_Phi[se, se] = np.eye(3)

for name, ch_g, ch_w in [
    ("CARTAN (U(1), c=2)", np.arange(2, D_G, 3), np.arange(2, D_W, 3)),
    ("CHARGED (c=0,1)   ", np.array([i for i in range(D_G) if i % 3 != 2]),
                           np.array([i for i in range(D_W) if i % 3 != 2])),
    ("FULL SU(2)        ", np.arange(D_G), np.arange(D_W)),
]:
    n0 = N0[np.ix_(ch_g, ch_w)]; g0 = G0[np.ix_(ch_w, ch_g)]
    n1 = N1[np.ix_(ch_g, ch_w)]; g1 = G1[np.ix_(ch_w, ch_g)]
    uP = U_Phi[np.ix_(ch_w, ch_w)]
    h0 = n0 @ g0; h1 = n1 @ g1
    _, ldH0 = np.linalg.slogdet(h0); _, ldH1 = np.linalg.slogdet(h1)
    _, ldN0 = np.linalg.slogdet(n0 @ n0.T); _, ldN1 = np.linalg.slogdet(n1 @ n1.T)
    _, _, vt0 = np.linalg.svd(n0, full_matrices=True); v0 = vt0[len(ch_g):, :].T
    _, _, vt1 = np.linalg.svd(n1, full_matrices=True); v1 = vt1[len(ch_g):, :].T
    uv0 = uP @ v0
    xp = uv0 - g1 @ np.linalg.solve(h1, n1 @ uv0)
    _, ldS = np.linalg.slogdet(v1.T @ xp)
    lnJ = (ldH1 - 0.5*ldN1) - (ldH0 - 0.5*ldN0) + ldS
    d2_val = -2.0 * lnJ / (dP * dP)
    print("%s: lnJ=%+.3e | -d2(lnJ)=%+.6f  [dH=%+.5f, -0.5dNN=%+.5f, dSl=%+.5f]" % (
        name, lnJ, d2_val, ldH1 - ldH0, -0.5*(ldN1 - ldN0), ldS))

# ALSO TEST: WHAT IF WE USE *RIGHT-OR-LEFT* COVARIANTLY-SYMMETRIZED SHIFT
#   L_Phi^{sym}(W) = exp(i * 0.5 * A^{cl} * Phi) * W * exp(i * 0.5 * A^{cl} * Phi)
# (EXACT JACOBIAN === 1 ON S^3!! AND CHECK ITS CHARGED-CHANNEL -d2(lnJ) AT FLAT U=I!!)
print("\nNOW CHECK SYMMETRIC SHIFT L_Phi^{sym}(W) = exp(i A^{cl}/2) W exp(i A^{cl}/2) AT FLAT U=I:")
# Wait: for W -> e_L W e_R, at W = I we still get W' = exp(i A^{cl}), EXCEPT tangent v transforms by
# R(e_L) = R(exp(i A^{cl}/2)) [HALF THE ANGLE = alpha, MATCHING M_e!!]!!
U_Phi_sym = np.zeros((D_W, D_W), dtype=np.float64)
for e_idx, (x0, x1, x2, x3, mu, i1, i2) in enumerate(WALL_LINKS):
    se = slice(3*e_idx, 3*e_idx+3)
    if mu == 1:
        ang = 0.5 * (x0 - 2.0) / 16.0 * dP
        U_Phi_sym[se, se] = qrot_mat(np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)]))
    else:
        U_Phi_sym[se, se] = np.eye(3)

_, ldH0 = np.linalg.slogdet(N0 @ G0); _, ldH1 = np.linalg.slogdet(N1 @ G1)
_, ldN0 = np.linalg.slogdet(N0 @ N0.T); _, ldN1 = np.linalg.slogdet(N1 @ N1.T)
_, _, vt0 = np.linalg.svd(N0, full_matrices=True); v0 = vt0[D_G:, :].T
_, _, vt1 = np.linalg.svd(N1, full_matrices=True); v1 = vt1[D_G:, :].T
uv0s = U_Phi_sym @ v0
xps = uv0s - G1 @ np.linalg.solve(N1 @ G1, N1 @ uv0s)
_, ldSs = np.linalg.slogdet(v1.T @ xps)
lnJs = (ldH1 - 0.5*ldN1) - (ldH0 - 0.5*ldN0) + ldSs
print("FULL SU(2) SYMMETRIC SHIFT: lnJ=%+.3e | -d2(lnJ)=%+.6f  [dH=%+.5f, -0.5dNN=%+.5f, dSl=%+.5f]" % (
    lnJs, -2.0*lnJs/(dP*dP), ldH1 - ldH0, -0.5*(ldN1 - ldN0), ldSs))
