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
def guard():
    if time.time() - t0 > 90.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r969 (Track A12): 3-BLOCK (E, O, Z) 2D-LAYER BLOCK GAUSS-SEIDEL & 4*phi LINK-MASS CONVEXITY CEILING!!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96901)

# =============================================================================
# PART 1 [T]: EXACT GAUSSIAN LIMIT (beta -> inf) OF 3-BLOCK (E, O, Z) ON T_L^3 (L=6)
#             CHECK: (1) OTTO-REZNIKOFF, (2) 3-BLOCK JACOBI, (3) 3-BLOCK GAUSS-SEIDEL
#             IN BOTH L^2 AND REAL-SPACE L^1 (1-SWEEP, 2-SWEEP, 3-SWEEP)!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: EXACT GAUSSIAN LIMIT OF 3-BLOCK (E, O, Z) ON T_6^3 (ZERO 12x12 PLAQUETTE HESSIAN IN Z!)", flush=True)
print("========================================================================================================", flush=True)

# Build exact Gaussian 3D-slab Hessian H = 2*I + curl^* curl on T_L^3 (L = 6 -> 648 scalar modes)
L = 6
def sid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
N = 3 * (L ** 3)
H = 2.0 * np.eye(N)
for x in range(L):
    for y in range(L):
        for z in range(L):
            for (a, b, c, d) in [
                (sid(x,y,z,0), sid(x+1,y,z,1), sid(x,y+1,z,0), sid(x,y,z,1)),
                (sid(x,y,z,0), sid(x+1,y,z,2), sid(x,y,z+1,0), sid(x,y,z,2)),
                (sid(x,y,z,1), sid(x,y+1,z,2), sid(x,y,z+1,1), sid(x,y,z,2)),
            ]:
                v = np.zeros(N); v[a]=1.; v[b]=1.; v[c]=-1.; v[d]=-1.
                H += np.outer(v, v)

idx_E = [sid(x,y,z,mu) for x in range(L) for y in range(L) for z in range(0,L,2) for mu in (0,1)]
idx_O = [sid(x,y,z,mu) for x in range(L) for y in range(L) for z in range(1,L,2) for mu in (0,1)]
idx_Z = [sid(x,y,z,2)  for x in range(L) for y in range(L) for z in range(L)]

HEE = H[np.ix_(idx_E, idx_E)]; HOO = H[np.ix_(idx_O, idx_O)]; HZZ = H[np.ix_(idx_Z, idx_Z)]
HEO = H[np.ix_(idx_E, idx_O)]; HEZ = H[np.ix_(idx_E, idx_Z)]; HOZ = H[np.ix_(idx_O, idx_Z)]

# Conditional mean sensitivity matrices: M_{A<-B} = -H_{AA}^{-1} H_{AB}
ME_O = -np.linalg.solve(HEE, HEO); ME_Z = -np.linalg.solve(HEE, HEZ)
MO_E = -np.linalg.solve(HOO, HEO.T); MO_Z = -np.linalg.solve(HOO, HOZ)
MZ_E = -np.linalg.solve(HZZ, HEZ.T); MZ_O = -np.linalg.solve(HZZ, HOZ.T)

def l1_norm(M): return float(np.max(np.sum(np.abs(M), axis=1)))  # max row sum = inf-norm on delta_x = L^1 Dobrushin!
def l2_norm(M): return float(np.linalg.svd(M, compute_uv=False)[0])

print("  [1A] Exact Block Diagonal Stiffness (lambda_min):", flush=True)
print("       lam_min(H_EE) = %.4f | lam_min(H_OO) = %.4f | lam_min(H_ZZ) = %.4f" % (
    np.linalg.eigvalsh(HEE)[0], np.linalg.eigvalsh(HOO)[0], np.linalg.eigvalsh(HZZ)[0]), flush=True)
print("  [1B] Exact 3-Block Interaction Norms (L^1 Dobrushin / L^2 Operator):", flush=True)
print("       E <- O: L1=%.4f, L2=%.4f | E <- Z: L1=%.4f, L2=%.4f | SUM_E: L1=%.4f" % (
    l1_norm(ME_O), l2_norm(ME_O), l1_norm(ME_Z), l2_norm(ME_Z), l1_norm(ME_O)+l1_norm(ME_Z)), flush=True)
print("       Z <- E: L1=%.4f, L2=%.4f | Z <- O: L1=%.4f, L2=%.4f | SUM_Z: L1=%.4f" % (
    l1_norm(MZ_E), l2_norm(MZ_E), l1_norm(MZ_O), l2_norm(MZ_O), l1_norm(MZ_E)+l1_norm(MZ_O)), flush=True)

# 3x3 scalar Dobrushin matrix of L^1 norms (if rho(D_3x3) < 1 -> WEIGHTED L^1 CONTRACTION!!):
D_L1 = np.array([
    [0.0, l1_norm(ME_O), l1_norm(ME_Z)],
    [l1_norm(MO_E), 0.0, l1_norm(MO_Z)],
    [l1_norm(MZ_E), l1_norm(MZ_O), 0.0],
])
D_L2 = np.array([
    [0.0, l2_norm(ME_O), l2_norm(ME_Z)],
    [l2_norm(MO_E), 0.0, l2_norm(MO_Z)],
    [l2_norm(MZ_E), l2_norm(MZ_O), 0.0],
])
# Also exact 3-block Gauss-Seidel update operator on full space!
# Order: E -> O -> Z
nE, nO, nZ = len(idx_E), len(idx_O), len(idx_Z)
def build_gs_step(nA, nB, nC, MA_B, MA_C, MB_A, MB_C, MC_A, MC_B):
    # Step 1: update A
    S1 = np.eye(nA + nB + nC)
    S1[:nA, :nA] = 0.0; S1[:nA, nA:nA+nB] = MA_B; S1[:nA, nA+nB:] = MA_C
    # Step 2: update B
    S2 = np.eye(nA + nB + nC)
    S2[nA:nA+nB, :nA] = MB_A; S2[nA:nA+nB, nA:nA+nB] = 0.0; S2[nA:nA+nB, nA+nB:] = MB_C
    # Step 3: update C
    S3 = np.eye(nA + nB + nC)
    S3[nA+nB:, :nA] = MC_A; S3[nA+nB:, nA:nA+nB] = MC_B; S3[nA+nB:, nA+nB:] = 0.0
    return S3 @ S2 @ S1

G_EOZ = build_gs_step(nE, nO, nZ, ME_O, ME_Z, MO_E, MO_Z, MZ_E, MZ_O)
print("\n  [1C] Exact Spectral Radius & Multi-Sweep Contraction of (E, O, Z) Block System:", flush=True)
print("       3x3 Scalar L1-Dobrushin matrix rho(D_L1) = %.4f (if < 1 => 1-STEP WEIGHTED W_1 CONTRACTION!!)" % max(abs(np.linalg.eigvals(D_L1))), flush=True)
print("       3x3 Scalar L2-Dobrushin matrix rho(D_L2) = %.4f (if < 1 => 1-STEP WEIGHTED L^2 CONTRACTION!!)" % max(abs(np.linalg.eigvals(D_L2))), flush=True)
# Check Otto-Reznikoff 3x3 matrix: A_ii = lam_min(H_ii), A_ij = -||H_ij||_2
OR_mat = np.array([
    [np.linalg.eigvalsh(HEE)[0], -l2_norm(HEO), -l2_norm(HEZ)],
    [-l2_norm(HEO), np.linalg.eigvalsh(HOO)[0], -l2_norm(HOZ)],
    [-l2_norm(HEZ), -l2_norm(HOZ), np.linalg.eigvalsh(HZZ)[0]],
])
print("       3x3 Otto-Reznikoff matrix eigvals        =", np.round(np.linalg.eigvalsh(OR_mat), 4), flush=True)
print("       EXACT 3-Block GS G_EOZ: rho=%.4f | ||G||_L2=%.4f | ||G||_L1=%.4f | ||G^2||_L1=%.4f | ||G^3||_L1=%.4f" % (
    max(abs(np.linalg.eigvals(G_EOZ))), l2_norm(G_EOZ), l1_norm(G_EOZ), l1_norm(G_EOZ @ G_EOZ), l1_norm(G_EOZ @ G_EOZ @ G_EOZ)), flush=True)

# ALSO check 2-BLOCK EVEN-ODD z-SLABS (Block 1 = even z-slabs of ALL (Q0,Q1,Q2_even?), wait:
# Block 1 = (Q0, Q1 at even z) + (Q2 at even z? No, Q2 connects z to z+1!):
# Check 2-BLOCK (A = ALL (Q0, Q1), B = ALL Q2) AND 2-BLOCK (Even z-layers of (Q0, Q1) vs Rest)!
idx_AB = idx_E + idx_O
HAB = H[np.ix_(idx_AB, idx_AB)]; HAB_Z = H[np.ix_(idx_AB, idx_Z)]
MAB_Z = -np.linalg.solve(HAB, HAB_Z); MZ_AB = -np.linalg.solve(HZZ, HAB_Z.T)
print("\n  [1D] Compare 2-Block (A=(Q0,Q1), Z=Q2) vs 3-Block (E, O, Z):", flush=True)
print("       A<-Z: L1=%.4f, L2=%.4f | Z<-A: L1=%.4f, L2=%.4f | prod L1=%.4f, L2=%.4f!" % (
    l1_norm(MAB_Z), l2_norm(MAB_Z), l1_norm(MZ_AB), l2_norm(MZ_AB),
    l1_norm(MAB_Z)*l1_norm(MZ_AB), l2_norm(MAB_Z)*l2_norm(MZ_AB)), flush=True)

# =============================================================================
# PART 2 [T]: EXACT NONLINEAR POINTWISE BAKRY-EMERY CEILING d_2^{max} OF:
#             (A) BLOCK E (2D LAYER WITH 4*phi LINK MASS + 1*phi xy-PLAQUETTES!)
#             (B) BLOCK Z (2D LAYER OF Q_2 WITH 2*phi LINK MASS + 4 2-BODY NEIGHBORS!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: NONLINEAR BAKRY-EMERY CEILING d_2^{max} OF BLOCK E (4*phi + 1*xy) & BLOCK Z (2*phi + 4-NBR)!", flush=True)
print("========================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
    u = y / s
    if pv < 1e-9:
        r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv * s); sec2 = 1.0 + t * t
        r = t / pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
    sr = math.sin(r); cr = math.cos(r)
    q = np.array([cr, sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64)
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = (sr*cr)/s; c0 = -(sr*sr)/s
    J = a0*P + b0*Pp + c0*ux
    ap = rpp; bp = ((cr*cr - sr*sr)*rp*s - sr*cr)/(s*s); cp = -(2.0*sr*cr*rp*s - sr*sr)/(s*s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p*np.einsum("k,j,i->kji", u, u, u)
          + (d1/s)*(np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp*np.einsum("kj,i->kji", np.eye(3), u)
          + cp*np.einsum("kj,i->kji", ux, u)
          + (c0/s)*np.einsum("kmj,mi->kji", _EPS3, Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*(cr/sr)*rp - rpp/rp
    fpp = -2.0/(s*s) + 2.0*(rp*rp)/(sr*sr) - 2.0*(cr/sr)*rpp - (rppp*rp - rpp*rpp)/(rp*rp)
    return q, J, G, fpp*P + (fp/s)*Pp

# Single 2D plaquette in Block E:
# In Block E (2D plane with 4*phi link mass & 1*phi xy-plaquettes):
# Each link touches ONLY 2 xy-plaquettes, so in the single-plaquette decomposition of the 2D plane,
# EACH LINK OF THE SINGLE 2D PLAQUETTE GETS (4/2) = 2.0 * phi_link (4x HIGHER THAN 0.5 IN FULL 3D M_12!!)!
# Wait: what about the external staple angle W_e^+ = Q_2(x) Q_0(z+1) Q_2(x+e_0)^dag?
# When ALL external links are in B(I, d_2), the external staple W_e^+ has r(W_e^+) <= 3*d_2,
# so the angle r(Q_e W_e^+) can be up to 4*d_2!
# CHECK THAT CAREFULLY (Track D honesty!!):
# On S^3, the Riemannian Hessian of phi_beta(r(Q_e W_e^+)) w.r.t. Q_e ALONE has eigenvalues:
#   radial: phi''(r) >= stiff * ... (positive until r ~ 2.0!),
#   transverse: phi'(r) * cot(r) (POSITIVE FOR ALL r < pi/2 = 1.5708, NEGATIVE FOR r > pi/2!!).
# SO let's test the EXACT single-plaquette Riemannian Hessian of Block E with:
#   - 2*phi(Q_e) (exact r <= d_2) + 1*phi(Q_e W^+) + 1*phi(Q_e W^-) (with WORST-CASE r(Q_e W^+-) <= 4*d_2!)
#   - + 1*phi(P_{xy}) (4-link 12x12 plaquette Hessian, each link getting half of its 2D mass -> 1*phi(Q_e) + 0.5*phi(Q_e W^+) + 0.5*phi(Q_e W^-)!)
# WAIT A SECOND! Don't forget the 2*phi(Q_e) is STILL at r <= d_2 (ALWAYS positive!), while W^+- can pull r(Q_e W^+-) up to 4*d_2!
print("  [2A] Exact Riemannian BE check of Block E (1 plaquette = 4 links, each getting 1*phi(Q) + 0.5*phi(Q W+) + 0.5*phi(Q W-) + 1*phi(P)):", flush=True)
bv = 10.0; stv = fc.exact_hk_stiff(bv)
for d2 in [0.25, 0.30, 0.35, 0.40, 0.45, 0.50]:
    # Worst-case single-link Hessian of 2*phi(Q) + phi(Q W+) + phi(Q W-) at r(Q) <= d2, r(Q W+-) <= 4*d2:
    # For phi_beta(r), min eigenvalue of s3_radial_hess(r) on [0, R_max] is at R_max (transverse phi'(r)*cot(r)):
    _, dp1, d2p1, _ = fc.exact_hk_phi_dphi_d2phi(bv, d2)
    lam_self = min(d2p1, dp1 * math.cos(d2) / math.sin(d2)) / stv
    r_ext = min(math.pi - 1e-4, 4.0 * d2)
    _, dpe, d2pe, _ = fc.exact_hk_phi_dphi_d2phi(bv, r_ext)
    lam_ext = min(d2pe, dpe * math.cos(r_ext) / math.sin(r_ext)) / stv
    # Total single-link Riemannian Hessian lower bound per link (full 2D plane): 2*lam_self + 2*lam_ext + 2/st (Ricci!)
    # Per single 2D plaquette (each link shared by 2 plaquettes -> divide by 2!): lam_self + lam_ext + 1/st!
    # Compare with worst negative eigenvalue of 12x12 plaquette Hessian H_12 at r_P <= 4*d2!
    # Construct worst aligned plaquette (Q1=Q2=exp(d2 e1), Q3=Q4=exp(-d2 e1)):
    qp = fc.qexp([d2, 0, 0]); qm = fc.qexp([-d2, 0, 0])
    H12_w = fc.exact_12x12_plaq_hess(qp, qp, qm, qm, bv, stiff=stv)
    ev_12 = float(np.linalg.eigvalsh(H12_w)[0]) / stv
    # Also random search for worst H_12 on B(0, d2)^4:
    for _ in range(30):
        xs = rng.normal(size=(4, 3)); xs = xs / np.linalg.norm(xs, axis=1, keepdims=True) * d2
        qs = [fc.qexp(xs[i]) for i in range(4)]
        ev_12 = min(ev_12, float(np.linalg.eigvalsh(fc.exact_12x12_plaq_hess(qs[0],qs[1],qs[2],qs[3],bv,stiff=stv))[0])/stv)
    tot_E_riem = (lam_self + lam_ext) + ev_12
    print("       d2=%.2f (4*d2=%.2f): lam_self=%+.3f, lam_ext(4d2)=%+.3f | min_ev(H12)=%+.3f | Block_E_Riem = %+.3f (incl Ricci=%+.3f)" % (
        d2, 4*d2, lam_self, lam_ext, ev_12, tot_E_riem, tot_E_riem + 1.0/stv), flush=True)

# ALSO CHECK BLOCK E WITH ACTUAL NON-TRIVIAL 1-LINE OBSERVATION:
# Wait! In Block E, the external staple W_e^+ = Q_2(x) Q_0(z+1) Q_2(x+e)^dag has r(W_e^+) <= 3*d2 ONLY IF Q_0, Q_2 are worst-case aligned!
# What if we ALSO check Block Z (2D Q_2-plane: 2*phi(Q_2) + sum_{4 nbrs} phi(Q_2 W_nbr Q_2'^dag))!
print("\n  [2B] Exact Riemannian BE check of Block Z (2D Q_2-plane: 2*phi(Q_2) + 4 nearest-neighbor 2-body links!):", flush=True)
print("       In Block Z, each 2-body term phi(Q_2(x) A Q_2(x+e)^dag) has ONLY 2 dynamic links (6x6 Hessian!!),", flush=True)
print("       and on a 2-body link (Q_a, Q_b), H_comm is ZERO because P = Q_a A Q_b^dag is a 2-point geodesic distance!!", flush=True)
for d2 in [0.25, 0.30, 0.35, 0.40, 0.45, 0.50]:
    _, dp1, d2p1, _ = fc.exact_hk_phi_dphi_d2phi(bv, d2)
    lam_self = min(d2p1, dp1 * math.cos(d2) / math.sin(d2)) / stv
    # For 2-body phi(Q_a A Q_b^dag) with r(Q_a A Q_b^dag) <= 4*d2:
    # Exact 6x6 Riemannian Hessian of f(d(Q_a, Q_b')) on S^3 x S^3:
    # Radial: f''(r) * (u_a - u_b)(u_a - u_b)^T (PSD if f''>=0!),
    # Transverse: f'(r) * [ cot(r) (I_a + I_b) - 2*csc(r) R_ab ] -> min eigenvalue = f'(r) * (cot(r) - csc(r)) = -f'(r) * tan(r/2)!!
    # CHECK THAT EXACT IDENTITY!! On S^3, d^2/dt^2 d(exp(t X), exp(t Y)) at distance r has transverse eigenvalues:
    #   symmetric (X=Y): 0 (exact isometry invariance!!),
    #   antisymmetric (X=-Y): 2 * f'(r) * cot(r/2) > 0 FOR ALL r < pi!!
    #   WAIT A SECOND!! IS THAT TRUE?! Let's verify numerically right here with exact_12x12_plaq_hess(Q_a, A, Q_b, I) restricted to (0, 2)!!
    qa = fc.qexp([d2, 0, 0]); qb = fc.qexp([-d2, 0, 0]); A = fc.qexp([2*d2, 0, 0])
    H12 = fc.exact_12x12_plaq_hess(qa, A, qb, fc.I4, bv, stiff=stv)
    H6 = H12[np.ix_([0,1,2, 6,7,8], [0,1,2, 6,7,8])]
    ev6 = float(np.linalg.eigvalsh(H6)[0]) / stv
    # Random search over (qa, qb in B(0,d2), A in B(0, 2*d2))!
    for _ in range(40):
        xa = rng.normal(size=3); xa = xa/np.linalg.norm(xa)*d2
        xb = rng.normal(size=3); xb = xb/np.linalg.norm(xb)*d2
        xA = rng.normal(size=3); xA = xA/np.linalg.norm(xA)*(2*d2)
        H12r = fc.exact_12x12_plaq_hess(fc.qexp(xa), fc.qexp(xA), fc.qexp(xb), fc.I4, bv, stiff=stv)
        ev6 = min(ev6, float(np.linalg.eigvalsh(H12r[np.ix_([0,1,2, 6,7,8], [0,1,2, 6,7,8])])[0])/stv)
    # Each Q_2 link touches 4 such 2-body bonds, so per bond each link gets (2/4) = 0.5 * lam_self!
    tot_Z_riem = 0.5 * lam_self + ev6
    print("       d2=%.2f (r_P<=%.2f): 0.5*lam_self=%+.4f | min_ev(6x6 2-body)=%+.4f | Block_Z_Riem = %+.4f (Ricci=%+.4f)" % (
        d2, 4*d2, 0.5*lam_self, ev6, tot_Z_riem, tot_Z_riem + 0.5/stv), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
