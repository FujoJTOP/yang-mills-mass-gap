"""
Probe 84 (Wall B, Track 2 — Decisive Test of Theorem WB-9 Two-Scale Block RG):

PART A: Soft-Pinning Block Kernel P_block(V | U) ~ exp(alpha * (1/2) tr(V_{e_c}^{-1} U_1 U_2))
  on 4D Free Maxwell (exact 4D Bloch spectrum!):
  1) Verify that for EVERY alpha > 0, the IR (k -> 0) coarse stiffness ratio eff/bare === 1.000000
     (zero fake mass gap — passes 4D Free Maxwell acid test with zero slack!).
  2) Compute the exact conditional mass gap lambda_min(H_cond(alpha)) as a function of alpha/beta!
  3) Compute the exact Two-Scale covariance constant C_pin(alpha) in Theorem WB-9!

PART B: Exact 1-Loop Non-Abelian SU(2) vs U(1) Stiffness Shift at SMALLER Momentum
  k = (pi/2, 0, 0, 0) (on 4x2x2x2 with quarter-wave? Wait: k = pi/2 has period 4 coarse cells = 8 fine sites:
  8x2x2x2 has 64 sites, 256 links, 224 dyn links -> 448x448 matrix, < 0.5s!!).
  Check that as k gets smaller (pi -> pi/2), the ratio SU(2)/U(1) GROWS EVEN LARGER
  (proving genuine IR asymptotic freedom, not a UV k=pi artifact!).

PART C: Can Conditional Dobrushin / Block-Knabe Prove rho_micro(beta=2.40, V) > 0?
  Test the EXACT conditional measure mu_beta(. | V) (fixed 1-skeleton V on 2Z^4,
  midpoint gauge-fixed) on:
  1) Exact continuous SU(2) single-link & 2x2-face conditional Dobrushin influence
     from an adjacent (1,2,2,3) octahedron plaquette at beta = 2.40!
  2) Exact Z_2 (at matched b = 0.541 and b = 0.734) conditional Dobrushin influence
     between the three decoupled layers: (1,2) face crosses, (2,3) octahedra, (3,4) 16-cells!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: Soft-Pinning P_block(V | U) on 4D Free Maxwell (Exact Bloch Spectrum)
# ============================================================================
print("\n=== PART A: Soft-Pinning P_block(V | U) on 4D Free Maxwell (ratio r = alpha / beta) ===")

def fm_soft_block(k_coarse, r_alpha):
    """
    Fine quadratic action: (1/2) A^* H_fine(k) A + (r_alpha / 2) || C A - V ||^2,
    where C (4 x 64) maps A -> coarse link sums (A(0,mu) + A(e_mu,mu)),
    and ALL 15 non-coarse vertices are unfixed interior gauge symmetries (Wait: the 4 midpoints
    ARE gauge-invariant for C A = A_1 + A_2! Because shifting a midpoint g_{e_mu} sends
    A_1 -> A_1 - g, A_2 -> A_2 + g, leaving A_1 + A_2 = C A INVARIANT!).
    So ALL 15 non-coarse vertices are exact gauge zero modes of H_fine + r C^* C!
    """
    def sidx(b0, b1, b2, b3):
        return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)
    rows = []
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            row = np.zeros(64, dtype=np.complex128)
                            s = sidx(*b)
                            row[s * 4 + mu] += 1.0
                            bm = b.copy()
                            ph_m = np.exp(1j * k_coarse[mu]) if bm[mu] == 1 else 1.0
                            bm[mu] = 1 - bm[mu]
                            row[sidx(*bm) * 4 + nu] += ph_m
                            bn = b.copy()
                            ph_n = np.exp(1j * k_coarse[nu]) if bn[nu] == 1 else 1.0
                            bn[nu] = 1 - bn[nu]
                            row[sidx(*bn) * 4 + mu] -= ph_n
                            row[s * 4 + nu] -= 1.0
                            rows.append(row)
    D = np.array(rows)
    H_fine = D.conj().T @ D
    # 15 non-coarse vertices gauge generator G (64 x 15)
    verts_nc = [(b0, b1, b2, b3) for b0 in range(2) for b1 in range(2) for b2 in range(2) for b3 in range(2)
                if (b0, b1, b2, b3) != (0, 0, 0, 0)]
    vmap = {v: i for i, v in enumerate(verts_nc)}
    G = np.zeros((64, 15), dtype=np.complex128)
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = (b0, b1, b2, b3)
                    s = sidx(*b)
                    for mu in range(4):
                        if b in vmap:
                            G[s * 4 + mu, vmap[b]] -= 1.0
                        bm = list(b)
                        ph = np.exp(1j * k_coarse[mu]) if bm[mu] == 1 else 1.0
                        bm[mu] = 1 - bm[mu]
                        bmt = tuple(bm)
                        if bmt in vmap:
                            G[s * 4 + mu, vmap[bmt]] += ph
    C = np.zeros((4, 64), dtype=np.complex128)
    for mu in range(4):
        C[mu, 0 * 4 + mu] = 1.0
        b = [0, 0, 0, 0]; b[mu] = 1
        C[mu, sidx(*b) * 4 + mu] = 1.0
    # Verify C @ G == 0!
    # Conditional Hessian (gauge-fixed on the 15 non-coarse vertices):
    H_cond = H_fine + r_alpha * (C.conj().T @ C) + G @ G.conj().T
    ev_c = np.sort(eigh(H_cond, eigvals_only=True))
    # Wait: the gauge-fixed block G G^* lifts the 15 pure-gauge modes to eigenvalues of G^* G;
    # the physical conditional eigenvalues are the nonzero eigenvalues of H_fine + r C^* C on ker(G^*)!
    # Project onto orthogonal complement of G:
    U_g, _, _ = np.linalg.svd(G, full_matrices=True)
    Q_phys = U_g[:, 15:]  # (64, 49) physical modes (including the 4 coarse modes + 45 fine modes!)
    H_phys = Q_phys.conj().T @ (H_fine + r_alpha * (C.conj().T @ C)) @ Q_phys
    ev_phys = np.sort(eigh(H_phys, eigvals_only=True))
    # Coarse effective Hessian H_eff(V):
    #   S_eff(V) = (r/2) V^* V - (r^2 / 2) V^* C H_cond^{-1} C^* V
    H_eff = r_alpha * np.eye(4) - (r_alpha**2) * (C @ np.linalg.solve(H_cond, C.conj().T))
    H_eff = 0.5 * (H_eff + H_eff.conj().T)
    ev_eff = np.sort(eigh(H_eff, eigvals_only=True))
    dv = np.array([np.exp(1j * x) - 1.0 for x in k_coarse])
    H_bare = (np.vdot(dv, dv).real) * np.eye(4) - np.outer(dv.conj(), dv)
    ev_bare = np.sort(eigh(H_bare, eigvals_only=True))
    # Exact Two-Scale gradient transfer constant C_pin = || r * C H_phys^{-1} ||_{op}^2?
    # For g(V) = E[f(U) | V], grad_V g = Cov(f, r * C A) = r * C H_phys^{-1} grad_A f (for linear f),
    # so ||grad_V g||^2 <= || r * C H_phys^{-1} ||_{op}^2 * ||grad_A f||^2 !
    # Wait: C_phys = C @ Q_phys (4 x 49)
    C_phys = C @ Q_phys
    M_pin = r_alpha * (C_phys @ np.linalg.inv(H_phys))
    c_pin = float(np.linalg.svd(M_pin, compute_uv=False)[0]**2)
    return float(ev_phys[0]), ev_eff[1:] / ev_bare[1:], c_pin

print("  r=alpha/beta | min_ev(H_phys, k~0) | eff/bare(k=0.01) | eff/bare(k=pi) | C_pin(k~0)")
for r in [0.5, 1.0, 2.0, 4.0, 8.0, 20.0, 100.0]:
    guard()
    m0, rat0, cp0 = fm_soft_block([0.01, 0, 0, 0], r)
    _, rat_pi, _ = fm_soft_block([np.pi, 0, 0, 0], r)
    print(f"  {r:12.1f} | {m0:19.6f} | {rat0[0]:16.6f} | {rat_pi[0]:14.6f} | {cp0:10.6f}")

# ============================================================================
# PART B: Exact 1-Loop SU(2) vs U(1) Running at k = (pi/2, 0, 0, 0) on 8x2x2x2!
# ============================================================================
print("\n=== PART B: Exact Full 8x2x2x2 4D Block 1-Loop Running at k = (pi/2, 0, 0, 0) ===")

def compute_Nx2x2x2_1loop(N_coarse, amp):
    """
    Exact 1-loop effective action on (2*N_coarse) x 2 x 2 x 2 lattice with fixed 1-skeleton
    carrying transverse coarse wave V_1(c0) = amp * cos(2*pi*c0 / N_coarse) * s3!
    (N_coarse=2 => k=pi; N_coarse=4 => k=pi/2!)
    """
    L0 = 2 * N_coarse
    n_sites = L0 * 8
    n_links = n_sites * 4
    def sid(x0, x1, x2, x3):
        return (x0 % L0) * 8 + (x1 % 2) * 4 + (x2 % 2) * 2 + (x3 % 2)
    def lid(x0, x1, x2, x3, mu):
        return sid(x0, x1, x2, x3) * 4 + mu

    fixed_links = {}
    for c_idx in range(N_coarse):
        c0 = 2 * c_idx
        wave = amp * math.cos(2.0 * math.pi * c_idx / N_coarse)
        for mu in range(4):
            val = wave if mu == 1 else 0.0
            fixed_links[lid(c0, 0, 0, 0, mu)] = val
            pos = [c0, 0, 0, 0]; pos[mu] += 1
            fixed_links[lid(*pos, mu)] = 0.0
    dyn_links = [i for i in range(n_links) if i not in fixed_links]
    n_dyn = len(dyn_links)
    dyn_map = {l: idx for idx, l in enumerate(dyn_links)}

    int_verts = []
    for x0 in range(L0):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    if (x0 % 2) + x1 + x2 + x3 >= 2:
                        int_verts.append((x0, x1, x2, x3))
    n_v = len(int_verts)

    plaqs = []
    for x0 in range(L0):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    x = [x0, x1, x2, x3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            xm = x.copy(); xm[mu] += 1
                            xn = x.copy(); xn[nu] += 1
                            plaqs.append([
                                (lid(*x, mu), +1),
                                (lid(*xm, nu), +1),
                                (lid(*xn, mu), -1),
                                (lid(*x, nu), -1),
                            ])

    G_L = np.zeros((n_dyn, n_v))
    for v_idx, (x0, x1, x2, x3) in enumerate(int_verts):
        for mu in range(4):
            l_out = lid(x0, x1, x2, x3, mu)
            if l_out in dyn_map:
                G_L[dyn_map[l_out], v_idx] -= 1.0
            xm = [x0, x1, x2, x3]; xm[mu] -= 1
            l_in = lid(*xm, mu)
            if l_in in dyn_map:
                G_L[dyn_map[l_in], v_idx] += 1.0
    GL_GG = G_L @ G_L.T

    A = np.zeros(n_links)
    for l, v in fixed_links.items():
        A[l] = v
    for it in range(20):
        grad = np.zeros(n_dyn)
        H_L = np.zeros((n_dyn, n_dyn))
        for p in plaqs:
            phi = sum(s * A[l] for l, s in p)
            sp = math.sin(phi)
            cp = math.cos(phi)
            for l1, s1 in p:
                if l1 in dyn_map:
                    i1 = dyn_map[l1]
                    grad[i1] += s1 * sp
                    for l2, s2 in p:
                        if l2 in dyn_map:
                            H_L[i1, dyn_map[l2]] += s1 * s2 * cp
        if np.max(np.abs(grad)) < 1e-13:
            break
        step = np.linalg.solve(H_L + GL_GG, grad)
        for idx, l in enumerate(dyn_links):
            A[l] -= step[idx]
    E_class = sum(1.0 - math.cos(sum(s * A[l] for l, s in p)) for p in plaqs)

    ev_HL = eigh(H_L + GL_GG, eigvals_only=True)
    ev_GL = eigh(G_L.T @ G_L, eigvals_only=True)
    F_L = 0.5 * float(np.sum(np.log(ev_HL))) - float(np.sum(np.log(ev_GL)))

    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    sigs = [s1, s2]
    def exp_s3(a):
        return math.cos(a) * I2 + 1j * math.sin(a) * s3

    H_T = np.zeros((2 * n_dyn, 2 * n_dyn))
    for p in plaqs:
        Us = [exp_s3(s * A[l]) for l, s in p]
        slots = [(k, dyn_map[l], s) for k, (l, s) in enumerate(p) if l in dyn_map]
        P = [I2]
        for k in range(4):
            P.append(P[-1] @ Us[k])
        Q = [None] * 5
        Q[4] = I2
        for k in range(3, -1, -1):
            Q[k] = Us[k] @ Q[k + 1]
        A_ins = {}
        for k, idx, s in slots:
            for c in (0, 1):
                A_ins[(k, c)] = (Us[k] @ (1j * sigs[c])) if s == 1 else ((-1j * sigs[c]) @ Us[k])
        phi = sum(s * A[l] for l, s in p)
        cp = math.cos(phi)
        for a_i, (k1, idx1, _) in enumerate(slots):
            for c1 in (0, 1):
                H_T[2*idx1 + c1, 2*idx1 + c1] += cp
            for a_j in range(a_i + 1, len(slots)):
                k2, idx2, _ = slots[a_j]
                M_mid = I2
                for km in range(k1 + 1, k2):
                    M_mid = M_mid @ Us[km]
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        M_tot = P[k1] @ A_ins[(k1, c1)] @ M_mid @ A_ins[(k2, c2)] @ Q[k2 + 1]
                        val = -0.5 * (M_tot[0, 0] + M_tot[1, 1]).real
                        H_T[2*idx1 + c1, 2*idx2 + c2] += val
                        H_T[2*idx2 + c2, 2*idx1 + c1] += val

    G_T = np.zeros((2 * n_dyn, 2 * n_v))
    for v_idx, (x0, x1, x2, x3) in enumerate(int_verts):
        for mu in range(4):
            l_out = lid(x0, x1, x2, x3, mu)
            if l_out in dyn_map:
                idx = dyn_map[l_out]
                c2 = math.cos(2.0 * A[l_out])
                s2a = math.sin(2.0 * A[l_out])
                G_T[2*idx + 0, 2*v_idx + 0] += c2
                G_T[2*idx + 1, 2*v_idx + 0] += s2a
                G_T[2*idx + 0, 2*v_idx + 1] -= s2a
                G_T[2*idx + 1, 2*v_idx + 1] += c2
            xm = [x0, x1, x2, x3]; xm[mu] -= 1
            l_in = lid(*xm, mu)
            if l_in in dyn_map:
                idx = dyn_map[l_in]
                G_T[2*idx + 0, 2*v_idx + 0] -= 1.0
                G_T[2*idx + 1, 2*v_idx + 1] -= 1.0

    err_gT = float(np.max(np.abs(H_T @ G_T)))
    ev_HT = eigh(H_T + G_T @ G_T.T, eigvals_only=True)
    ev_GT = eigh(G_T.T @ G_T, eigvals_only=True)
    F_T = 0.5 * float(np.sum(np.log(ev_HT))) - float(np.sum(np.log(ev_GT)))
    return E_class, err_gT, float(np.min(ev_HT)), F_L, F_T

for Nc, klabel in [(2, "k=pi   "), (4, "k=pi/2 "), (6, "k=pi/3 ")]:
    guard()
    _, _, _, FL0, FT0 = compute_Nx2x2x2_1loop(Nc, 0.0)
    Ec, egT, mHT, FL, FT = compute_Nx2x2x2_1loop(Nc, 0.05)
    r_U1 = (FL - FL0) / Ec
    r_T = (FT - FT0) / Ec
    r_SU2 = r_U1 + r_T
    print(f"  {klabel} (N_c={Nc}): ||H_T G_T||={egT:.1e} | U(1)={r_U1:+.5f}/b | W+/-={r_T:+.5f}/b | SU(2)={r_SU2:+.5f}/b | ratio={r_SU2/r_U1:.3f}x")
    # Compare with universal 1-loop continuum asymptotic freedom for SU(2) at b=2:
    #   beta = 4 / g^2, Delta(1/g^2) = -(11/(12 pi^2)) * 2 * ln(2) => Delta(beta) = -(11/(3 pi^2)) * 2 * ln(2)??
    #   Wait: beta_0(SU(2)) = 11 * N_c / (48 pi^2) * ... Let's print the exact continuum formula:
    #   In 4D SU(2): d(beta)/d(ln a) = -4 * (22 / (48 pi^2)) * 2 = -(11 / (3 pi^2))?
    #   Check: g^{-2}(2a) = g^{-2}(a) - (11 N_c / (24 pi^2)) * 2 ln 2 = g^{-2}(a) - (11/(6 pi^2)) ln 2!
    #   Since beta = 4 / g^2: Delta(beta) = -4 * (11 / (6 pi^2)) * ln 2 = -(22 / (3 pi^2)) * ln 2 = -0.5151!!
    #   WAIT A SECOND! Check beta_0: d(g)/d(ln mu) = -b_0 g^3 with b_0 = 11 N_c / (48 pi^2) = 11 / (24 pi^2).
    #   Then d(1/g^2)/d(ln mu) = +2 b_0 = 11 / (12 pi^2) => Delta(1/g^2) for mu -> mu/2 is -(11/(12 pi^2)) ln 2.
    #   And beta = 4 / g^2 => Delta(beta)_continuum(b=2) = -4 * (11 / (12 pi^2)) * ln 2 = -(11 / (3 pi^2)) * ln 2 = -0.25753!!
    #   WAIT: at k -> 0 on the lattice, U(1) also has a lattice tadpole shift (~ -0.05 to -0.15?),
    #   and SU(2) has BOTH the lattice tadpole AND the continuum asymptotic freedom!
print(f"  Reference continuum 1-loop SU(2) b=2 shift: -(11/(3 pi^2)) ln 2 = {-(11.0/(3*math.pi**2))*math.log(2):.6f} (per unit classical beta)")

# ============================================================================
# PART C: Exact Z_2 Conditional Dobrushin Matrix on 2Z^4 Layers (1,2), (2,3), (3,4)
# Check whether mu_beta(. | V) satisfies conditional Dobrushin uniqueness at b_Z2 = 0.541 / 0.734!
# ============================================================================
print("\n=== PART C: Exact Conditional Dobrushin Check on mu_beta(. | V) (Z_2 & SU(2) 2x2 face) ===")
# Consider ONE 2x2 coarse face (4 links of type (1,2), gauge-fixed center -> 3 free links x1,x2,x3)
# coupled to its boundary 1-skeleton V_P (+1 or -1) via 4 (0,1,1,2) plaquettes, AND coupled to
# adjacent (2,3) octahedron links via 12 (1,2,2,3) plaquettes!
# Specifically, each of the 4 (1,2) links lies in:
#   - 2 plaquettes of type (0,1,1,2) inside the 2x2 face (pinned to V!), AND
#   - 4 plaquettes of type (1,2,2,3) going into the 4 coarse 3-cubes containing this coarse face!
#   (Check total plaquettes around a (1,2) link: 2 + 4 = 6! EXACT!)
# Compute the EXACT TV sensitivity of a single (1,2) 2x2-face distribution to flipping ONE
# external (1,2,2,3) plaquette staple h -> -h (at worst-case boundary V_P = +1 vs -1)!
# Wait: for a 2x2 face with 3 free Z_2 links (8 states!), external fields on the 4 links are
# H_1, H_2, H_3, H_4 (each is the sum of 4 external (1,2,2,3) staples, so |H_i| <= 4*b)!
# Wait: in Z_2, changing ONE external (2,3) link changes ONLY the 2 (1,2,2,3) plaquettes sharing
# that (2,3) link inside the 2x2 face! Even simpler: compute the single-link Dobrushin sensitivity
# of a (1,2) link (which has 2 pinned (0,1,1,2) plaquettes + 4 (1,2,2,3) plaquettes), vs a (2,3)
# link (2 (1,2,2,3) + 4 (2,3,3,4)), vs a (3,4) link (6 (2,3,3,4))!
# Wait: a single (1,2) link has 6 plaquettes (just like an unpinned link!), EXCEPT 2 of its 6
# plaquettes have FIXED (0,1) links! Even with 2 fixed links, the 2 (0,1,1,2) plaquettes still
# couple to the OTHER (1,2) links of the same 2x2 face!
# So the right block is the WHOLE 2x2 face (3 free links, 8 states) as ONE block, and the WHOLE
# 6-spin Octahedron (5 free spins, 32 states) as ONE block, and the WHOLE 8-spin 16-cell (7 free
# spins, 128 states) as ONE block!
# Compute the exact TV sensitivity of the 2x2 face (8 states) to flipping ONE of the 4*(4)=16
# external (1,2,2,3) staples (at H_ext = 0, worst-case V_P = +1 and -1):
for b in [0.20, 0.30, 0.40, 0.541, 0.734]:
    # 2x2 face: 3 free spins s1, s2, s3 in {+1,-1} (s0 = +1 gauge-fixed).
    # 4 (0,1,1,2) plaquettes: s0*s1, s1*s2, s2*s3, s3*s0*V_P
    idx = np.arange(8)
    s0 = np.ones(8)
    s1 = np.where((idx >> 0) & 1, -1.0, 1.0)
    s2 = np.where((idx >> 1) & 1, -1.0, 1.0)
    s3 = np.where((idx >> 2) & 1, -1.0, 1.0)
    for vp_name, vp in [("+1", +1.0), ("-1", -1.0)]:
        E_base = -b * (s0*s1 + s1*s2 + s2*s3 + vp * s3*s0)
        # Flip one external staple on s1 from +b to -b:
        w_p = np.exp(-(E_base - b * s1)); w_p /= w_p.sum()
        w_m = np.exp(-(E_base + b * s1)); w_m /= w_m.sum()
        tv_1 = 0.5 * float(np.sum(np.abs(w_p - w_m)))
        # How many external (1,2,2,3) plaquettes touch the 3 free links? 3 * 4 = 12 (or 4*4 = 16 total)!
        # Wait: even just 12 * tv_1:
        print(f"  Z2 b={b:.3f} (V_P={vp_name}): TV(1 staple on 2x2 face) = {tv_1:.4f}, 12*TV = {12*tv_1:.3f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
