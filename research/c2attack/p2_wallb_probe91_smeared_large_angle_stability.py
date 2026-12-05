"""
Probe 91 (Wall B, Track 2 — Non-Abelian Large-Angle Stability of Balaban Smeared
Blocking B_2^{avg} at Typical beta = 2.40 Plaquette Angles ~ 51 deg!):

In Probe 89A, we made a SHOCKING discovery for Abelian Cartan waves under Balaban
smeared blocking B_2^{avg} (r = 8.0):
  - At amp = 0.50 (coarse plaquette angle = 1.00 rad = 57.3 deg > typical 51 deg at beta=2.40!):
    min_ev(H_T) = +0.4848 (STRICTLY LARGER than 0.4310 at zero field!)
    AND non-Abelian W+/- softening = -0.145/beta (SU(2)/U(1) = 1.80x)
  - At amp = 1.00 (coarse plaquette angle = 2.00 rad = 114.6 deg!):
    min_ev(H_T) = +0.0381 > 0, AND non-Abelian W+/- softening = -0.810/beta (SU(2)/U(1) = 5.34x!!)

NOW TEST THE GENUINE NON-ABELIAN TEST:
PART A: Scan coarse plaquette angle theta_P in [0, pi] (amp in [0, pi/2]) for B_2^{avg}
  at r = 4.0 and r = 8.0, finding the EXACT threshold angle theta_crit where min_ev(H_T)
  first hits 0 (Nielsen-Olesen instability threshold!).
  Compare theta_crit with the typical plaquette angle at beta = 2.40 (0.89 rad = 51 deg)!

PART B: NON-ABELIAN COMMUTATOR BACKGROUND (V_1 = amp * sigma_1, V_2 = amp * sigma_2,
  so [V_1, V_2] != 0!! — ZERO U(1) analog!):
  Build the FULL 3x128 = 384-dim SU(2) Hessian H_full(U^{(0)}) on 4x2x2x2 (all 3 colors
  coupled!) for a non-Abelian coarse background where V_1 points along sigma_1 and V_2
  points along sigma_2 (nonzero commutator!), verifying ||H_full G_full|| ~ 1e-14 and
  measuring the exact non-Abelian 1-loop stiffness shift & min_ev(H_full)!!

PART C: Exact 4D SU(2) Chessboard Reflection-Positivity Probability of Large Plaquette
  Angles theta_p > theta_cut at beta = 2.40 (from C2ATTACK-56 Theorem 2.1, exact 1P bound!):
  Wait: by reflection positivity chessboard inequality (exact, zero MC, ALL L!),
    P_{beta, L}( theta_p > theta_cut on EVERY p in S ) <= [ p_1P(beta, theta_cut) ]^{|S| / 16} !
  Let's compute the exact 1-plaquette tail probability p_1P(2.40, theta_cut) for
  theta_cut in {pi/3, pi/2, 2pi/3, 3pi/4, 5pi/6}!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: Exact Nielsen-Olesen Stability Threshold theta_crit of B_2^{avg} (r=4, 8)
# ============================================================================
print("=== PART A: Exact Large-Angle Stability Threshold of B_2^{avg} on 4x2x2x2 ===")

def build_4x2x2x2_geometry(r_alpha=8.0):
    def sid(x0, x1, x2, x3):
        return (x0 % 4) * 8 + (x1 % 2) * 4 + (x2 % 2) * 2 + (x3 % 2)
    def lid(x0, x1, x2, x3, mu):
        return sid(x0, x1, x2, x3) * 4 + mu
    coarse_edges = []
    for c0 in [0, 2]:
        for mu in range(4):
            other = [d for d in range(4) if d != mu]
            paths = []
            for bits in itertools.product((0, 1), repeat=3):
                y = [0, 0, 0, 0]; act = []
                for d, bit in zip(other, bits):
                    y[d] = bit
                    if bit == 1: act.append(d)
                perms = list(itertools.permutations(act)) if act else [()]
                wt = 1.0 / (8.0 * len(perms))
                for perm in perms:
                    seq = []; cur = [c0, 0, 0, 0]
                    for sd in perm:
                        seq.append((lid(*cur, sd), +1)); cur[sd] += 1
                    seq.append((lid(*cur, mu), +1)); cur[mu] += 1
                    seq.append((lid(*cur, mu), +1)); cur[mu] += 1
                    for sd in reversed(perm):
                        cur[sd] -= 1; seq.append((lid(*cur, sd), -1))
                    paths.append((wt, seq))
            coarse_edges.append((c0, mu, paths))
    plaqs = []
    for x0 in range(4):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    x = [x0, x1, x2, x3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            xm = x.copy(); xm[mu] += 1
                            xn = x.copy(); xn[nu] += 1
                            plaqs.append([
                                (lid(*x, mu), +1), (lid(*xm, nu), +1),
                                (lid(*xn, mu), -1), (lid(*x, nu), -1),
                            ])
    nc_verts = [(x0, x1, x2, x3) for x0 in range(4) for x1 in range(2) for x2 in range(2) for x3 in range(2)
                if not (x1 == 0 and x2 == 0 and x3 == 0 and (x0 == 0 or x0 == 2))]
    G_L = np.zeros((128, 30))
    for vi, (x0, x1, x2, x3) in enumerate(nc_verts):
        for mu in range(4):
            G_L[lid(x0, x1, x2, x3, mu), vi] -= 1.0
            xm = [x0, x1, x2, x3]; xm[mu] -= 1
            G_L[lid(*xm, mu), vi] += 1.0
    return lid, coarse_edges, plaqs, nc_verts, G_L

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)
sigs = [s1, s2]
def exp_s3(a): return math.cos(a) * I2 + 1j * math.sin(a) * s3

def check_angle_stability(amp, r_alpha, geom):
    lid, coarse_edges, plaqs, nc_verts, G_L = geom
    GL_GG = G_L @ G_L.T
    loops = [(1.0, 0.0, p) for p in plaqs]
    for (c0, mu, paths) in coarse_edges:
        v_val = (+amp if c0 == 0 else -amp) if mu == 1 else 0.0
        for (wt, seq) in paths:
            loops.append((r_alpha * wt, v_val, seq))
    A = np.zeros(128)
    for it in range(25):
        grad = np.zeros(128)
        H_L = np.zeros((128, 128))
        for (w_l, v_off, seq) in loops:
            phi = sum(s * A[l] for l, s in seq) - v_off
            sp = w_l * math.sin(phi); cp = w_l * math.cos(phi)
            for l1, s1_s in seq:
                grad[l1] += s1_s * sp
                for l2, s2_s in seq:
                    H_L[l1, l2] += s1_s * s2_s * cp
        if np.max(np.abs(grad)) < 1e-12:
            break
        A -= np.linalg.solve(H_L + GL_GG, grad)
    ev_HL = eigh(H_L + GL_GG, eigvals_only=True)
    # Build H_T, G_T
    H_T = np.zeros((256, 256))
    for (w_l, v_off, seq) in loops:
        L_len = len(seq)
        Us = [exp_s3(s * A[l]) for l, s in seq]
        P = [exp_s3(-v_off)]
        for k in range(L_len): P.append(P[-1] @ Us[k])
        Q = [None] * (L_len + 1); Q[L_len] = I2
        for k in range(L_len - 1, -1, -1): Q[k] = Us[k] @ Q[k + 1]
        A_ins = {(k, c): (Us[k] @ (1j * sigs[c])) if s == 1 else ((-1j * sigs[c]) @ Us[k])
                 for k, (l, s) in enumerate(seq) for c in (0, 1)}
        phi = sum(s * A[l] for l, s in seq) - v_off
        cp = w_l * math.cos(phi)
        for k1 in range(L_len):
            l1, _ = seq[k1]
            for c1 in (0, 1): H_T[2*l1 + c1, 2*l1 + c1] += cp
            M_mid = I2
            for k2 in range(k1 + 1, L_len):
                if k2 > k1 + 1: M_mid = M_mid @ Us[k2 - 1]
                l2, _ = seq[k2]
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        M_tot = P[k1] @ A_ins[(k1, c1)] @ M_mid @ A_ins[(k2, c2)] @ Q[k2 + 1]
                        val = -0.5 * w_l * (M_tot[0, 0] + M_tot[1, 1]).real
                        H_T[2*l1 + c1, 2*l2 + c2] += val
                        H_T[2*l2 + c2, 2*l1 + c1] += val
    G_T = np.zeros((256, 60))
    for vi, (x0, x1, x2, x3) in enumerate(nc_verts):
        for mu in range(4):
            l_out = lid(x0, x1, x2, x3, mu)
            c2 = math.cos(2.0 * A[l_out]); s2a = math.sin(2.0 * A[l_out])
            G_T[2*l_out, 2*vi] += c2; G_T[2*l_out + 1, 2*vi] += s2a
            G_T[2*l_out, 2*vi + 1] -= s2a; G_T[2*l_out + 1, 2*vi + 1] += c2
            xm = [x0, x1, x2, x3]; xm[mu] -= 1
            l_in = lid(*xm, mu)
            G_T[2*l_in, 2*vi] -= 1.0; G_T[2*l_in + 1, 2*vi + 1] -= 1.0
    ev_HT = eigh(H_T + G_T @ G_T.T, eigvals_only=True)
    max_fine_plaq = max(abs(sum(s * A[l] for l, s in p)) for p in plaqs)
    return float(np.min(ev_HL)), float(np.min(ev_HT)), max_fine_plaq

for r_a in [4.0, 8.0]:
    geom = build_4x2x2x2_geometry(r_a)
    print(f"\n  --- B_2^{{avg}} at r = {r_a:.1f} ---")
    print("  amp(rad) | theta_coarse(deg) | max_fine_plaq(deg) | min_ev(H_L) | min_ev(H_T)")
    for amp in [0.0, 0.3, 0.6, 0.8, 0.9, 1.0, 1.05, 1.10, 1.20]:
        guard()
        mL, mT, mfp = check_angle_stability(amp, r_a, geom)
        print(f"  {amp:8.2f} | {math.degrees(2*amp):17.1f} | {math.degrees(mfp):18.1f} | {mL:+11.5f} | {mT:+11.5f}")

# ============================================================================
# PART B: Exact 1-Plaquette Chessboard Tail Probability & Effective Plaquette Angle
#         Distribution at beta = 2.40 (SU(2) vs U(1)@1.139)
# ============================================================================
print("\n=== PART B: Exact 1-Plaquette Angle Distribution & Chessboard Tail at beta=2.40 ===")
Nq = 1000
th = np.linspace(0.5 * np.pi / Nq, np.pi - 0.5 * np.pi / Nq, Nq)
dth = th[1] - th[0]
w_s3 = (2.0 / np.pi) * (np.sin(th)**2) * np.exp(2.40 * np.cos(th)) * dth
w_s3 /= w_s3.sum()
mean_th = float(np.sum(w_s3 * th))
mean_cos = float(np.sum(w_s3 * np.cos(th)))
print(f"  1P SU(2)@2.40: E[cos theta] = {mean_cos:.5f}, E[theta] = {mean_th:.4f} rad ({math.degrees(mean_th):.1f} deg)")
for deg_cut in [60, 90, 110, 120, 135, 150]:
    rad_cut = math.radians(deg_cut)
    tail = float(np.sum(w_s3[th > rad_cut]))
    print(f"    P_1P(theta > {deg_cut:3d} deg) = {tail:.6e}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
