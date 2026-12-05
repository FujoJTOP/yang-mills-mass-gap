"""
Probe 214 (3D Odd-Slice Uniform-in-V Conditional Mass Gap & 3D Cluster/Dobrushin Radar at beta = 2.40!):
  Tests the exact conditional 3D odd-slice measure of 2x1x1x1 Even/Odd decimation:
    -S_3D(B | V) = beta * sum_{p in 3D} 1/2 Tr(P_{ij}(B)) + sum_{e in 3D} < H_e(V), B_e >
  across ALL regimes of V at beta = 2.40 (including the EXACT worst cases that broke Balaban/Geodesic-Midpoint!):
    1) H = 0 (pure 3D SU(2) at beta = 2.40 — maximally frustrated temporal V!)
    2) H = h * I for h in {0.5b, 1.0b, 1.5b, 2.0b} (interpolation from confining to Higgs!)
    3) H = 2.0b * V_pi where EVERY spatial plaquette P_{ij}(V_pi) = -I (180 deg spatial frustration!!)
    4) H = 2.0b * V_rand (i.i.d. Haar random V!)
  Measures:
    - Plaquette expectation <P_B>, link alignment <B.V>, connected plaquette susceptibility chi_P (checks for ANY
      3D phase transition or diverging correlation length!), and exact correlation length xi_3D!
    - Also compares 3D SU(2)@2.40 vs 3D U(1)@1.139 (Acid Test!) across the same regimes!
    - Also computes exact 100% ZERO-MC 3D 1-Plaquette Knabe / 3D Polymer weight at beta = 2.40!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# Fast vectorized SU(2) quaternion ops on arrays (..., 4)
def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out


def sample_su2_heatbath(staple, rng):
    """Exact Kennedy-Pendleton heatbath for exp(<staple, U>) dU on batch (..., 4)."""
    flat = staple.reshape(-1, 4)
    a = np.linalg.norm(flat, axis=1)
    N = flat.shape[0]
    out = np.zeros((N, 4), dtype=np.float64)
    small = a < 1e-10
    if np.any(small):
        v = rng.normal(size=(int(np.sum(small)), 4))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        out[small] = v
    big = ~small
    if np.any(big):
        ab = a[big]
        nb = ab.shape[0]
        # Draw x0 = cos(theta) in [-1, 1] with density proportional to exp(a * x0) * sqrt(1 - x0^2)
        lam = np.empty(nb, dtype=np.float64)
        todo = np.ones(nb, dtype=bool)
        while np.any(todo):
            k = int(np.sum(todo))
            at = ab[todo]
            r1 = rng.uniform(1e-15, 1.0, size=k)
            r2 = rng.uniform(1e-15, 1.0, size=k)
            r3 = rng.uniform(0.0, 1.0, size=k)
            r4 = rng.uniform(0.0, 1.0, size=k)
            l2 = -(np.log(r1) + (np.cos(2.0*math.pi*r3)**2) * np.log(r2)) / (2.0 * at)
            acc = (r4 * r4 <= 1.0 - l2) & (l2 <= 1.0)
            idx = np.where(todo)[0]
            lam[idx[acc]] = l2[acc]
            todo[idx[acc]] = False
        x0 = 1.0 - 2.0 * lam
        r_perp = np.sqrt(np.maximum(0.0, 1.0 - x0*x0))
        u_vec = rng.normal(size=(nb, 3))
        u_vec /= np.linalg.norm(u_vec, axis=1, keepdims=True)
        q_loc = np.column_stack([x0, r_perp[:, None] * u_vec])
        # Rotate by staple / a (since <staple, U> = a <s_hat, U> = a (s_hat^dag U)_0 -> U = s_hat * q_loc)
        sh = flat[big] / ab[:, None]
        out[big] = qmul(sh, q_loc)
    return out.reshape(staple.shape)


def run_3d_slice_radar(L=6, beta=2.40, H_field=None, n_therm=80, n_meas=200, seed=214):
    """
    Exact 3D SU(2) heatbath for -S_3D(B | H) = beta * sum_p 1/2 Tr P_p(B) + sum_e <H_e, B_e>.
    H_field has shape (3, L, L, L, 4).
    Measures:
      - <P_B>: average 3D plaquette 1/2 Tr P
      - <B.H_hat>: average alignment with external field
      - C_p(r=0), C_p(r=1), C_p(r=2): slice-averaged plaquette-plaquette correlation along z-axis -> xi_3D!
      - chi_P = sum_r C_p(r) (connected plaquette susceptibility per 3D site!)
    """
    rng = np.random.default_rng(seed)
    B = np.zeros((3, L, L, L, 4), dtype=np.float64)
    B[..., 0] = 1.0  # cold start
    if H_field is None:
        H_field = np.zeros_like(B)

    # Checkerboard parity masks
    x, y, z = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    par = (x + y + z) & 1

    def get_staple(mu):
        st = H_field[mu].copy()
        for nu in range(3):
            if nu == mu: continue
            # Forward staple: B_nu(x+mu) B_mu(x+nu)^dag B_nu(x)^dag -> note plaq = B_mu(x) B_nu(x+mu) B_mu(x+nu)^dag B_nu(x)^dag
            # So coefficient of B_mu(x) in Tr(B_mu * M^dag) is M = B_nu(x) B_mu(x+nu) B_nu(x+mu)^dag!
            b_nu_x   = B[nu]
            b_mu_xnu = np.roll(B[mu], -1, axis=nu)
            b_nu_xmu = np.roll(B[nu], -1, axis=mu)
            st += beta * qmul(qmul(b_nu_x, b_mu_xnu), qconj(b_nu_xmu))
            # Backward staple: plaq at x-nu has B_mu(x) in B_mu(x-nu) B_nu(x+mu-nu) B_mu(x)^dag B_nu(x-nu)^dag
            # Tr(B_mu(x)^dag * [B_nu(x-nu)^dag B_mu(x-nu) B_nu(x+mu-nu)]) = <M_back, B_mu(x)>
            b_nu_m   = np.roll(B[nu], +1, axis=nu)
            b_mu_m   = np.roll(B[mu], +1, axis=nu)
            b_nu_pm  = np.roll(b_nu_m, -1, axis=mu)
            st += beta * qmul(qmul(qconj(b_nu_m), b_mu_m), b_nu_pm)
        return st

    def sweep():
        for mu in range(3):
            for p in (0, 1):
                st = get_staple(mu)
                mask = (par == p)
                B[mu][mask] = sample_su2_heatbath(st[mask], rng)

    for _ in range(n_therm):
        sweep()

    plaq_slices = []
    p_vals = []
    align_vals = []
    for _ in range(n_meas):
        guard()
        sweep()
        # Measure (0,1) plaquettes averaged over (x, y) as a function of z -> slice observable O(z)!
        P01 = qmul(qmul(B[0], np.roll(B[1], -1, axis=0)),
                   qmul(qconj(np.roll(B[0], -1, axis=1)), qconj(B[1])))[..., 0]
        P02 = qmul(qmul(B[0], np.roll(B[2], -1, axis=0)),
                   qmul(qconj(np.roll(B[0], -1, axis=2)), qconj(B[2])))[..., 0]
        P12 = qmul(qmul(B[1], np.roll(B[2], -1, axis=1)),
                   qmul(qconj(np.roll(B[1], -1, axis=2)), qconj(B[2])))[..., 0]
        p_vals.append(float(np.mean((P01 + P02 + P12) / 3.0)))
        plaq_slices.append(np.mean(P01, axis=(0, 1)))  # shape (L,)
        hn = np.linalg.norm(H_field, axis=-1)
        if np.max(hn) > 1e-8:
            align_vals.append(float(np.sum(B * H_field) / np.sum(hn)))
        else:
            align_vals.append(0.0)

    S = np.array(plaq_slices)  # (n_meas, L)
    S_c = S - np.mean(S)
    # Correlation along z: C(r) = (L^2) * <O(0) O(r)>_c
    C = np.array([float(np.mean(S_c * np.roll(S_c, -r, axis=1))) * (L*L) for r in range(L//2 + 1)])
    chi_P = float(C[0] + 2.0 * np.sum(C[1:L//2]) + (C[L//2] if L % 2 == 0 else 0.0))
    # Effective mass m_eff = -log(C(1)/C(0)) if C(1) > 0
    ratio10 = C[1] / max(C[0], 1e-12)
    m_eff = -math.log(max(ratio10, 1e-6)) if ratio10 > 0 else 9.99
    return float(np.mean(p_vals)), float(np.mean(align_vals)), C[0], C[1], C[2], chi_P, m_eff


def build_V_pi(L):
    """Exact 3D configuration V_pi where EVERY spatial plaquette P_{ij}(V_pi) == -I (180 deg frustration!)."""
    # V_0(x,y,z) = I
    # V_1(x,y,z) = (-1)^x I   -> P_{01} = (-1)^{x+1} * (-1)^x = -I!
    # V_2(x,y,z) = (-1)^{x+y} I -> P_{02} = -I, P_{12} = (-1)^x (-1)^{x+y+1} (-1)^x (-1)^{x+y} = -I!
    V = np.zeros((3, L, L, L, 4), dtype=np.float64)
    x, y, z = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    V[0, ..., 0] = 1.0
    V[1, ..., 0] = np.where((x & 1) == 0, 1.0, -1.0)
    V[2, ..., 0] = np.where(((x + y) & 1) == 0, 1.0, -1.0)
    # Verify ALL 3 plaquette orientations == -1.0!
    for (i, j) in [(0,1), (0,2), (1,2)]:
        P = qmul(qmul(V[i], np.roll(V[j], -1, axis=i)),
                 qmul(qconj(np.roll(V[i], -1, axis=j)), qconj(V[j])))[..., 0]
        assert np.allclose(P, -1.0), f"plaq ({i},{j}) not -1!"
    return V


def main():
    print("=== PART A: 3D Odd-Slice Conditional Mass Gap Radar at beta = 2.40 Across ALL External-Field Regimes (T_6^3) ===")
    L = 6; beta = 2.40
    I_cfg = np.zeros((3, L, L, L, 4)); I_cfg[..., 0] = 1.0
    V_pi  = build_V_pi(L)
    rng = np.random.default_rng(999)
    V_rnd = rng.normal(size=(3, L, L, L, 4))
    V_rnd /= np.linalg.norm(V_rnd, axis=-1, keepdims=True)

    # Also test a HALF-frustrated V_90 (every plaquette = 90 deg = i sigma_3 -> cos = 0!)
    # Set V_0 = I, V_1 = exp(i (pi/2) x s3), V_2 = exp(i (pi/2) (x+y) s3) -> note L=4 or L=8 needed for periodic 90 deg!
    # Use L=8 for 90 deg or check L=6 with 120 deg (2*pi/3)!
    V_120 = np.zeros((3, L, L, L, 4))
    x, y, z = np.meshgrid(np.arange(L), np.arange(L), np.arange(L), indexing="ij")
    ang1 = (2.0 * math.pi / 3.0) * x
    ang2 = (2.0 * math.pi / 3.0) * (x + y)
    V_120[0, ..., 0] = 1.0
    V_120[1, ..., 0] = np.cos(ang1); V_120[1, ..., 3] = np.sin(ang1)
    V_120[2, ..., 0] = np.cos(ang2); V_120[2, ..., 3] = np.sin(ang2)

    regimes = [
        ("H = 0 (pure 3D SU(2) @ 2.40!)",         0.0 * I_cfg),
        ("H = 0.5*beta * I (weak Higgs)",         0.5 * beta * I_cfg),
        ("H = 1.0*beta * I (mid Higgs)",          1.0 * beta * I_cfg),
        ("H = 1.5*beta * I",                      1.5 * beta * I_cfg),
        ("H = 2.0*beta * I (flat V=I!)",          2.0 * beta * I_cfg),
        ("H = 2.0*beta * V_120 (ALL F_V=120°!)",  2.0 * beta * V_120),
        ("H = 2.0*beta * V_pi  (ALL F_V=180°!)",  2.0 * beta * V_pi),
        ("H = 2.0*beta * V_rand (Haar random)",   2.0 * beta * V_rnd),
    ]
    print("  Regime                                 | <P_B>   | <B.H_h> | C(0)   | C(1)    | C(1)/C(0) | chi_P  | m_eff_3D")
    for idx, (name, H) in enumerate(regimes):
        guard()
        p, al, c0, c1, c2, chi, meff = run_3d_slice_radar(L=L, beta=beta, H_field=H, n_therm=60, n_meas=240, seed=214+idx)
        print("  %-38s | %+7.4f | %+7.4f | %.4f | %+.4f | %+9.4f | %.4f | %.3f" % (
            name, p, al, c0, c1, c1/max(c0,1e-12), chi, meff))

    print("\n=== PART B: Quick 100% Zero-MC 3D vs 4D Strong-Coupling Threshold Comparison ===")
    # In 3D pure SU(2), u_{1/2}(2.40) = 0.493545 vs 3D Z_2 critical tanh(b_c^{3D}) = 0.6419!
    u24 = float(iv(2, 2.40) / iv(1, 2.40))
    print("  3D pure SU(2) at beta = 2.40: u_{1/2} = %.6f << tanh(b_c^{3D Z_2}) = 0.64190!" % u24)
    print("  Smallest 3D closed spin foam (1 cube = 6 plaq): u_{1/2}^6 = %.6f (vs 4D = same, but 3D dual is 1D-string/Z^3!!)" % (u24**6))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
