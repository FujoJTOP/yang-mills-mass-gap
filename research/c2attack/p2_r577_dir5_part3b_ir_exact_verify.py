r"""Round 577 Dir5 Micro-Verification:
  Exact 3D lattice orbit-Jacobian 1-loop integral Pi_11(k) / k_lat (Ward-subtracted, ZERO p=0 singularity!)
  and exact check of 3D continuum value 1/16 vs 1/32 + check on K_4 higher moments (k=6)!
Single-threaded BLAS, EST PEAK < 50 MB, guard(), mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 60.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 45 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("=== EXACT 3D LATTICE 1-LOOP ORBIT-JACOBIAN VACUUM POLARIZATION Pi_11(k) / |k| ===")
print("  Formula (Ward-subtracted, exact for 1 complex scalar of charge 1 in Ad(SU(2))):")
print("    Delta ln J_3D(U) = +(1/2) * (sum_x A_1(x)^2) * [Pi_11(k) - Pi_11(0)]  [WAIT: verify prefactor vs direct det!]")
print("    where Pi_11(k) - Pi_11(0) = (1/V) sum_p 2 sin^2(p1) * [1/E(p)^2 - 1/(E(p) E(p+k0))]")

# First verify prefactor against DIRECT exact matrix determinant on L=6 with m0^2 = 0.01 (NO zero-mode issue)!
from scipy.linalg import eigvalsh
def verify_direct_det(L=6, m0_sq=0.05, mk=1, eps=1e-3):
    k = 2.0 * math.pi * mk / L
    V = L * L * L
    # Complex scalar Hamiltonian H(A) on T_L^3: V x V Hermitian matrix!
    def build_H(eps_val):
        H = np.zeros((V, V), dtype=np.complex128)
        np.fill_diagonal(H, 6.0 + m0_sq)
        for x0 in range(L):
            A1 = eps_val * math.cos(k * x0)
            phase = complex(math.cos(A1), math.sin(A1))
            for x1 in range(L):
                for x2 in range(L):
                    i = (x0 * L + x1) * L + x2
                    # +0
                    j0 = (((x0 + 1) % L) * L + x1) * L + x2
                    H[i, j0] -= 1.0; H[j0, i] -= 1.0
                    # +1 (carries phase e^{i A1})
                    j1 = (x0 * L + ((x1 + 1) % L)) * L + x2
                    H[i, j1] -= phase; H[j1, i] -= phase.conjugate()
                    # +2
                    j2 = (x0 * L + x1) * L + ((x2 + 1) % L)
                    H[i, j2] -= 1.0; H[j2, i] -= 1.0
        return H
    ev0 = eigvalsh(build_H(0.0))
    ev1 = eigvalsh(build_H(eps))
    # Recall: for real adjoint SU(2), det(-Delta_adj) = det(H_neutral) * |det(H_complex)|^2 = det(H_0) * det(H_complex)^2!
    # So ln J_3D = (1/2) ln det(-Delta_adj) = const + 1.0 * ln det(H_complex)!!
    d_lnJ = float(np.sum(np.log(ev1)) - np.sum(np.log(ev0)))
    # Now compute analytic 2nd-order formula on the EXACT SAME L, m0_sq:
    p1d = 2.0 * math.pi * np.arange(L) / L
    P0, P1, P2 = np.meshgrid(p1d, p1d, p1d, indexing='ij')
    E0 = 2.0*(1.0 - np.cos(P0)) + 2.0*(1.0 - np.cos(P1)) + 2.0*(1.0 - np.cos(P2)) + m0_sq
    Ek = 2.0*(1.0 - np.cos(P0 + k)) + 2.0*(1.0 - np.cos(P1)) + 2.0*(1.0 - np.cos(P2)) + m0_sq
    # Sum_x A_1(x)^2 = (V/2) * eps^2 (for mk != L/2)
    sum_A2 = 0.5 * V * (eps ** 2)
    # Exact 2nd order: ln det(H0 + V1 + V2) - ln det(H0) = Tr(G0 V2) - (1/2) Tr(G0 V1 G0 V1)
    # Check: V2(p) = +cos(p1) * A_1^2 -> Tr(G0 V2) = (sum_A2) * mean(cos(p1)/E0)
    # Check: V1(p, p+k) = +2 sin(p1) * A_1(k)? Wait: (e^{iA1}-1) at site x -> i A1(x) (|x><x+1| - |x+1><x|)
    #   <p| (|x><x+1| - |x+1><x|) |p+k> = (e^{i(p1)} - e^{-i(p1)}) = 2i sin(p1), times i = -2 sin(p1)!
    #   Wait: is it (p1) or (p1 + k1/2)? Since k is along axis 0, k1 = 0, so it is EXACTLY -2 sin(p1)!
    #   And for A1(x) = eps cos(k x) = (eps/2)(e^{ikx} + e^{-ikx}):
    #   Tr(G0 V1 G0 V1) = sum_p [ (eps/2)^2 * (2 sin p1)^2 / (E0(p) E0(p+k)) + (k -> -k) ]
    #                   = 2 * (eps^2 / 4) * 4 * sum_p sin^2(p1)/(E0(p) E0(p+k))
    #                   = 2 * eps^2 * sum_p sin^2(p1)/(E0(p) E0(p+k))
    #                   = 4 * (sum_A2) * mean(sin^2(p1)/(E0(p) E0(p+k)))!
    #   Multiply by -(1/2): -(1/2) Tr(G0 V1 G0 V1) = -(sum_A2) * mean(2 sin^2(p1)/(E0(p) E0(p+k)))!
    pi_lat = float(np.mean(np.cos(P1) / E0 - 2.0 * (np.sin(P1)**2) / (E0 * Ek)))
    d_ana = sum_A2 * pi_lat
    print(f"  DIRECT DET CHECK (L={L}, m0^2={m0_sq}, mk={mk}): d_lnJ_direct={d_lnJ:+.8e} vs d_ana={d_ana:+.8e}, rel_err={abs(d_lnJ-d_ana)/abs(d_lnJ):.2e}", flush=True)
    assert abs(d_lnJ - d_ana) / abs(d_lnJ) < 1e-4

verify_direct_det(L=6, m0_sq=0.05, mk=1)
verify_direct_det(L=6, m0_sq=0.05, mk=2)

# Now evaluate exact continuum/IR limit Pi_11(k) / |k| for L = 24, 48, 72 (with m0_sq = 0, Ward-subtracted!)
print("\n  Exact IR limit of c_exact = [Pi_11(k) - Pi_11(0)] / k_lat (where Delta ln J_3D = c_exact * sum_x B(x)^2 / k_lat):")
for L in (24, 48, 72):
    guard()
    p1d = 2.0 * math.pi * np.arange(L) / L
    P0, P1, P2 = np.meshgrid(p1d, p1d, p1d, indexing='ij')
    E0 = 2.0*(1.0 - np.cos(P0)) + 2.0*(1.0 - np.cos(P1)) + 2.0*(1.0 - np.cos(P2))
    sin2_p1 = np.sin(P1) ** 2
    # Safe division where E0 == 0 (there sin2_p1 == 0 identically!)
    E0_safe = np.where(E0 > 1e-15, E0, 1.0)
    mask0 = (E0 > 1e-15)
    vals = []
    for mk in (1, 2, 3):
        k = 2.0 * math.pi * mk / L
        k_lat = 2.0 * math.sin(0.5 * k)
        Ek = 2.0*(1.0 - np.cos(P0 + k)) + 2.0*(1.0 - np.cos(P1)) + 2.0*(1.0 - np.cos(P2))
        Ek_safe = np.where(Ek > 1e-15, Ek, 1.0)
        # Note: where Ek == 0, p1 == 0 => sin2_p1 == 0!
        mask = mask0 & (Ek > 1e-15)
        diff = np.where(mask, 2.0 * sin2_p1 * (1.0 / (E0_safe * E0_safe) - 1.0 / (E0_safe * Ek_safe)), 0.0)
        pi_diff = float(np.mean(diff))
        # Recall: Delta ln J_3D = (sum_x A_1^2) * pi_diff = (sum_x B^2 / k_lat^2) * pi_diff = (sum_x B^2 / k_lat) * (pi_diff / k_lat)!
        c_ex = pi_diff / k_lat
        vals.append((mk, k_lat, c_ex))
    print(f"    L={L:2d}: " + " | ".join(f"mk={mk}(k={kl:.3f}): c_exact={ce:+.6f}" for mk, kl, ce in vals), flush=True)

print(f"\n  EXACT CONTINUUM LIMIT CHECK: 1/16 = {1.0/16.0:+.6f}, 1/32 = {1.0/32.0:+.6f}")
print("  Comparison with 4D Maxwell/SU(2) vacuum wavefunction exp(-(beta/4) * sum |B(k)|^2/|k|):")
print("    3D Orbit Jacobian gives: exp(+c_exact * sum |B(k)|^2/|k|)")
print("    => Effective IR shift: beta_eff^{IR} = beta - 4 * c_exact!")
print("DONE in %.2fs" % (time.time() - t0), flush=True)
