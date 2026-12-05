"""
Probe 161: Landau-Gauge DeTurck-Zwanziger Curved-S^3 Symmetrized Jacobian Audit at beta = 2.40!

Follow-up to Probe 160's dramatic finding:
  - On 1 plaquette (Landau-balanced): DeTurck lifted 9 zero modes and kept 2.40 * min_ev + 2 = +7.00 at 45 deg,
    +5.19 at 60 deg, +3.30 at 75 deg, +1.40 at 90 deg!!
  - On T_2^4 (Probe 160B): UN-GAUGE-FIXED random links had nonzero omega_v != 0, creating spurious
    Ad_{U^dag} omega_u error terms; still +1.31 at sig=10 deg!

NOW TEST HONESTLY (ZERO MC, exact Landau-gauge projection + exact 4D torus T_2^4 & T_3^4):
  1. Project random SU(2) configs onto EXACT Lattice Landau Gauge (maximize sum_e Re Tr(U_e)/2 so omega_v === 0
     to < 1e-11 at EVERY vertex v!).
  2. Scan DeTurck coupling ratio gamma / beta in {0.5, 1.0, 1.5, 2.0, 3.0} at RMS_alp_p ~ 18, 30, 40, 45, 50 deg!
  3. ALSO test the **EXACT** Abelian constant-curvature / non-Abelian commutator background on T_2^4
     and check whether min_ev(J_DT) + 2/beta > 0 at beta = 2.40 (45 deg) AND check scaling at beta = 100!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def su2_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return np.eye(2, dtype=np.complex128) + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    return math.cos(th)*np.eye(2) + 1j*math.sin(th)*(v[0]*s1 + v[1]*s2 + v[2]*s3)/th


def su2_im_vec(U):
    return np.array([
        -0.5 * np.trace(1j * s1 @ U).real,
        -0.5 * np.trace(1j * s2 @ U).real,
        -0.5 * np.trace(1j * s3 @ U).real,
    ], dtype=np.float64)


def ad_su2(U, v):
    M = U @ (v[0]*s1 + v[1]*s2 + v[2]*s3) @ U.conj().T
    return np.array([
        0.5 * np.trace(s1 @ M).real,
        0.5 * np.trace(s2 @ M).real,
        0.5 * np.trace(s3 @ M).real,
    ], dtype=np.float64)


def su2_project(M):
    """Project 2x2 quaternion sum M = a0 I + i a.s onto SU(2) = M / sqrt(det M)."""
    a0 = 0.5 * np.trace(M).real
    a1 = -0.5 * np.trace(1j * s1 @ M).real
    a2 = -0.5 * np.trace(1j * s2 @ M).real
    a3 = -0.5 * np.trace(1j * s3 @ M).real
    nrm = math.sqrt(a0*a0 + a1*a1 + a2*a2 + a3*a3)
    if nrm < 1e-14:
        return np.eye(2, dtype=np.complex128)
    return (a0*np.eye(2) + 1j*(a1*s1 + a2*s2 + a3*s3)) / nrm


def landau_gauge_fix(n_verts, edges, Us, n_sweeps=250):
    """Maximize sum_e Re Tr(U_e)/2 by exact Los Alamos vertex sweeps so omega_v(U) = 0 to < 1e-11."""
    out_edges = [[] for _ in range(n_verts)]
    in_edges = [[] for _ in range(n_verts)]
    for ei, (u, v) in enumerate(edges):
        out_edges[u].append(ei)
        in_edges[v].append(ei)
    U = [u.copy() for u in Us]
    for sw in range(n_sweeps):
        guard()
        for v in range(n_verts):
            # Under U_e -> g_v U_e (out) and U_e -> U_e g_v^dag (in):
            # sum_{out} Re Tr(g_v U_e) + sum_{in} Re Tr(U_e g_v^dag) = Re Tr(g_v * [sum_{out} U_e + sum_{in} U_e^dag])!
            S = np.zeros((2, 2), dtype=np.complex128)
            for ei in out_edges[v]:
                S += U[ei]
            for ei in in_edges[v]:
                S += U[ei].conj().T
            g = su2_project(S).conj().T
            for ei in out_edges[v]:
                U[ei] = g @ U[ei]
            for ei in in_edges[v]:
                U[ei] = U[ei] @ g.conj().T
    # Check residual max |omega_v|
    max_om = 0.0
    for v in range(n_verts):
        acc = np.zeros(3)
        for ei in out_edges[v]: acc += su2_im_vec(U[ei])
        for ei in in_edges[v]: acc -= su2_im_vec(U[ei])
        max_om = max(max_om, float(np.linalg.norm(acc)))
    return U, max_om


def compute_sym_jacobian(n_verts, edges, plaqs, Us, beta, gamma_dt):
    n_e = len(edges)
    out_edges = [[] for _ in range(n_verts)]
    in_edges = [[] for _ in range(n_verts)]
    for ei, (u, v) in enumerate(edges):
        out_edges[u].append(ei)
        in_edges[v].append(ei)

    def drift_minus_b(U_list):
        out = np.zeros((n_e, 3), dtype=np.float64)
        for pl in plaqs:
            Ms = [U_list[ei] if sgn == 1 else U_list[ei].conj().T for (ei, sgn) in pl]
            for k in range(4):
                ei, sgn = pl[k]
                if sgn == 1:
                    C = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4] @ Ms[k]
                    out[ei] += beta * su2_im_vec(C)
                else:
                    C = Ms[k] @ Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
                    out[ei] -= beta * su2_im_vec(C)
        if abs(gamma_dt) > 0:
            imU = [su2_im_vec(U) for U in U_list]
            omega = np.zeros((n_verts, 3), dtype=np.float64)
            for v in range(n_verts):
                acc = np.zeros(3)
                for ei in out_edges[v]: acc += imU[ei]
                for ei in in_edges[v]: acc -= imU[ei]
                omega[v] = -gamma_dt * acc
            for ei, (u, v) in enumerate(edges):
                out[ei] -= (ad_su2(U_list[ei].conj().T, omega[u]) - omega[v])
        return out.ravel()

    dim = 3 * n_e
    J = np.zeros((dim, dim), dtype=np.float64)
    eps = 1e-5
    for ei in range(n_e):
        for a in range(3):
            col = 3 * ei + a
            v = np.zeros(3); v[a] = eps
            Up_list = list(Us); Up_list[ei] = Us[ei] @ su2_exp(v)
            Um_list = list(Us); Um_list[ei] = Us[ei] @ su2_exp(-v)
            J[:, col] = (drift_minus_b(Up_list) - drift_minus_b(Um_list)) / (2.0 * eps)
    return 0.5 * (J + J.T)


def main():
    L = 2
    verts = [(x0, x1, x2, x3) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    for v in verts:
        for d in range(4):
            e_idx[(v, d)] = len(edges)
            edges.append((v_idx[v], v_idx[sh(v, d, 1)]))
    plaqs = []
    for v in verts:
        for mu in range(4):
            for nu in range(mu + 1, 4):
                plaqs.append([
                    (e_idx[(v, mu)], +1),
                    (e_idx[(sh(v, mu, 1), nu)], +1),
                    (e_idx[(sh(v, nu, 1), mu)], -1),
                    (e_idx[(v, nu)], -1),
                ])

    print("=== Exact Landau-Gauge DeTurck-Zwanziger Sym(nabla(-b)) + 2 I on T_2^4 (64 links, 96 plaqs) ===")
    print("  NOTE: At beta = 2.40, physical 4D SU(2) has RMS_alp_p ~ 45 deg.")
    print("  Checking Landau-gauge configs across RMS_alp_p = 15..55 deg and gamma/beta in {0.5, 1.0, 1.5, 2.0, 3.0}!")
    rng = np.random.default_rng(161)

    print("  raw_sig | max|om|  | RMS_ae | RMS_ap | max_ap | gam=0.5   gam=1.0   gam=1.5   gam=2.0   gam=3.0  | best(2.4*ev+2)")
    for raw_sig in [8.0, 15.0, 22.0, 28.0, 34.0, 42.0]:
        guard()
        sig = math.radians(raw_sig) / math.sqrt(3.0)
        Us_raw = [su2_exp(rng.normal(0.0, sig, size=3)) for _ in range(64)]
        Us, max_om = landau_gauge_fix(16, edges, Us_raw, n_sweeps=250)
        ae = [math.degrees(math.acos(max(-1.0, min(1.0, 0.5*np.trace(U).real)))) for U in Us]
        ap = []
        for pl in plaqs:
            Up = np.eye(2, dtype=np.complex128)
            for ei, sgn in pl:
                Up = Up @ (Us[ei] if sgn == 1 else Us[ei].conj().T)
            ap.append(math.degrees(math.acos(max(-1.0, min(1.0, 0.5*np.trace(Up).real)))))
        # Compute pure Wilson J_W and pure DeTurck J_DT ONCE (since J(beta=1, gamma) = J_W + gamma * J_DT LINEARLY!!)
        J_W = compute_sym_jacobian(16, edges, plaqs, Us, beta=1.0, gamma_dt=0.0)
        J_DT = compute_sym_jacobian(16, edges, plaqs, Us, beta=0.0, gamma_dt=1.0)
        evs = []
        for g in [0.5, 1.0, 1.5, 2.0, 3.0]:
            evs.append(float(np.linalg.eigvalsh(J_W + g * J_DT)[0]))
        best = max(evs)
        print("  %6.1f  | %.1e  | %5.2f  | %5.2f  | %6.2f | %+8.4f  %+8.4f  %+8.4f  %+8.4f  %+8.4f | %+10.4f" % (
            raw_sig, max_om, math.sqrt(np.mean(np.array(ae)**2)), math.sqrt(np.mean(np.array(ap)**2)),
            max(ap), evs[0], evs[1], evs[2], evs[3], evs[4], 2.40 * best + 2.0))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
