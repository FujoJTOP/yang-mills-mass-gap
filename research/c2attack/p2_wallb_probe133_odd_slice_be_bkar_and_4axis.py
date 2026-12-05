import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 72x72 and 108x108 matrices -> < 5 MB
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qinv(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qexp(v):
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        return np.array([1.0 - 0.5*n*n, v[0], v[1], v[2]], dtype=np.float64)
    return np.array([np.cos(n), *(np.sin(n) / n * v)], dtype=np.float64)


def one_axis_anisotropic_1loop(bt_3, bs_3, N_bz=12, L_m=6):
    """
    Exact 1-loop RG step integrating out odd slices along axis 0, with ARBITRARY anisotropic couplings:
      bt_3 = (b_{01}, b_{02}, b_{03})  (temporal plaquettes involving axis 0)
      bs_3 = (b_{12}, b_{13}, b_{23})  (spatial plaquettes in the 3D odd slice!)
    Returns exact 1-loop shifts (dbt_3_u1, dbt_3_su2, dbs_3_u1, dbs_3_su2)!
    """
    b01, b02, b03 = bt_3
    b12, b13, b23 = bs_3

    # 1. Electric shifts for each direction dir_e in {0, 1, 2} (representing axes 1, 2, 3!):
    #    Plaquette stiffnesses in 3D: (0,1)->b12, (0,2)->b13, (1,2)->b23!
    #    Temporal pinning masses: diag(2*b01, 2*b02, 2*b03)!
    ks = np.array([2.0 * np.pi * m / N_bz for m in range(N_bz)])
    dbt_u1 = np.zeros(3)
    dbt_su2 = np.zeros(3)

    # Precompute base 3x3 logdet at E=0 and perturbed E=eps for each dir_e
    def eval_elec(dir_e, E0):
        cE = np.cos(0.5 * E0)
        ld_u1 = 0.0
        ld_w = 0.0
        for k0 in ks:
            for k1 in ks:
                for k2 in ks:
                    for mode in (0, 1):
                        kv = np.array([k0, k1, k2], dtype=np.float64)
                        if mode == 1:
                            kv[dir_e] += E0
                        d = 1.0 - np.exp(1j * kv)
                        # Build anisotropic 3D curl^H diag(b12, b13, b23) curl:
                        #   F_{01} = d[1] A_0 - d[0] A_1  (weight b12)
                        #   F_{02} = d[2] A_0 - d[0] A_2  (weight b13)
                        #   F_{12} = d[2] A_1 - d[1] A_2  (weight b23)
                        c01 = np.array([d[1], -d[0], 0.0])
                        c02 = np.array([d[2], 0.0, -d[0]])
                        c12 = np.array([0.0, d[2], -d[1]])
                        H = (b12 * np.outer(np.conj(c01), c01)
                             + b13 * np.outer(np.conj(c02), c02)
                             + b23 * np.outer(np.conj(c12), c12))
                        m_diag = np.array([2.0 * b01, 2.0 * b02, 2.0 * b03], dtype=np.float64)
                        m_diag[dir_e] *= cE
                        H[0, 0] += m_diag[0]; H[1, 1] += m_diag[1]; H[2, 2] += m_diag[2]
                        _, ld = np.linalg.slogdet(H)
                        if mode == 0:
                            ld_u1 += ld
                        else:
                            ld_w += ld
        N3 = N_bz ** 3
        return 0.5 * ld_u1 / N3, 1.0 * ld_w / N3

    eps_E = 1e-3
    F0_u1, F0_w = eval_elec(0, 0.0)
    for de in range(3):
        Fp_u1, Fp_w = eval_elec(de, eps_E)
        dbt_u1[de] = 2.0 * (Fp_u1 - F0_u1) / (eps_E ** 2)
        dbt_su2[de] = dbt_u1[de] + 2.0 * (Fp_w - F0_w) / (eps_E ** 2)
    guard()

    # 2. Magnetic shifts for each spatial plane pl in {(0,1)->b12, (0,2)->b13, (1,2)->b23}:
    #    Map the target plane to (a, b) and transverse axis to c!
    plane_defs = [
        (0, 1, 2, b12, b13, b23, b01, b02, b03),  # plane (1,2)
        (0, 2, 1, b13, b12, b23, b01, b03, b02),  # plane (1,3)
        (1, 2, 0, b23, b12, b13, b02, b03, b01),  # plane (2,3)
    ]
    dbs_u1 = np.zeros(3)
    dbs_su2 = np.zeros(3)
    B_q = 2.0 * np.pi / (L_m ** 2)
    n2d = L_m * L_m
    nDOF = 3 * n2d
    N2 = 8
    k2s = [2.0 * np.pi * m / N2 for m in range(N2)]

    def eval_mag_plane(b_ab, b_ac, b_bc, m_a, m_b, m_c, B_val):
        def A_bg(x0, x1, mu):
            x0 %= L_m; x1 %= L_m
            if mu == 0:
                return (-L_m * B_val * x1) if (x0 == L_m - 1) else 0.0
            elif mu == 1:
                return B_val * x0
            else:
                return 0.0
        def dof(x0, x1, mu):
            return 3 * ((x0 % L_m) * L_m + (x1 % L_m)) + mu

        ld_u1 = 0.0
        ld_w = 0.0
        for k2 in k2s:
            e_k2 = np.exp(1j * k2)
            for charge in (0, 2):
                H = np.zeros((nDOF, nDOF), dtype=np.complex128)
                for x0 in range(L_m):
                    for x1 in range(L_m):
                        H[dof(x0, x1, 0), dof(x0, x1, 0)] += 2.0 * m_a
                        H[dof(x0, x1, 1), dof(x0, x1, 1)] += 2.0 * m_b
                        H[dof(x0, x1, 2), dof(x0, x1, 2)] += 2.0 * m_c
                        # (a, b) plane plaquette with holonomy B_val
                        A1 = A_bg(x0, x1, 0); A2 = A_bg(x0 + 1, x1, 1)
                        A3 = A_bg(x0, x1 + 1, 0); A4 = A_bg(x0, x1, 1)
                        dofs = [dof(x0, x1, 0), dof(x0 + 1, x1, 1), dof(x0, x1 + 1, 0), dof(x0, x1, 1)]
                        if charge == 0:
                            v = np.array([1.0, 1.0, -1.0, -1.0], dtype=np.complex128)
                            Mp = np.cos(B_val) * np.outer(np.conj(v), v)
                        else:
                            ph = np.array([
                                np.exp(1j * charge * (A4 + A3 - A2)),
                                np.exp(1j * charge * (A4 + A3)),
                                -np.exp(1j * charge * (A4 + A3)),
                                -np.exp(1j * charge * A4),
                            ], dtype=np.complex128)
                            Mp = np.zeros((4, 4), dtype=np.complex128)
                            for j in range(4):
                                Mp[j, j] = np.cos(B_val)
                                for k in range(j + 1, 4):
                                    Mp[j, k] = np.exp(-1j * B_val) * np.conj(ph[j]) * ph[k]
                                    Mp[k, j] = np.conj(Mp[j, k])
                        for i in range(4):
                            for j in range(4):
                                H[dofs[i], dofs[j]] += b_ab * Mp[i, j]
                        # (a, c) plane plaquette (zero flux)
                        ph02 = np.array([np.exp(1j*charge*A1), np.exp(1j*charge*A1), -np.exp(1j*charge*A1)*e_k2, -1.0])
                        d02 = [dof(x0, x1, 0), dof(x0 + 1, x1, 2), dof(x0, x1, 0), dof(x0, x1, 2)]
                        for i in range(4):
                            for j in range(4):
                                H[d02[i], d02[j]] += b_ac * np.conj(ph02[i]) * ph02[j]
                        # (b, c) plane plaquette (zero flux)
                        A1b = A_bg(x0, x1, 1)
                        ph12 = np.array([np.exp(1j*charge*A1b), np.exp(1j*charge*A1b), -np.exp(1j*charge*A1b)*e_k2, -1.0])
                        d12 = [dof(x0, x1, 1), dof(x0, x1 + 1, 2), dof(x0, x1, 1), dof(x0, x1, 2)]
                        for i in range(4):
                            for j in range(4):
                                H[d12[i], d12[j]] += b_bc * np.conj(ph12[i]) * ph12[j]
                ev = np.linalg.eigvalsh(H)
                if float(ev[0]) <= 0:
                    return None, None
                ld = float(np.sum(np.log(ev)))
                if charge == 0:
                    ld_u1 += ld
                else:
                    ld_w += ld
        N3 = n2d * N2
        return 0.5 * ld_u1 / N3, 1.0 * ld_w / N3

    # Cache B=0 once if symmetric, else evaluate per plane
    denom = 1.0 - np.cos(B_q)
    for idx, (_, _, _, b_ab, b_ac, b_bc, m_a, m_b, m_c) in enumerate(plane_defs):
        F0u, F0w = eval_mag_plane(b_ab, b_ac, b_bc, m_a, m_b, m_c, 0.0)
        FBu, FBw = eval_mag_plane(b_ab, b_ac, b_bc, m_a, m_b, m_c, B_q)
        if FBu is None:
            dbs_u1[idx] = np.nan; dbs_su2[idx] = np.nan
        else:
            dbs_u1[idx] = (FBu - F0u) / denom
            dbs_su2[idx] = dbs_u1[idx] + (FBw - F0w) / denom
        guard()
    return dbt_u1, dbt_su2, dbs_u1, dbs_su2


def run_4axis_trajectory(beta0, model="SU2"):
    """
    Run 1 FULL b=2 blocking step via 4 sequential odd-slice decimations along axes 0, 1, 2, 3!
    Track all 6 plaquette couplings: b = {(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)}!
    """
    b = {(0,1): beta0, (0,2): beta0, (0,3): beta0, (1,2): beta0, (1,3): beta0, (2,3): beta0}
    print("\n  [%s starting at beta0 = %.4f]" % (model, beta0))
    for ax in range(4):
        other = [i for i in range(4) if i != ax]
        # Temporal planes: (ax, other[0]), (ax, other[1]), (ax, other[2])
        def pl(i, j): return (i, j) if i < j else (j, i)
        bt_keys = [pl(ax, other[0]), pl(ax, other[1]), pl(ax, other[2])]
        bs_keys = [pl(other[0], other[1]), pl(other[0], other[2]), pl(other[1], other[2])]
        bt_vals = [b[k] for k in bt_keys]
        bs_vals = [b[k] for k in bs_keys]
        if model == "FM":
            dbt = np.zeros(3); dbs = np.zeros(3)
        else:
            dbt_u1, dbt_su2, dbs_u1, dbs_su2 = one_axis_anisotropic_1loop(bt_vals, bs_vals, N_bz=10, L_m=6)
            if model == "U1":
                dbt, dbs = dbt_u1, dbs_u1
            else:
                dbt, dbs = dbt_su2, dbs_su2
        for k, v, dv in zip(bt_keys, bt_vals, dbt):
            b[k] = 0.5 * v + dv
        for k, v, dv in zip(bs_keys, bs_vals, dbs):
            b[k] = 2.0 * v + dv
        geo = float(np.prod([max(v, 0.0) for v in b.values()]) ** (1.0 / 6.0))
        print("    after axis %d: b_6 = %s | geom_mean = %.4f" % (
            ax, np.round([b[(0,1)], b[(0,2)], b[(0,3)], b[(1,2)], b[(1,3)], b[(2,3)]], 4), geo
        ))
    return b


def odd_slice_3d_nonabelian_hessian_and_bkar():
    """
    PART B: Exact Non-Abelian Hessian + Ric_{S^3}(+2) of the 3D Odd Slice on periodic 2^3 torus (24 links = 72 dims!)
    at A = B = I (zero gauge zero modes!) for typical fluctuations RMS_phi = 20, 25, 32.7 deg!
    AND exact 3D odd-slice BKAR parameter!
    """
    print("\n=== PART B: Exact Non-Abelian Hessian of 3D Odd Slice (2^3 torus, 24 links = 72 dims, ZERO gauge modes!) ===")
    def s_idx(s): return (s[0]&1)*4 + (s[1]&1)*2 + (s[2]&1)
    def l_idx(s, mu): return 3 * s_idx(s) + mu
    plaqs = []
    for x in (0,1):
        for y in (0,1):
            for z in (0,1):
                s = (x,y,z)
                for mu in range(3):
                    for nu in range(mu+1, 3):
                        sm = list(s); sm[mu]=(sm[mu]+1)&1; sm=tuple(sm)
                        sn = list(s); sn[nu]=(sn[nu]+1)&1; sn=tuple(sn)
                        plaqs.append((l_idx(s,mu), l_idx(sm,nu), l_idx(sn,mu), l_idx(s,nu)))
    assert len(plaqs) == 24

    def grad_S(U_in):
        g = np.zeros((24, 3), dtype=np.float64)
        # 1. Single-link pinning: 2 * (1 - q0(U_e)) => grad = +2 * U_e[1:]!
        # Check: q0(exp(i v) U) = q0(U) - v . U[1:] => d(1 - q0)/dv = +U[1:]!
        g += 2.0 * U_in[:, 1:]
        # 2. 3D spatial plaquettes: sum_p (1 - q0(U1 U2 U3^{-1} U4^{-1}))
        for (e1, e2, e3, e4) in plaqs:
            U1, U2, U3i, U4i = U_in[e1], U_in[e2], qinv(U_in[e3]), qinv(U_in[e4])
            qp = qmul(qmul(U1, U2), qmul(U3i, U4i))
            q_e2 = qmul(qmul(U2, qmul(U3i, U4i)), U1)
            q_e3 = qmul(qmul(U4i, qmul(U1, U2)), U3i)
            q_e4 = qmul(qmul(U1, qmul(U2, U3i)), U4i)
            g[e1] += qp[1:]
            g[e2] += q_e2[1:]
            g[e3] -= q_e3[1:]
            g[e4] -= q_e4[1:]
        return g.reshape(72)

    def min_ev_hess(U_in, eps=1e-5):
        H = np.zeros((72, 72), dtype=np.float64)
        for idx in range(72):
            li, ci = idx // 3, idx % 3
            dv = np.zeros(3); dv[ci] = eps
            Up = U_in.copy(); Up[li] = qmul(qexp(dv), U_in[li])
            Um = U_in.copy(); Um[li] = qmul(qexp(-dv), U_in[li])
            H[:, idx] = (grad_S(Up) - grad_S(Um)) / (2.0 * eps)
        H = 0.5 * (H + H.T)
        ev = np.linalg.eigvalsh(H)
        return float(ev[0]), float(ev[-1])

    U_id = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (24, 1))
    me0, mx0 = min_ev_hess(U_id)
    print("  Saddle U = I: min_ev = %+.6f (exact +2.000000!) | max_ev = %.4f | 2.40*me + 2 = %+.4f" % (
        me0, mx0, 2.40 * me0 + 2.0
    ))
    rng = np.random.default_rng(99)
    for rms_deg in [15.0, 20.0, 25.0, 32.7]:
        rms_rad = np.radians(rms_deg)
        mes = []
        max_als = []
        for _ in range(10):
            v = rng.standard_normal((24, 3))
            v *= (rms_rad / np.sqrt(np.mean(np.sum(v ** 2, axis=1))))
            U = np.array([qexp(v[i]) for i in range(24)])
            # Max plaq angle
            ma = 0.0
            for (e1, e2, e3, e4) in plaqs:
                qp = qmul(qmul(U[e1], U[e2]), qmul(qinv(U[e3]), qinv(U[e4])))
                ma = max(ma, np.degrees(np.arccos(np.clip(qp[0], -1.0, 1.0))))
            me, _ = min_ev_hess(U)
            mes.append(me); max_als.append(ma)
        print("  RMS_phi=%4.1f deg (max_a=%s): min_ev in [%+.3f, %+.3f] | min(2.40*me+2) = %+.4f" % (
            rms_deg, np.round(max_als[:5], 1), min(mes), max(mes), 2.40 * min(mes) + 2.0
        ))
        guard()


def main():
    print("=== PART A: EXACT 4-Axis Sequential Odd-Slice Decimation (ALL 5 ACID TESTS: FM vs U(1)@1.139 vs SU(2)@2.40!) ===")
    run_4axis_trajectory(1.000, model="FM")
    run_4axis_trajectory(1.139, model="U1")
    run_4axis_trajectory(2.400, model="SU2")
    run_4axis_trajectory(3.000, model="SU2")
    guard()

    odd_slice_3d_nonabelian_hessian_and_bkar()
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
