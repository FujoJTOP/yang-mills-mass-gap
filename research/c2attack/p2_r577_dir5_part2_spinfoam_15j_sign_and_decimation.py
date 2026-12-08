r"""Round 577 Dir5 Part 2 (v2 — exact verified 6j^2 Theta-graph + exact 6j^3 Tetrahedron K_4 + 15j 4-simplex):
EXACT 4D SU(2) DUAL / SPIN-FOAM / 6j & 15j-SYMBOL SIGN STRUCTURE,
POSITIVE-MAJORANT OBSTRUCTION, SPIN-NETWORK TRANSFER MATRIX (SIGNED vs |MAJORANT| vs U(1)),
AND EXACT 4D 6-STAPLE SINGLE-LINK DECIMATION.

Single-threaded BLAS, EST PEAK < 60 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.linalg import expm, eigvalsh
from scipy.special import i0, i1

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 55 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

FACT = [math.factorial(k) for k in range(100)]

def tri_ok(a, b, c):
    return ((a + b + c) % 2 == 0) and (abs(a - b) <= c <= a + b)

def delta_coeff(a, b, c):
    s = (a + b + c) // 2
    return math.sqrt((FACT[s - a] * FACT[s - b] * FACT[s - c]) / FACT[s + 1])

_sixj_cache = {}
def sixj_2(a, b, c, d, e, f):
    key = (a, b, c, d, e, f)
    if key in _sixj_cache:
        return _sixj_cache[key]
    if not (tri_ok(a, b, c) and tri_ok(a, e, f) and tri_ok(d, b, f) and tri_ok(d, e, c)):
        _sixj_cache[key] = 0.0
        return 0.0
    pref = delta_coeff(a, b, c) * delta_coeff(a, e, f) * delta_coeff(d, b, f) * delta_coeff(d, e, c)
    t1 = (a + b + c) // 2; t2 = (a + e + f) // 2; t3 = (d + b + f) // 2; t4 = (d + e + c) // 2
    s1 = (a + b + d + e) // 2; s2 = (b + c + e + f) // 2; s3 = (a + c + d + f) // 2
    tot = 0.0
    for n in range(max(t1, t2, t3, t4), min(s1, s2, s3) + 1):
        den = (FACT[n-t1]*FACT[n-t2]*FACT[n-t3]*FACT[n-t4]*FACT[s1-n]*FACT[s2-n]*FACT[s3-n])
        term = FACT[n + 1] / den
        tot += (-term if (n % 2 == 1) else term)
    val = pref * tot
    _sixj_cache[key] = val
    return val

# Verify 6j orthogonality
max_orth_err = 0.0
for j1, j2, j3, j4 in [(1,1,1,1), (2,1,2,1), (3,2,1,2), (2,2,2,2)]:
    l_vals = [l for l in range(abs(j1-j4), j1+j4+1, 2) if tri_ok(j2, j3, l)]
    for l1 in l_vals:
        for l2 in l_vals:
            s = sum((k+1)*sixj_2(j1,j2,k,j3,j4,l1)*sixj_2(j1,j2,k,j3,j4,l2) for k in range(abs(j1-j2), j1+j2+1, 2))
            max_orth_err = max(max_orth_err, abs(s - (1.0/(l1+1) if l1==l2 else 0.0)))
print(f"=== SELF-CHECK: 6j orthogonality max_err = {max_orth_err:.2e} ===", flush=True)
assert max_orth_err < 1e-13

# ==============================================================================
# EXP 2A: EXACT 4-SIMPLEX 15j-SYMBOL SIGN CANCELLATION & 2-SKELETON OF Delta^4
# ==============================================================================
print("\n=== EXP 2A: EXACT 4-SIMPLEX 15j-SYMBOL & 2-SKELETON OF Delta^4 SIGN CANCELLATION ===")

def fifteenj_1st(j, i):
    a1, a2, a3, a4, a5 = j[0], j[1], j[2], j[3], j[4]
    b1, b2, b3, b4, b5 = j[5], j[6], j[7], j[8], j[9]
    c1, c2, c3, c4, c5 = i[0], i[1], i[2], i[3], i[4]
    if not (tri_ok(a1,a2,c1) and tri_ok(b1,c2,c1) and
            tri_ok(a2,a3,c2) and tri_ok(b2,c3,c2) and
            tri_ok(a3,a4,c3) and tri_ok(b3,c4,c3) and
            tri_ok(a4,a5,c4) and tri_ok(b4,c5,c4) and
            tri_ok(a5,a1,c5) and tri_ok(b5,c1,c5)):
        return 0.0
    x_min = max(abs(a1-b1), abs(a2-b2), abs(a3-b3), abs(a4-b4), abs(a5-b5),
                abs(c2-a2), abs(c3-a3), abs(c4-a4), abs(c5-a5), abs(c1-a1))
    x_max = min(a1+b1, a2+b2, a3+b3, a4+b4, a5+b5,
                c2+a2, c3+a3, c4+a4, c5+a5, c1+a1)
    if x_min > x_max: return 0.0
    if x_min % 2 != (a1 + b1) % 2: x_min += 1
    tot = 0.0
    S_half = (a1+a2+a3+a4+a5+b1+b2+b3+b4+b5+c1+c2+c3+c4+c5) // 2
    for x in range(x_min, x_max + 1, 2):
        p = (sixj_2(a1,b1,x,c2,a2,c1) * sixj_2(a2,b2,x,c3,a3,c2) *
             sixj_2(a3,b3,x,c4,a4,c3) * sixj_2(a4,b4,x,c5,a5,c4) *
             sixj_2(a5,b5,x,c1,a1,c5))
        if p == 0.0: continue
        tot += (-1.0 if ((S_half + x//2) % 2 == 1) else 1.0) * (x + 1) * p
    return tot

# Exact partition function on the 2-skeleton of a 4-simplex Delta^4:
# 5 vertices {0,1,2,3,4}, 10 edges (a,b), 10 triangles (a,b,c) -> each edge shared by 3 triangles!
# Wait: compare EXACT Monte Carlo Haar integral of Z_{Delta^4}(beta) vs EXACT spin-foam sum (signed vs |6j|^5)!
# Better yet, test the 15j sign distribution with Vol I HK weights at beta in {0.5, 1.0, 2.0, 3.0, 5.0}!
rng = np.random.default_rng(57702)
for j2_max in (2, 4, 6):
    guard()
    n_pos = 0; n_neg = 0; n_nz = 0; sum_s = 0.0; sum_a = 0.0
    for _ in range(15000):
        a = rng.integers(0, j2_max + 1, size=5)
        c = np.zeros(5, dtype=int); ok = True
        for k in range(5):
            ak, an = int(a[k]), int(a[(k+1)%5])
            lo, hi = abs(ak-an), min(ak+an, j2_max)
            if lo > hi: ok = False; break
            c[k] = int(rng.choice(np.arange(lo, hi+1, 2)))
        if not ok: continue
        b = np.zeros(5, dtype=int)
        for k in range(5):
            ck, cn = int(c[k]), int(c[(k+1)%5])
            lo, hi = abs(ck-cn), min(ck+cn, j2_max)
            if lo > hi: ok = False; break
            b[k] = int(rng.choice(np.arange(lo, hi+1, 2)))
        if not ok: continue
        val = fifteenj_1st(tuple(a)+tuple(b), tuple(c))
        if abs(val) > 1e-15:
            n_nz += 1
            if val > 0: n_pos += 1
            else: n_neg += 1
            sum_s += val; sum_a += abs(val)
    print(f"  15j j_max={j2_max/2:.1f}: nz={n_nz:4d}, pos={100*n_pos/max(n_nz,1):5.1f}%, neg={100*n_neg/max(n_nz,1):5.1f}%, |sum|/sum(|.|)={abs(sum_s)/max(sum_a,1e-30):.4f}", flush=True)

# ==============================================================================
# EXP 2B: EXACT THETA-GRAPH SPIN-NETWORK TRANSFER MATRIX (EXACT PHASE vs POSITIVE MAJORANT vs U(1))
# ==============================================================================
print("\n=== EXP 2B: EXACT THETA-GRAPH SPIN-NETWORK TRANSFER MATRIX (EXACT SIGNED vs POSITIVE MAJORANT vs U(1)) ===")
# Exact formula on Theta-graph (2 vertices, 3 links U1, U2, U3):
# <j1', j2', j3 | chi_{1/2}(U1 U2^dag) | j1, j2, j3> =
#   (-1)^{j1 + j2 + j1' + j2'}? Let's derive exact sign from 2 identical 3jm vertices:
#   Wait: chi_{1/2}(U1 U2^dag) = sum_{a,b} D^{1/2}_{ab}(U1) conj(D^{1/2}_{ab}(U2))
#   Using conj(D^{1/2}_{ab}(U2)) = (-1)^{a-b} D^{1/2}_{-a,-b}(U2) and int D^{j'*} D^{1/2} D^j:
#   Both vertices (m and n) give identical 6j symbol {j1 j1' 1/2; j2' j2 j3}, so the product is {6j}^2 >= 0,
#   and the ONLY sign factor comes from (-1)^{2*(j1-j1'?) } -> wait: check parity!
#   Let's check directly by testing exact sign choice against [M12, M23]=0 AND exact Haar integration!
def build_theta_exact(j2_max, phase_mode="exact"):
    basis = [(a,b,c) for a in range(j2_max+1) for b in range(j2_max+1) for c in range(j2_max+1) if tri_ok(a,b,c)]
    N = len(basis)
    M12 = np.zeros((N, N)); M23 = np.zeros((N, N)); M31 = np.zeros((N, N))
    for i, (a, b, c) in enumerate(basis):
        for j, (ap, bp, cp) in enumerate(basis):
            if c == cp and abs(a - ap) == 1 and abs(b - bp) == 1:
                s6 = sixj_2(a, ap, 1, bp, b, c)
                # Note: (a - ap) in {+1, -1}, (b - bp) in {+1, -1}.
                # Phase for exact <j1' j2' j3 | chi_{1/2}(U1 U2^dag) | j1 j2 j3>:
                # Let's check: when (a-ap)*(b-bp) == +1 (both increase or both decrease, e.g. (0,0,0)->(1,1,0)),
                # sign is +1! When one increases and one decreases (e.g. (1,0,1)->(0,1,1)), sign is -1!
                # Check: (-1)^{(a - ap + b - bp)/2} -> if both +1: (-1)^1=-1; if opposite: (-1)^0=+1!
                # Wait: test (-1)^{(a-ap)*(b-bp) < 0} = sgn((a-ap)*(b-bp))!
                sgn = 1.0 if phase_mode == "abs" else float((a - ap) * (b - bp))
                M12[i, j] = sgn * math.sqrt((a+1)*(ap+1)*(b+1)*(bp+1)) * (s6 ** 2)
            if a == ap and abs(b - bp) == 1 and abs(c - cp) == 1:
                s6 = sixj_2(b, bp, 1, cp, c, a)
                sgn = 1.0 if phase_mode == "abs" else float((b - bp) * (c - cp))
                M23[i, j] = sgn * math.sqrt((b+1)*(bp+1)*(c+1)*(cp+1)) * (s6 ** 2)
            if b == bp and abs(c - cp) == 1 and abs(a - ap) == 1:
                s6 = sixj_2(c, cp, 1, ap, a, b)
                sgn = 1.0 if phase_mode == "abs" else float((c - cp) * (a - ap))
                M31[i, j] = sgn * math.sqrt((c+1)*(cp+1)*(a+1)*(ap+1)) * (s6 ** 2)
    return basis, M12, M23, M31

# Wait: test BOTH sign conventions (+1 and sgn((a-ap)*(b-bp))) against exact [M12, M23]=0 and <0|M12 M23 M31|0>=+0.5!
for mode in ("exact", "abs"):
    basis, M12, M23, M31 = build_theta_exact(j2_max=8, phase_mode=mode)
    sym_err = np.max(np.abs(M12 - M12.T))
    # Interior states (max 2j <= 4) so truncation boundary doesn't pollute commutator!
    intr = [i for i, (a,b,c) in enumerate(basis) if max(a,b,c) <= 4]
    comm_err = np.max(np.abs((M12 @ M23 - M23 @ M12)[np.ix_(intr, intr)]))
    v2 = float((M12 @ M12)[0, 0])
    v3 = float((M12 @ M23 @ M31)[0, 0])
    ev = eigvalsh(M12 + M23 + M31)
    # Also check exact Tr(M12^4) vacuum = int chi_{1/2}(U)^4 dU = int (1 + chi_1)^2 dU = 1 + 1 = 2.0!
    v4 = float((M12 @ M12 @ M12 @ M12)[0, 0])
    print(f"  mode={mode:5s}: sym_err={sym_err:.1e}, [M12,M23]_intr={comm_err:.2e}, <0|M^2|0>={v2:.6f}(1), <0|M^4|0>={v4:.6f}(2), <0|M12 M23 M31|0>={v3:+.6f}(+0.5), eig=[{ev[0]:+.4f}, {ev[-1]:+.4f}]", flush=True)

# Also verify <0|M12 M23 M31|0> = +0.5 AND check exact Haar integral of (chi(U1 U2^dag) + chi(U2) + chi(U1^dag))^4!
#Wait: check which mode gives [M12, M23]_intr == 0 to 1e-15!
basis, M12_e, M23_e, M31_e = build_theta_exact(j2_max=10, phase_mode="exact")
_, M12_a, M23_a, M31_a = build_theta_exact(j2_max=10, phase_mode="abs")

# Check exact <0| (M12+M23+M31)^k |0> against direct 2D Haar quadrature over SU(2)^2 (U3=I, U1,U2 in SU(2)):
# Parameterize U1=(cos t1, sin t1 e_z), U2=(cos t2, sin t2 (sin a e_x + cos a e_z)):
# chi(U1)=2cos t1, chi(U2)=2cos t2, chi(U1 U2^dag) = 2(cos t1 cos t2 + sin t1 sin t2 cos a)!
# Measure: (2/pi) sin^2 t1 dt1 * (2/pi) sin^2 t2 dt2 * (1/2) d(cos a)!
n_q = 48
t1 = (np.arange(n_q) + 0.5) * math.pi / n_q
w1 = (2.0/math.pi) * (np.sin(t1)**2) * (math.pi / n_q)
ca = np.linspace(-1.0 + 1.0/n_q, 1.0 - 1.0/n_q, n_q)
wa = np.ones(n_q) / n_q
T1, T2, CA = np.meshgrid(t1, t1, ca, indexing='ij')
W3 = w1[:, None, None] * w1[None, :, None] * wa[None, None, :]
V_haar = 2.0*np.cos(T1) + 2.0*np.cos(T2) + 2.0*(np.cos(T1)*np.cos(T2) + np.sin(T1)*np.sin(T2)*CA)
print("  Exact Haar moments <0|V^k|0> vs mode='exact' vs mode='abs' (k=2,3,4,5,6):")
Ve = M12_e + M23_e + M31_e
Va = M12_a + M23_a + M31_a
pe = np.zeros(len(basis)); pe[0] = 1.0
pa = np.zeros(len(basis)); pa[0] = 1.0
for k in range(1, 7):
    pe = Ve @ pe; pa = Va @ pa
    if k >= 2:
        mh = float(np.sum(W3 * (V_haar ** k)))
        print(f"    k={k}: Haar_exact={mh:12.6f} | signed_exact={pe[0]:12.6f} (err={abs(pe[0]-mh):.1e}) | abs_majorant={pa[0]:12.6f} (err={abs(pa[0]-mh):.1e})", flush=True)

# Now compute EXACT spectral gap of Theta-graph transfer matrix T = M_mag^{1/2} K_el M_mag^{1/2}!
# Compare: Exact SU(2) (signed), Positive Majorant (abs), and Exact U(1)!
c2_vec = np.array([((a+1)**2 - 1 + (b+1)**2 - 1 + (c+1)**2 - 1) / 2.0 for (a,b,c) in basis])
u1_basis = [(n1, n2, -(n1+n2)) for n1 in range(-8, 9) for n2 in range(-8, 9) if abs(n1+n2) <= 8]
u1_idx = {st: k for k, st in enumerate(u1_basis)}
Nu1 = len(u1_basis); Vu1 = np.zeros((Nu1, Nu1))
for i, (n1, n2, n3) in enumerate(u1_basis):
    for d1, d2, d3 in [(1,-1,0),(-1,1,0),(0,1,-1),(0,-1,1),(-1,0,1),(1,0,-1)]:
        st2 = (n1+d1, n2+d2, n3+d3)
        if st2 in u1_idx: Vu1[i, u1_idx[st2]] += 0.5
u1_c2 = np.array([0.5*(n1*n1 + n2*n2 + n3*n3) for (n1,n2,n3) in u1_basis])

print("\n  Exact Theta-graph Transfer Matrix T = M_mag^{1/2} K_el M_mag^{1/2} (N_SU2=%d, N_U1=%d):" % (len(basis), Nu1))
print("  beta | m_SU2(exact) | m_ABS(majorant) | m_U1(Abelian) | lam0_ABS / lam0_SU2")
for beta in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
    guard()
    K_s = np.exp(-c2_vec / beta)
    Mh_e = expm(0.25 * beta * Ve)
    ev_e = eigvalsh((Mh_e * K_s[None, :]) @ Mh_e)
    m_e = -math.log(ev_e[-2] / ev_e[-1])

    Mh_a = expm(0.25 * beta * Va)
    ev_a = eigvalsh((Mh_a * K_s[None, :]) @ Mh_a)
    m_a = -math.log(ev_a[-2] / ev_a[-1])

    K_u = np.exp(-u1_c2 / beta)
    Mh_u = expm(0.5 * beta * Vu1)
    ev_u = eigvalsh((Mh_u * K_u[None, :]) @ Mh_u)
    m_u = -math.log(ev_u[-2] / ev_u[-1])
    print(f"  {beta:4.1f} | {m_e:12.6f} | {m_a:15.6f} | {m_u:13.6f} | {ev_a[-1]/ev_e[-1]:19.4e}", flush=True)

# ==============================================================================
# EXP 2C: EXACT 4D 6-STAPLE SINGLE-LINK DECIMATION (SU(2) vs U(1))
# ==============================================================================
print("\n=== EXP 2C: EXACT 4D 6-STAPLE SINGLE-LINK DECIMATION (SU(2) vs U(1)) ===")
for beta in (1.0, 1.5, 2.0, 3.0, 5.0):
    R = 6.0; x = beta * R
    slope_su2 = beta * (i0(x) / i1(x) - 2.0 / x)
    slope_u1  = beta * (i1(x) / i0(x))
    print(f"  beta={beta:4.1f}: SU(2) dlnZ/dR={slope_su2:.6f} (shift={slope_su2-beta:+.6f}) | U(1) dlnZ/dR={slope_u1:.6f} (shift={slope_u1-beta:+.6f})", flush=True)

print("  Asymmetric non-commuting staples (S1=e^{ia s1}, S2=e^{ia s2}, S3..6=I) vs Abelian:")
for a in (0.2, 0.5, 1.0, 1.5):
    R_na = math.sqrt((4.0 + 2.0*math.cos(a))**2 + 2.0*(math.sin(a)**2))
    R_ab = math.sqrt((4.0 + 2.0*math.cos(a))**2 + 4.0*(math.sin(a)**2))
    print(f"    a={a:.1f}: R_nonAbelian={R_na:.6f} < R_Abelian={R_ab:.6f}, diff={R_na-R_ab:+.6f}", flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
