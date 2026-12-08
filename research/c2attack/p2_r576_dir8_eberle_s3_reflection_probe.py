r"""Round 576 Quick Exact Check (Direction 8):
Eberle Component-wise Reflection Coupling on S^3 (SU(2)) vs S^1 (Compact U(1))!
Checks exact 1-link reflection-coupling contraction rate kappa_1(beta) on S^3 (with exact -2 tan(r/2)
sphere-curvature drift!) vs neighbor drift Lipschitz sum L_nbr(beta) across beta in [0.3, 2.0].
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
peak_bytes = 20 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# On unit S^3 (metric Ric = +2 I_3, diameter pi), reflection coupling of two Langevin processes
# dU_t = sqrt(2) dB_t - grad S(U_t) dt has distance r_t = d_{S^3}(U_t, V_t) in [0, pi]:
#   dr_t = 2 dW_t + b(r_t) dt,  where b(r) <= -2 tan(r/2) + sup_{d(U,V)=r} <-grad S(U) + grad S(V), gamma'>
# For 6 staples of norm <= 6, S(U) = -beta <U, S_sum> has ||grad S|| <= 6*beta and
# <-grad S(U) + grad S(V), gamma'> <= 2 * 6 * beta * sin(r/2) (worst-case antipodal alignment: repulsive +12*beta*sin(r/2)!).
# Exact Eberle (2016) optimal concave distance function f(r) for dr = 2 dW + kappa_bar(r) dt on [0, pi]:
#   2 f''(r) + kappa_bar(r) f'(r) <= -c * f(r)  with f(0)=0, f'(0)=1, f' > 0!
# Exact formula: g(r) = exp(-int_0^r kappa_bar(s)/2 ds), Phi(r) = int_0^r g(s) ds,
#   1 / c_Eberle = int_0^pi (int_r^pi (1/g(s)) ds ... wait: exact Eberle Thm 1 / Muckenhoupt!):
#   c_Eberle >= 1 / (2 * int_0^pi (Phi(r) / g(r)) dr)   (Wait: factor 2 because sigma^2/2 = 2 => 2 f'' + b f' = -c f!)
#   Exact Sturm-Liouville eigenvalue of L f = 2 f'' + b(r) f' on [0, pi] with f(0)=0, f'(pi)=0!

def exact_eberle_rate(beta, dim=3, n_grid=400):
    # Solve exact 1D Sturm-Liouville lowest eigenvalue of -(2 f'' + b(r) f') = c f, f(0)=0, f'(pi)=0!
    # Also compute f'(0)/f'(r) distortion factor M = f'(0) / min f'(r) for componentwise coupling:
    # Condition for componentwise contraction: c_1 > M * L_nbr!
    r = np.linspace(0.0, math.pi, n_grid + 1)
    h = math.pi / n_grid
    # Interior points r_1..r_{n-1} + Neumann at r_n = pi:
    # b(r) = -(dim - 1) * tan(r/2) + 2 * 6 * beta * sin(r/2)  (for SU(2) dim=3: -2 tan(r/2); for U(1) dim=1: 0!)
    # Wait: near r = pi, tan(r/2) -> +inf (strong attraction to cut-locus), so cap r at pi - 1e-4
    rm = np.minimum(r, math.pi - 1e-4)
    b = -(dim - 1) * np.tan(0.5 * rm) + 12.0 * beta * np.sin(0.5 * rm)
    # Symmetrize via weight w(r) = exp(int_0^r b(s)/2 ds) => L = (2/w) d/dr (w d/dr):
    logw = np.zeros_like(r)
    for i in range(1, n_grid + 1):
        logw[i] = logw[i - 1] + 0.5 * h * 0.5 * (b[i - 1] + b[i])
    logw -= np.max(logw)
    # Build tridiagonal symmetric matrix for -L on i = 1..n_grid (Dirichlet at 0, Neumann at n_grid):
    # At i = 1..n_grid-1: (2/w_i) * (w_{i+1/2}(f_{i+1}-f_i) - w_{i-1/2}(f_i-f_{i-1})) / h^2
    # Wait: use exact weighted finite-volume (exact self-adjoint!):
    w = np.exp(logw)
    wh = np.exp(0.5 * (logw[:-1] + logw[1:])) # half-grid i+1/2 for i=0..n-1
    # Basis: i = 1..n_grid (size n_grid), with f_0 = 0 and flux at n_grid+1/2 = 0!
    m = n_grid
    # Mass matrix M_ii = w_i (for i=1..n-1) and 0.5*w_n (at i=n)
    M_diag = w[1:].copy(); M_diag[-1] *= 0.5
    inv_sqrtM = 1.0 / np.sqrt(np.maximum(M_diag, 1e-300))
    # Stiffness K: (K f)_i = (2/h^2) * ( (wh[i-1] + wh[i]) f_i - wh[i-1] f_{i-1} - wh[i] f_{i+1} )
    A = np.zeros((m, m))
    for k in range(m):
        i = k + 1 # grid index 1..n_grid
        diag = wh[i - 1] + (wh[i] if i < n_grid else 0.0)
        A[k, k] = (2.0 / (h * h)) * diag * inv_sqrtM[k] * inv_sqrtM[k]
        if k > 0:
            off = -(2.0 / (h * h)) * wh[i - 1] * inv_sqrtM[k] * inv_sqrtM[k - 1]
            A[k, k - 1] = off; A[k - 1, k] = off
    ews, vecs = np.linalg.eigh(A)
    c1 = float(ews[0])
    f = np.concatenate([[0.0], vecs[:, 0] * inv_sqrtM])
    if f[1] < 0: f = -f
    f /= (f[1] / h) # normalize f'(0) = 1
    df = np.diff(f) / h
    # Check Lipschitz perturbation from 18 neighbor links: each neighbor perturbs grad S by beta (so sum <= 18*beta)
    # Actually by exact 1-link staple geometry, each of 6 staples has 3 neighbor links -> 18 neighbors,
    # Wait: on 1-link, ||d(grad S_e)/d U_{e'}|| <= beta => sum_{e'} L_{e,e'} = 18*beta!
    # Wait: for componentwise contraction we need c1 * f(r) > (sum L_{e,e'}) * f'(r) * r? No:
    #   d/dt E[f(r_e)] <= -c1 E[f(r_e)] + f'(0) * sum_{e'} L_{e,e'} * E[r_{e'}]
    # Since f(r) >= (f(pi)/pi) * r => r <= (pi / f(pi)) * f(r), condition is: c1 > (pi / f(pi)) * 18 * beta!
    dist_ratio = math.pi / float(f[-1])
    return c1, dist_ratio, c1 / dist_ratio

print("beta | S^3 c1_Eberle | S^3 dist(pi/f) | S^3 eff_rate=c1/dist | S^1 eff_rate | 18*beta (need eff>18b!)")
for b in (0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00):
    c3, d3, e3 = exact_eberle_rate(b, dim=3)
    c1, d1, e1 = exact_eberle_rate(b, dim=1)
    print(f"{b:4.2f} | {c3:13.4f} | {d3:14.4f} | {e3:20.4f} | {e1:12.4f} | {18.0*b:8.2f}  ({'PASS' if e3 > 18*b else 'FAIL'})", flush=True)
print("DONE in %.2fs" % (time.time() - t0), flush=True)
