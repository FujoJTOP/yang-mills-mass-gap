import numpy as np, io, sys
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("Range of the per-site factor Kcal(W, V)  [FORK5-R24 section 2(i)]")
print("  Kcal(W,V) = (1/pi) int_0^2pi sin^2(t/2) exp(beta W cos(t/2))")
print("              * sinh(beta sin(t/2) V)/(beta sin(t/2) V) dt")
print("  SU(2) in 4D:  d_s = 3 spatial directions  =>  W in [-3,3], V in [0,3]")
print("=" * 78)
print()


def Kcal(W, V, beta):
    def f(t):
        s = np.sin(t / 2)
        x = beta * s * V
        g = 1.0 if abs(x) < 1e-12 else np.sinh(x) / x
        return np.sin(t / 2) ** 2 * np.exp(beta * W * np.cos(t / 2)) * g
    val, _ = quad(f, 0, 2 * np.pi, limit=600)
    return val / np.pi


print("  %-8s %-16s %-16s %-16s %-16s"
      % ("beta", "min over (W,V)", "argmin W", "max over (W,V)", "argmax W"))
for beta in (0.5, 1.0, 2.0, 4.0):
    best = (np.inf, None)
    worst = (-np.inf, None)
    for W in np.linspace(-3, 3, 25):
        for V in np.linspace(0, 3, 13):
            v = Kcal(W, V, beta)
            if v < best[0]:
                best = (v, (W, V))
            if v > worst[0]:
                worst = (v, (W, V))
    print("  %-8.2f %-16.8e %-16.2f %-16.8e %-16.2f"
          % (beta, best[0], best[1][0], worst[0], worst[1][0]))
print()
print("  the ratio max/min is the two-sided bound on K's per-site factor.")
for beta in (0.5, 1.0, 2.0, 4.0):
    vals = [Kcal(W, V, beta) for W in (-3, 0, 3) for V in (0, 1.5, 3)]
    print("    beta=%.1f :  max/min over the sampled grid = %.6e"
          % (beta, max(vals) / min(vals)))
