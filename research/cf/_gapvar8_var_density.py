# GAP-VAR-8 (隙-变分): exact single-plaquette defect density
# mu_beta(q<0) = (1/2)[1 - L1(beta)/I1(beta)]  (closed form, Bessel/Struve)
# also: max_beta beta*mu, gates for c_def, table.
import time
import numpy as np
from scipy.special import i1, modstruve
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

t0 = time.time()


def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


# AGENTS 7.1 : no big arrays; peak estimate
peak_bytes = 4000 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def mu_closed(beta):
    return 0.5 * (1.0 - modstruve(1, beta) / i1(beta))


def mu_quad(beta):
    num = quad(lambda q: np.exp(beta * q) * np.sqrt(max(0.0, 1 - q * q)), -1.0, 0.0, limit=400)[0]
    den = quad(lambda q: np.exp(beta * q) * np.sqrt(max(0.0, 1 - q * q)), -1.0, 1.0, limit=400)[0]
    return num / den


print("== closed form vs quadrature ==")
for beta in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
    guard()
    mc, mq = mu_closed(beta), mu_quad(beta)
    print("beta=%.3f  mu_closed=%.15e  mu_quad=%.15e  rel=%.3e  L1=%.15e I1=%.15e  ratio_mu/e^-b=%.6f"
          % (beta, mc, mq, abs(mc - mq) / mq, modstruve(1, beta), i1(beta), mc / np.exp(-beta)))

print("== table: mu, 4*beta*mu, 6*beta*mu ==")
for beta in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
    guard()
    m = mu_closed(beta)
    print("beta=%.3f  mu=%.12e  4bmu=%.12e  6bmu=%.12e" % (beta, m, 4 * beta * m, 6 * beta * m))

print("== max over beta of beta*mu, 4bmu, 6bmu ==")
for n in [1, 4, 6]:
    f = lambda b: -(n * b * mu_closed(b))
    r = minimize_scalar(f, bounds=(0.05, 12.0), method="bounded", options={"xatol": 1e-12})
    bstar = r.x
    mx = n * bstar * mu_closed(bstar)
    guard()
    print("n=%d  max(n*beta*mu)=%.12f  at beta_*=%.9f   (mu(beta_*)=%.12e)" % (n, mx, bstar, mu_closed(bstar)))

print("== gates ==")
for n in [4, 6]:
    r = minimize_scalar(lambda b: -(n * b * mu_closed(b)), bounds=(0.05, 12.0), method="bounded")
    mx = n * r.x * mu_closed(r.x)
    print("n=%d  max=%.12f   gate 2/max=%.9f   c_def=1 passes? %s" % (n, mx, 2.0 / mx, 2.0 / mx > 1.0))
print("6/e = %.12f  (old E[D]max with e^-beta, n=6)" % (6.0 / np.e))
print("4/e = %.12f  (old E[D]max with e^-beta, n=4)" % (4.0 / np.e))

print("== where does e^-beta stop being an upper bound (single plaquette)? ==")
for beta in [1.0, 1.5, 1.5708, 1.6, 2.0, 3.0, 5.0]:
    guard()
    print("beta=%.4f  mu/e^-b=%.6f  %s" % (beta, mu_closed(beta) / np.exp(-beta),
                                          "OK" if mu_closed(beta) <= np.exp(-beta) else "EXCEEDS"))

print("== large-beta asymptotics: mu / (sqrt(2 beta/pi) e^-beta) ==")
for beta in [2.0, 5.0, 10.0, 20.0]:
    guard()
    asym = np.sqrt(2 * beta / np.pi) * np.exp(-beta)
    print("beta=%.2f  mu/asym=%.9f" % (beta, mu_closed(beta) / asym))

print("elapsed %.2fs" % (time.time() - t0))
