import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.05 GB")
print("="*78)
print("R191 (round 89): sign of d m / d beta_s in the exact two-level model (R125)")
print("="*78)
print()
print("  R125 closed form:  T = [[c^2+s^2 t, cs(1+t)],[cs(1+t), s^2+c^2 t]]")
print("     c = cosh(beta_s v), s = sinh(beta_s v), t = one-link lambda_1/2/lambda_0")
print()
def chars(th,j):
    if abs(np.sin(th/2))<1e-12: return 2*j+1.0
    return np.sin((j+0.5)*th)/np.sin(th/2)
s0,_=quad(lambda t: np.sin(t/2)**2,0,2*np.pi); NORM=1.0/(s0*4*np.pi)
def lam(j,b):
    f=lambda th: np.sin(th/2)**2*4*np.pi*NORM*np.exp(b*np.cos(th/2))*chars(th,j)
    v,_=quad(f,0,2*np.pi,limit=600); return v/(2*j+1.0)
def t_of(bt):
    return lam(0.5,bt)/lam(0,bt)
def m_twolevel(bs,t,v):
    c=np.cosh(bs*v); s=np.sinh(bs*v)
    T=np.array([[c*c+s*s*t, c*s*(1+t)],[c*s*(1+t), s*s+c*c*t]])
    w=np.linalg.eigvalsh(T)
    return -np.log(w[0]/w[1]), w
print("  checking: at beta_s=0 the model must reproduce m = -ln t")
for bt in (2.0,8.0):
    t=t_of(bt); m0,_=m_twolevel(0.0,t,1.0)
    print("    beta_t=%-5.1f t=%.8f  m(beta_s=0)=%.10f  -ln t=%.10f"%(bt,t,m0,-np.log(t)))
print()
print("  --- now vary beta_s at fixed beta_t (v=1) ---")
for bt in (2.0,8.0):
    t=t_of(bt)
    print("  beta_t=%.1f (t=%.6f):"%(bt,t))
    print("    %-10s %-14s %-14s"%("beta_s","m","d m/d beta_s (num)"))
    prev=None
    for bs in (0.0,0.25,0.5,1.0,2.0,4.0):
        m,w=m_twolevel(bs,t,1.0)
        d=""
        if prev is not None:
            d="%+.6f"%((m-prev[0])/(bs-prev[1]))
        print("    %-10.2f %-14.10f %-14s"%(bs,m,d))
        prev=(m,bs)
    print()
print("  => if the derivative is POSITIVE, m INCREASES with beta_s (contradicting R136).")
print("     if NEGATIVE, R136 is confirmed and R125's reading was wrong.")
