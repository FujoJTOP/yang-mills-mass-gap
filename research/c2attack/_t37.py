import numpy as np
def check(beta,N=2000):
    th=(np.arange(N)+0.5)*np.pi/N; dth=np.pi/N
    # test normalization of kernel for several psi
    for ps in [0.3,1.0,1.5708,2.5,3.0]:
        I=np.zeros(N)
        for i,t in enumerate(th):
            lo=abs(ps-t); hi=min(np.pi, ps+t, 2*np.pi-ps-t)
            if hi<=lo: I[i]=0.0; continue
            # integral of e^{beta cos e} sin e de from lo to hi = -(1/beta)(e^{beta cos hi}-e^{beta cos lo})
            I[i]=-(np.exp(beta*np.cos(hi))-np.exp(beta*np.cos(lo)))/beta
        integ=np.sum(np.sin(th)**3 * I)*dth/(2*np.pi*np.sin(ps))  # factor 2/pi * 1/(2 sin ps)
        print("  beta=%s psi=%.3f  integral=%.8f"%(beta,ps,integ))
check(1.0); check(10.0)
