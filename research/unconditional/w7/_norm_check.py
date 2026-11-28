import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
def chi(j,t):
    s=np.sin(t); a=(2*j+1)*t
    return np.where(np.abs(s)>1e-14, np.sin(a)/np.where(np.abs(s)>1e-14,s,1.0), (2*j+1.0))
def I(n,z): return ive(n,z)*np.exp(z)          # true I_n
def Iv(n,z): return ive(n,z)                   # scipy ive = I_n * exp(-|z|)

print("=== which identity is right?  test at fork-2's own points ===")
print("%-6s %-6s %-16s %-16s %-16s %-16s"%("beta","theta","S_true(2I_n/b)","e^{b cos}","S_ive(2*ive/b)","e^{b(cos-1)}"))
for b in (0.5,1.0,2.0,5.0):
    for th in (0.3,1.5,np.pi):
        S_true=0.0; S_ive=0.0
        for n in range(1,160):
            j=(n-1)/2.0
            S_true+= n*(2.0*I(n,b)/b)*chi(j,th)
            S_ive += n*(2.0*Iv(n,b)/b)*chi(j,th)
        e1=np.exp(b*np.cos(th)); e2=np.exp(b*(np.cos(th)-1.0))
        print("%-6.2f %-6.3f %-16.10e %-16.10e %-16.10e %-16.10e"%(b,th,S_true,e1,S_ive,e2))
print()
print("=== conclusion ===")
print("  S_true  matches  e^{b cos}      ?  ")
for b in (0.5,1.0,2.0,5.0):
    for th in (0.3,1.5):
        S=sum(n*(2.0*I(n,b)/b)*chi((n-1)/2.0,th) for n in range(1,160))
        print("    beta=%.1f theta=%.2f : |S - e^{b cos}| = %.3e ; |S - e^{b(cos-1)}| = %.3e"%(
            b,th,abs(S-np.exp(b*np.cos(th))),abs(S-np.exp(b*(np.cos(th)-1.0)))))
print()
print("  S_ive   matches  e^{b(cos-1)}   ? (i.e. is fork-2's LHS the ive-version?)")
for b in (0.5,1.0,2.0,5.0):
    th=0.3
    S=sum(n*(2.0*Iv(n,b)/b)*chi((n-1)/2.0,th) for n in range(1,160))
    print("    beta=%.1f : |S_ive - e^{b cos}|=%.3e  |S_ive - e^{b(cos-1)}|=%.3e"%(b,abs(S-np.exp(b*np.cos(th))),abs(S-np.exp(b*(np.cos(th)-1.0)))))
print()
print("=== fork-2's reported LHS at beta=0.5,theta=0.3 was 0.97792 ; true I_n sum = %.6f ; ratio = %.6f (=e^beta=%.6f)"%(
    sum(n*(2.0*I(n,0.5)/0.5)*chi((n-1)/2.0,0.3) for n in range(1,160)),
    sum(n*(2.0*I(n,0.5)/0.5)*chi((n-1)/2.0,0.3) for n in range(1,160))/0.97792, np.exp(0.5)))
