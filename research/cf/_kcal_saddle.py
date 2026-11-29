import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.02 GB")
print("Saddle-point asymptotic of Kcal(W,V):  claim  -ln Kcal ~ beta*sqrt(W^2+V^2)")
def Kcal(W,V,beta):
    def f(t):
        s=np.sin(t/2); x=beta*s*V
        g=1.0 if abs(x)<1e-12 else np.sinh(x)/x
        return np.sin(t/2)**2*np.exp(beta*W*np.cos(t/2))*g
    v,_=quad(f,0,2*np.pi,limit=800)
    return v/np.pi
print("  %-6s %-6s %-6s %-16s %-16s %-14s"%("beta","W","V","-ln Kcal","beta*sqrt(W2+V2)","ratio"))
for beta in (4.0,8.0):
    for (W,V) in ((1.0,1.0),(2.0,1.0),(1.5,2.0),(0.5,0.5)):
        m=-np.log(Kcal(W,V,beta)); pred=beta*np.sqrt(W*W+V*V)
        print("  %-6.1f %-6.2f %-6.2f %-16.8f %-16.8f %-14.6f"%(beta,W,V,m,pred,m/pred))
