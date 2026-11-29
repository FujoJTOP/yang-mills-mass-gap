import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_hessian_ratio.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 1D toy integral, d=1 -> 4D lattice quantities N/A")
P("question: can ratio := Var(d_x F)/E[d2_xx F] ever exceed 1 ?")
P("  F(x,y) = -(k/2)x^2 + (g/4)x^4 + (c/2)y^2 + gamma*x*y + (delta/4)y^4")
P("  G(x) = -ln int exp(-F(x,y)) dy ;  identity G'' = E[d2_xx F] - Var(d_x F)")
P("")
k,g,c,delta = 1.0, 1.0, 1.0, 0.5
ny=8001; ymax=45.0
y=np.linspace(-ymax,ymax,ny)
nx=401; xmax=12.0; x=np.linspace(-xmax,xmax,nx)
h=x[1]-x[0]
def Gfun(xv,gamma):
    F=-(k/2)*xv*xv+(g/4)*xv**4+(c/2)*y*y+gamma*xv*y+(delta/4)*y**4
    Fm=F.min(); w=np.exp(-(F-Fm)); I=np.trapezoid(w,y); W=w/I
    d2xx_F = -k + 3.0*g*xv*xv
    dx_F   = -k*xv + g*xv**3 + gamma*y
    E_dx   = np.trapezoid(W*dx_F,y)
    Var_dx = np.trapezoid(W*(dx_F-E_dx)**2,y)
    return -(np.log(I)+(-Fm)), d2xx_F, Var_dx
P("%-8s %-8s %-12s %-14s %-14s %-12s %-10s %-10s"%("gamma","k (neg?)","G''(0)","E[d2F] mean","Var(dF) mean","ratio","min G''","P(G''>=0)"))
for gamma in (0.0,0.2,0.5,1.0,2.0,3.0,5.0,8.0,12.0,20.0,50.0):
    Gv=np.array([Gfun(xv,gamma)[0] for xv in x])
    Gpp=(-Gv[4:] + 16*Gv[3:-1] - 30*Gv[2:-2] + 16*Gv[1:-3] - Gv[:-4])/(12*h*h)
    xs=x[2:-2]
    d2s=np.array([Gfun(xv,gamma)[1] for xv in xs])
    vs =np.array([Gfun(xv,gamma)[2] for xv in xs])
    Gx=Gv[2:-2]; Gx=Gx-Gx.min(); wx=np.exp(-Gx); wx/=wx.sum()
    Ed2=float(wx@d2s); Ev=float(wx@vs)
    ratio=Ev/Ed2 if abs(Ed2)>1e-14 else float('nan')
    P("%-8.2f %-8s %-12.6f %-14.6f %-14.6f %-12.6f %-10.4f %-10.4f"%(
        gamma,("yes" if Ed2<0 else "no"),Gpp[len(Gpp)//2],Ed2,Ev,ratio,Gpp.min(),float((Gpp>=0).mean())))
P("")
P("=== identity check:  max |G'' - (E[d2F]-Var)| over the grid ===")
for gamma in (0.5,2.0,8.0):
    Gv=np.array([Gfun(xv,gamma)[0] for xv in x])
    Gpp=(-Gv[4:] + 16*Gv[3:-1] - 30*Gv[2:-2] + 16*Gv[1:-3] - Gv[:-4])/(12*h*h)
    xs=x[2:-2]
    pred=np.array([Gfun(xv,gamma)[1]-Gfun(xv,gamma)[2] for xv in xs])
    P("   gamma=%-6.2f  max|err| = %.3e"% (gamma, float(np.max(np.abs(Gpp-pred)))))
OUT.close()
