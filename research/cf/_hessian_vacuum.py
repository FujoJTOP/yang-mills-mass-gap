import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_hessian_vacuum.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 1D toy integral, d=1 -> 4D lattice quantities N/A")
P("CORRECTION to FORK4-R46: evaluate G'' at the VACUUM x_* (argmin G), not x-averaged")
P("  condition for mass gap: G''(x_*) = E[d2F|x_*] - Var(dF|x_*) > 0")
P("")
k,g,c,delta = 1.0, 1.0, 1.0, 0.5
ny=12001; ymax=60.0
y=np.linspace(-ymax,ymax,ny)
nx=20001; xmax=8.0
x=np.linspace(-xmax,xmax,nx); h=x[1]-x[0]
def parts(xv,gamma):
    F=-(k/2)*xv*xv+(g/4)*xv**4+(c/2)*y*y+gamma*xv*y+(delta/4)*y**4
    Fm=F.min(); w=np.exp(-(F-Fm)); I=np.trapezoid(w,y); W=w/I
    d2xx_F = -k + 3.0*g*xv*xv
    dx_F   = -k*xv + g*xv**3 + gamma*y
    E_dx   = np.trapezoid(W*dx_F,y)
    Var_dx = np.trapezoid(W*(dx_F-E_dx)**2,y)
    return -(np.log(I)+(-Fm)), d2xx_F, Var_dx, E_dx
P("%-8s %-10s %-12s %-12s %-12s %-10s %-10s"%("gamma","x_*","G''(x_*)","E[d2F|x_*]","Var|x_*","ratio_vac","sign"))
bad=0
for gamma in (0.0,0.2,0.5,1.0,2.0,3.0,5.0,8.0,12.0,20.0,50.0,100.0):
    Gv=np.array([parts(xv,gamma)[0] for xv in x])
    i=int(np.argmin(Gv)); xs=x[i]
    Gpp=(-Gv[i+2]+16*Gv[i+1]-30*Gv[i]+16*Gv[i-1]-Gv[i-2])/(12*h*h) if 2<=i<nx-2 else float('nan')
    _,d2,var,Edx=parts(xs,gamma)
    rv=var/d2 if abs(d2)>1e-14 else float('nan')
    ok = "POS" if Gpp>0 else "NEG"
    if Gpp<=0: bad+=1
    P("%-8.2f %-10.5f %-12.6f %-12.6f %-12.6f %-10.6f %-10s"%(gamma,xs,Gpp,d2,var,rv,ok))
P("")
P("=== summary: # of gamma with G''(x_*) <= 0 : %d / 12 ==="%bad)
P("")
P("=== also: is E[d_x F | x_*] = 0 (stationarity) ? ===")
for gamma in (0.0,2.0,20.0):
    Gv=np.array([parts(xv,gamma)[0] for xv in x]); i=int(np.argmin(Gv)); xs=x[i]
    _,_,_,Edx=parts(xs,gamma)
    P("   gamma=%-6.1f  x_*=%.5f  E[d_xF|x_*] = %+.3e"%(gamma,xs,Edx))
OUT.close()
