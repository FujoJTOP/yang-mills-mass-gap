# -*- coding: utf-8 -*-
# 自由理论 toron 隙与窗顶指数账（最终版）
# 归一：S^(2)=(1/(2g^2))sum(F^a)^2, beta=4/g^2; 常数模 M=L^3/g^2;
#       群度规 |A|^2=sum(A^a)^2 => SU(2)=S^3 半径 2, -Delta 谱 l(l+2)/4;
#       物理(共轭不变)扇区最低 l=2 => lambda_1=2;  omega_toron = lambda_1/(2M) = g^2/L^3 = 4/(beta L^3)
import numpy as np
g = 3*np.pi**2/11; q = 51/121; L0ref = 453.1; bK = 2.3 - np.log(L0ref)/g
print("gamma*=%.12f q=%.12f beta_K=%.6f  1/L0 = %.6f*beta^(-q)*a(beta) (Lambda=1)" % (g,q,bK,np.exp(g*bK)))
print("%5s %11s %11s %11s %11s %11s %11s" % ("beta","L0","C_h","C_h/(1/a)","C_toron","free gap","free/a"))
for beta in [2.3,3.0,5.0,10.0]:
    L = np.exp(g*(beta-bK)); g2 = 4.0/beta
    Ch = 1.0/(beta*np.sin(np.pi/L)**2)
    Ct = beta*L**3/4.0                      # 1/omega_toron
    free = g2/L**3                          # = 4/(beta L^3)
    a = np.exp(-g*beta)*beta**q
    tgt = 1.0/a
    print("%5.1f %11.3e %11.3e %11.3e %11.3e %11.3e %11.3e   a/free=%.3e" % (beta,L,Ch,Ch/tgt,Ct,free,free/a,a/free))
print()
print("check exponents: ln(free/a) vs -2*gamma*beta")
for beta in [2.3,10.0]:
    L=np.exp(g*(beta-bK)); free=(4.0/beta)/L**3; a=np.exp(-g*beta)*beta**q
    print("  beta=%.1f: ln(free/a)=%.4f  -2*gamma*beta=%.4f" % (beta,np.log(free/a),-2*g*beta))
