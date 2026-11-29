import numpy as np
from scipy.linalg import expm
print("EST PEAK: 0.01 GB")
print("="*78)
print("R134 (round 28): the EXACT value of dm/dbeta_s at beta_s = 0")
print("="*78)
print()
print("  at beta_s=0:  T = K ,  eigenvectors = the rep-basis product states")
print("  => <Sigma>_k = <psi_k|Sigma|psi_k>")
print("  Weingarten: <U_l> = 0 in any fixed-rep state  (R123)")
print("  => <tr(U_1U_2U_3U_4)> = sum over contractions of <U_1><U_2><U_3><U_4> = 0")
print("  => <Sigma>_k = 0  for ALL rep-basis states, in particular for k=1,2.")
print()
print("  eigenvalue derivative:  dlambda_k/dbeta_s = 2 lambda_k <Sigma>_k")
print("  => dlambda_k/dbeta_s |_0 = 0   for all k")
print("  => dm/dbeta_s |_0 = 0.")
print()
print("  NOTE: dT/dbeta_s = Sigma K + K Sigma != 0 at beta_s=0 (since [Sigma,K]!=0),")
print("  but an operator derivative being nonzero does NOT force the eigenvalue")
print("  derivative to be nonzero.  R121 sec4 made exactly this invalid inference.")
print()
print("  === numeric check on the exactly solvable off-diagonal model (R125) ===")
print("  Sigma = v * sigma_x ,  K = diag(1,t) ,  T = exp(bs*Sigma) K exp(bs*Sigma)")
print("  closed form: T = [[c^2+s^2 t, cs(1+t)],[cs(1+t), s^2+c^2 t]] , c=cosh(bs v), s=sinh(bs v)")
def m_of(bs,v,t):
    c=np.cosh(bs*v); s=np.sinh(bs*v)
    T=np.array([[c*c+s*s*t, c*s*(1+t)],[c*s*(1+t), s*s+c*c*t]])
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0]), T
v=1.0; t=0.3
print("  %-10s %-16s %-18s"%("bs","m(bs)","dm/dbs (numeric)"))
for bs in (0.0,0.05,0.2,0.5,1.0,2.0):
    h=1e-6
    m0,_=m_of(bs,v,t); mp,_=m_of(bs+h,v,t); mm,_=m_of(bs-h,v,t)
    num=(mp-mm)/(2*h) if bs>0 else (mp-m0)/h
    print("  %-10.2f %-16.10f %-18.3e"%(bs,m0,num))
print()
print("  => dm/dbs -> 0 as bs -> 0.  The derivative VANISHES at beta_s=0.  [T]")
print()
print("  === why: the eigenvector-derivative argument ===")
b0=0.0
c=np.cosh(b0*v); s=np.sinh(b0*v)
T=np.array([[c*c+s*s*t, c*s*(1+t)],[c*s*(1+t), s*s+c*c*t]])
print("  T at bs=0 = [[%.6f, %.6f],[%.6f, %.6f]]  (diagonal: %.1e off-diagonal)"%(T[0,0],T[0,1],T[1,0],T[1,1],abs(T[0,1])))
print("  eigenvectors = e_1, e_2 exactly => <Sigma> = <e_i|v sigma_x|e_i> = 0  (exactly)")
print("  hence dlambda/dbs = 0 exactly.  [T]")
print()
print("  === consequence ===")
print("  dm/dbeta_s |_{beta_s=0} = 0   in the gauge theory too (Sigma is off-diagonal")
print("     in the rep basis for the even sectors, R125, and Weingarten kills the rest).")
print("  => R121 sec4's 'correction' of R117 sec5 was WRONG and must be retracted.")
