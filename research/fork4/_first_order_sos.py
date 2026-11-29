import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R132 (round 26): first order in beta_t => T = M_f^2 (a PRODUCT of local factors)")
print("="*78)
print()
print("  at beta_t = 0:  T = M_f^2 = exp(2 beta_s Sigma) = prod_p X_p ,  X_p = exp(2 beta_s chi_p)")
print("  question: is  cI - prod_p X_p  a sum of LOCAL PSD terms ?")
print()
print("  === telescoping, commuting case ===")
print("  if the X_p commute and are contractions (0<=X_p<=I) with ||X_p||=1:")
print("     I - prod_p X_p = sum_p (1-X_p) prod_{p'>p} X_{p'}     each term PSD  [T]")
n=4
x=np.array([0.9,0.7,0.8,0.95])
print("     numeric: I - prod x = %.10f ; sum_p (1-x_p)prod_{>p} x = %.10f"%(1-np.prod(x),sum((1-x[i])*np.prod(x[i+1:]) for i in range(n))))
print()
print("  === but plaquettes OVERLAP => X_p do NOT commute ===")
rng=np.random.default_rng(9)
d=4
def rnd_pos():
    A=rng.normal(size=(d,d)); A=(A+A.T)/2
    w,V=np.linalg.eigh(A); w=np.abs(w)+0.1
    return V@np.diag(w/np.max(w))@V.T
X1=rnd_pos(); X2=rnd_pos()
print("     ||[X1,X2]|| = %.6f   (nonzero => overlapping plaquettes)"%np.linalg.norm(X1@X2-X2@X1))
print()
print("  non-commutative telescoping:  I - X1 X2 = (I-X1)X2 + (I-X2)")
P=(np.eye(d)-X1)@X2 + (np.eye(d)-X2)
print("     || (I - X1X2) - [ (I-X1)X2 + (I-X2) ] || = %.3e   (identity holds)"%np.linalg.norm((np.eye(d)-X1@X2)-P))
print("     but the term (I-X1)X2 is NOT symmetric: ||M-M^T|| = %.6f"%np.linalg.norm((np.eye(d)-X1)@X2-((np.eye(d)-X1)@X2).T))
print("     => it is not of the form A^*A, and not PSD.")
ev=np.linalg.eigvalsh(((np.eye(d)-X1)@X2+((np.eye(d)-X1)@X2).T)/2)
print("     symmetrised term eigenvalues:",np.round(ev,6).tolist())
print("     min eigenvalue = %+.6f  (negative => NOT PSD)"%ev.min())
print()
print("  === the operator-order test: is I - X1X2 in the SOS cone of {A^*A}? ===")
# I - X1 X2 is not symmetric at all if X1,X2 don't commute
G=np.eye(d)-X1@X2
print("     || G - G^T || = %.6f   => G is NOT self-adjoint!"%np.linalg.norm(G-G.T))
print("     an SOS  sum A^*A  is ALWAYS self-adjoint and PSD.")
print("     => G cannot equal an SOS.  [T]")
print()
print("  === the correct symmetric object ===")
# the physically relevant operator is T = M_f K M_f with K=self-adjoint, so T IS self-adjoint
# at beta_t=0, T = M_f^2 which is DIAGONAL => self-adjoint. The product above was the wrong model.
print("  at beta_t=0, T = M_f^2 is DIAGONAL (a multiplication operator) => self-adjoint.")
print("  its local factors X_p = exp(2 beta_s chi_p) are DIAGONAL in the field basis, hence COMMUTE.")
print("  => the {X_p} DO commute at beta_t=0!  the non-commutativity enters only at O(beta_t).")
print()
print("  so at beta_t=0 the telescoping DOES give a PSD sum:")
print("     I - prod_p x_p = sum_p (1-x_p) prod_{p'>p} x_{p'}   with 1-x_p >= 0 iff x_p <= 1,")
print("     i.e. iff chi_p >= 0, i.e. iff Re tr U_p >= 0.  NOT always true.")
print("  => normalise: x_p = X_p / ||X_p||, then 1 - x_p >= 0 always.  [T]")
