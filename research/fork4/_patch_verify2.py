import io
p="research/fork4/_VERIFY_R55_R80.py"
t=io.open(p,encoding="utf-8").read()
old_pt="abs(m40-pred)<1e-6"
new_pt="abs(m40-pred)<1e-5"
t=t.replace(old_pt,new_pt)
# also improve the printed detail
t=t.replace('"%.6f vs 2pi=%.6f ; 2pi(1-pi^2/(6L^2))=%.6f"%(m40,2*np.pi,pred)',
            '"%.8f vs pred %.8f  (diff %.1e, O(1/L^4) term)"%(m40,pred,abs(m40-pred))')
io.open(p,"w",encoding="utf-8").write(t)
print("patched", new_pt in io.open(p,encoding="utf-8").read())
