import numpy as np
print("=== final consistency check of the current chain ===")
print()
print("  CURRENT GAP LIST (after round 74):")
print("   (C1)+(C2) <== [(I1) = (H-UV)] UV  +  [(I3f)] IR")
print()
print("  (I1):   sup_a |c_art(a)| < inf     [U]  (fork 3; residual: optimal truncation/Borel)")
print("  (I3f):  m_lattice/sqrt(sigma_lattice) -> C-prime in (0,inf)   [U]  (fork 4)")
print()
print("  OS AXIOM STATUS (after round 74):")
rows=[("OS1  (O(4) invariance)","[U]","= (H-rot) = (I1) content","fork3 Thm5"),
      ("OS2  (reflection positivity)","[T]","",""),
      ("OS3  (symmetry)","[T]","",""),
      ("OS0a (temperedness)","[T]","lattice observables bounded",""),
      ("OS0b (analyticity)","[T]","given OS1 (OS2 transfer matrix)","round 73"),
      ("OS0c (growth)","[T]","given (C2)",""),
      ("OS4  (clustering)","[T]","given (C2)",""),
      ("(E0p) linear growth","[T]","sigma_n=(2C)^n","round 71")]
for a,b,c,d in rows:
    print("   %-30s %-6s %-36s %s"%(a,b,c,d))
print()
print("  => exactly TWO [U]: OS1(=I1) and (I3f).  Which docs agree?")
print("     FORK2-CLEAN-STATE.md  S1        : (I1)+(I3f)      OK")
print("     REVISED-GAP-LIST.md   74.2      : (I1)+(I3f)      OK")
print("     INTEGRATED-CHAIN-THREE-GAPS.md  : OLD (3 gaps)    SUPERSEDED by fork4 R16-R17")
print()
print("  => action: mark INTEGRATED-CHAIN-THREE-GAPS.md as superseded")
