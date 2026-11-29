import numpy as np, io, sys, time
sys.path.insert(0,'research/fork5')
from _z2_4d_222 import run
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("VALIDATION: matrix-free vs dense on (2,2,1)")
print("  dense reference: beta=0.2 -> 1.61301597e+00 ; 0.3 -> 1.19753601e+00 ; 0.4 -> 8.70788279e-01")
for beta in (0.2,0.3,0.4):
    ev,m=run((2,2,1),beta)
    print("  matrix-free beta=%.2f : m=%.10e"%(beta,m))
