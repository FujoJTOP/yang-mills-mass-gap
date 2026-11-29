import io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
# k=1 group values copied from the run outputs (relative Cov/Var)
data = {
 1.00: [2.414033e-01,2.414048e-01,2.414033e-01,2.414048e-01,2.414034e-01,2.414034e-01,2.414014e-01,2.414014e-01],
 1.25: [2.46715048e-01,2.46717024e-01],
 1.75: [2.49544894e-01,2.49548459e-01],
 2.00: [2.49781016e-01,2.50014146e-01],
}
k2 = {
 1.00: [4.995446e-01,4.995439e-01],
 1.25: [4.99946551e-01,4.99950923e-01],
 1.75: [4.99996116e-01,5.00002872e-01],
 2.00: [4.99787078e-01,5.00207410e-01],
}
print("=== k=1 group: relative spread  (max-min)/mean ===")
for b in sorted(data):
    v=data[b]; m=sum(v)/len(v)
    print("  beta=%.2f  n=%d  mean=%.10e  abs spread=%.3e  REL SPREAD=%.3e"%(b,len(v),m,max(v)-min(v),(max(v)-min(v))/m))
print("")
print("=== k=2 group ===")
for b in sorted(k2):
    v=k2[b]; m=sum(v)/len(v)
    print("  beta=%.2f  n=%d  mean=%.10e  abs spread=%.3e  REL SPREAD=%.3e"%(b,len(v),m,max(v)-min(v),(max(v)-min(v))/m))
print("")
print("=== float64 noise floor estimate for Cov/Var ===")
print("  Var is computed as pair - means^2 with pair ~ 1  => absolute error ~ 1e-16")
for b,var in ((1.00,1.059931e-4),(1.25,5.029084e-6),(1.75,1.217644e-8),(2.00,6.043290e-10)):
    print("  beta=%.2f  Var=%.4e  => REL noise floor on Cov/Var ~ %.2e"%(b,var,1e-16/var))
