import fitz, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
for f in [r"C:\Users\hooya\Downloads\Lecture1.pdf"]:
    d=fitz.open(f)
    out="".join("\n--- page %d ---\n"%(i+1)+p.get_text() for i,p in enumerate(d))
    open(f.replace(".pdf","_TEXT.txt"),"w",encoding="utf-8").write(out)
    print(f,"pages",d.page_count,"chars",len(out))
print()
t=open(r"C:\Users\hooya\Downloads\Europlex_Renormalization_MConstantinou_lecture4_TEXT.txt",encoding="utf-8").read()
import re
print("="*78); print("EUROPLEX: search for artifact / p^4 terms"); print("="*78)
for kw in ["artifact","p4","p 4","3/80","C2","10","5/48","Symanzik","one-loop","1-loop","gluon"]:
    idx=[m.start() for m in re.finditer(re.escape(kw),t)]
    print("  %-12s hits=%d"%(kw,len(idx)))
print()
i=t.find("3/80")
print("--- context around '3/80' ---")
print(t[max(0,i-1200):i+600] if i>=0 else "NOT FOUND")
