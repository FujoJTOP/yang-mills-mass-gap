import io,sys,re
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
t=open(r"C:\Users\hooya\Downloads\Lecture1_TEXT.txt",encoding="utf-8").read()
print("Lecture1 chars:",len(t))
print("="*70)
for kw in ["Symanzik","improvement","p4","p^4","p 4","artifact","Lüscher","Weisz","Lambda","Lambda_L","string tension","1-loop","one-loop","perturb"]:
    print("  %-16s hits=%d"%(kw,len(re.findall(re.escape(kw),t,re.I))))
print("="*70)
print("--- contexts: Symanzik ---")
for m in re.finditer("Symanzik",t,re.I):
    i=m.start(); print("...",t[max(0,i-350):i+450].replace("\n"," "),"...\n")
