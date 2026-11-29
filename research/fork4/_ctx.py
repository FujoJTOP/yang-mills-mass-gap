import io,sys,re
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
t=open(r"C:\Users\hooya\Downloads\Europlex_Renormalization_MConstantinou_lecture4_TEXT.txt",encoding="utf-8").read()
print("="*78); print("EUROPLEX -- contexts of 'artifact'"); print("="*78)
for m in re.finditer("artifact",t):
    i=m.start(); print("...",t[max(0,i-400):i+400].replace("\n"," "),"...\n")
print("="*78); print("EUROPLEX -- contexts of '1-loop'"); print("="*78)
for m in re.finditer("1-loop",t):
    i=m.start(); print("...",t[max(0,i-300):i+300].replace("\n"," "),"...\n")
print("="*78); print("LECTURE1 -- first 2500 chars"); print("="*78)
l=open(r"C:\Users\hooya\Downloads\Lecture1_TEXT.txt",encoding="utf-8").read()
print(l[:2500])
