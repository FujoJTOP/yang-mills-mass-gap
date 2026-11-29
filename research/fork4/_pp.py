import fitz, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
d=fitz.open(r"C:\Users\hooya\Downloads\Europlex_Renormalization_MConstantinou_lecture4.pdf")
for i in range(30,42):
    if i>=d.page_count: break
    p=d[i]
    t=p.get_text()
    imgs=p.get_images()
    print("="*70)
    print("page",i+1,"| chars",len(t),"| images",len(imgs))
    print("="*70)
    print(t.replace("\n"," | ")[:900])
    print()
