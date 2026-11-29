import fitz, sys
for f in [r"C:\Users\hooya\Downloads\Europlex_Renormalization_MConstantinou_lecture4.pdf",
          r"C:\Users\hooya\Downloads\Lecture1.pdf"]:
    d=fitz.open(f)
    print("="*78)
    print(f, "pages:", d.page_count)
    print("="*78)
    txt=[]
    for i,p in enumerate(d):
        txt.append("\n--- page %d ---\n"%(i+1)+p.get_text())
    out="".join(txt)
    outp=f.replace(".pdf","_TEXT.txt")
    open(outp,"w",encoding="utf-8").write(out)
    print("chars:",len(out),"-> saved",outp)
    print(out[:1500])
    print()
