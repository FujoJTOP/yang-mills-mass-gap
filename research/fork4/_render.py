import pymupdf
d=pymupdf.open(r"C:\Users\hooya\Downloads\Europlex_Renormalization_MConstantinou_lecture4.pdf")
for i in (32,33,34):
    p=d[i]
    pix=p.get_pixmap(dpi=170)
    out=r"D:\Dev\math\research\fork4\_europlex_p%d.png"%(i+1)
    pix.save(out)
    print(out, pix.width, pix.height)
