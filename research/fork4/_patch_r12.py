import io
p="docs/FORK4-R12-EFFECTIVE-MASS-FORM.md"
t=io.open(p,encoding="utf-8").read()
old="**`{\\rm Var}(q)`** | **\u53ea\u7ed9\u4e0a\u754c** |"
i=t.find(old)
print("Var(q) row found at",i)
# append row 8 after the Var(q) row block
marker="R36 |"
j=t.find(marker)
print("R36 marker at",j)
if j>0:
    # find end of that line
    k=t.find("\n",j)
    row8="\n**\u66f2\u7387 / LSI\uff08`\\Gamma_2`\uff09** | **\u9879\u76ee\u5df2\u5173\u95ed** | **`\\Gamma_2={\\rm Ric}_{\\mathcal A}+{\\rm Hess}_{\\mathcal A}S_W\\approx-2.0\\lt0$`\uff08YM\uff09\uff1b\u81ea\u7531 Maxwell `\\ge0$` \u4f46\u53ea\u8ba4\u8bc1\u81ea\u7531\u683c\u70b9\u9699 | \u6ce8\u518c\u8868 A5 / R43 |"
    t=t[:k]+row8+t[k:]
    io.open(p,"w",encoding="utf-8").write(t)
    print("row 8 appended")
else:
    print("MARKER MISS")
