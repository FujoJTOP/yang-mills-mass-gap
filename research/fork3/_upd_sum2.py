import io
f=r"docs/FORK3-FINAL-SUMMARY.md"
s=io.open(f,encoding="utf-8").read()
old="**\u5269\u4e00\u6761\u7eaf UV \u9648\u8ff0\uff1a`\\sup_a a\\Delta_a\\lt\\infty$`\u3002**"
new=("**\u2605 R51 \u5df2\u964d\u7ea7\uff08\u53d8\u5206\u539f\u7406\uff09\uff1a\u53d6\u53bb\u5747\u503c plaquette `\\psi\\perp\\Omega$`\uff0c**\n\n"
"$$\\lambda_1\\ge R(a)=\\frac{\\langle\\mathcal O(0)\\mathcal O(a)\\rangle_a-\\langle\\mathcal O\\rangle^{2}}{\\langle\\mathcal O^{2}\\rangle-\\langle\\mathcal O\\rangle^{2}}\\to1\\ \\Longrightarrow\\ a_n\\Delta_{a_n}\\le-\\ln R(a_n)\\to0$$\n\n"
"**\u2192 \u7b2c\u4e09\u6761 `[U]$` = **\u77ed\u8ddd\u4e24\u70b9\u51fd\u6570\u8fde\u7eed\uff08\u5f52\u4e00\u5316\uff0c`C^{0}$`\uff09**\u3002**\n")
if old in s:
    s=s.replace(old,new,1); io.open(f,"w",encoding="utf-8").write(s); print("summary updated")
else: print("anchor miss")
