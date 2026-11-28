import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="**\u5269\u4e00\u6761**\u7eaf UV**\u9648\u8ff0\u672a\u8bc1\uff1a`\\sup_{a\\le a_0}a\\Delta_a\\lt\\infty$`\uff08\u683c\u70b9\u9699\u5728\u683c\u70b9\u5355\u4f4d\u4e0b\u4e0d\u53d1\u6563\uff09\u3002**"
new=("**\u5269\u4e00\u6761\u7eaf UV \u9648\u8ff0\uff1a`\\sup_{a\\le a_0}a\\Delta_a\\lt\\infty$`\u3002**\n\n"
"**\u2605 R51 \u5df2\u628a\u5b83**\u964d\u7ea7**\uff08\u53d8\u5206\u539f\u7406\uff09\uff1a\u53d6\u53bb\u5747\u503c\u7684 plaquette `\\psi=(\\mathcal O_x-\\langle\\mathcal O\\rangle)\\Omega\\perp\\Omega$`\uff0c**\n\n"
"$$\\lambda_1\\ \\ge\\ R(a)=\\frac{\\langle\\mathcal O(0)\\mathcal O(a)\\rangle_a-\\langle\\mathcal O\\rangle^{2}}{\\langle\\mathcal O^{2}\\rangle-\\langle\\mathcal O\\rangle^{2}}\\ \\longrightarrow\\ 1$$\n\n"
"$$\\boxed{\\ \\Longrightarrow\\ a_n\\Delta_{a_n}\\le-\\ln R(a_n)\\to0\\qquad\\textbf{`[T]$`\uff08\u7ed9\u5b9a\u77ed\u8ddd\u8fde\u7eed\u6027\uff09}}$$\n\n"
"**\u2192 \u7b2c\u4e09\u6761 `[U]$` \u964d\u4e3a**\u77ed\u8ddd\u4e24\u70b9\u51fd\u6570\u8fde\u7eed\uff08`C^{0}$`\uff09**\u3002**\n")
if old in s:
    s=s.replace(old,new,1); io.open(f,"w",encoding="utf-8").write(s); print("6.12 updated with R51")
else: print("anchor miss")
