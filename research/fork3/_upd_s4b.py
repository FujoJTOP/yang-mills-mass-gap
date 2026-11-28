import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="**\u516b\u6b65\u8bc1\u660e\u94fe\uff08\u5168 `[T]$`\uff09\uff1a**"
new = ("**\u4e09\u6bb5\u8986\u76d6\uff08\u5168 `[T]$`\uff0cR40 + R43 + R44 + R45\uff09\uff1a**\n\n"
"| `S$` \u533a\u95f4 | \u754c | \u4f9d\u636e |\n|---|---|---|\n"
"`[0,1]$` | `f\\le\\frac14G(S)\\le\\frac14G(1)$`\uff08`G$` \u9012\u589e\uff09 | R40 |\n"
"`[1,2]$` | `f\\le\\frac14G_2(S)\\le\\frac14G_2(1)$\uff0c`T_{\\max}(S)=\\frac{\\pi^{2}}{4}+\\arcsin^{2}\\sqrt{S-1}$` | R44 + R45 |\n"
"`[2,4]$` | `f\\le\\frac{1}{4S}\\le\\frac18\\lt\\frac14-\\frac1{\\pi^{2}}$` | R43 |\n\n"
"**\u5176\u4e2d `\\max_{S\\in[1,2]}G_2=G_2(1)$ \u7531 `\\arcsin t\\le\\frac{\\pi}{2}t$`\uff08\u51f8\u6027\uff09\u8bc1\u5f97\uff1a**\n\n"
"$$A(v)B(v)\\le\\frac{\\pi^{2}}{4}(1+v)\\Big(\\frac{4}{\\pi^{2}}-\\frac{v}{1+v}\\Big)=1-\\Big(\\frac{\\pi^{2}}{4}-1\\Big)v\\le1$$\n\n"
"**\u7b49\u53f7\u5728 `x=(\\pi/2,0,0,0)$` \u8fbe\u5230\uff08`S=1$`\u3001`T=\\pi^{2}/4$`\uff09\u3002**\n\n"
"### \u516b\u6b65\u94fe\uff08R40\uff0c\u9002\u7528\u4e8e `S\\le1$`\uff09\n")
if old in s:
    s=s.replace(old,new,1)
    io.open(f,"w",encoding="utf-8").write(s); print("CONSOLIDATED updated")
else:
    print("anchor miss")
