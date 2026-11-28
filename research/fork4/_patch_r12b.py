import io
p="docs/FORK4-R12-EFFECTIVE-MASS-FORM.md"
t=io.open(p,encoding="utf-8").read()
anchor="**\u8c03\u548c\u529b\uff0f\u7535\u5bfc**"
# insert a global attribution note right after the 8-row table ends (before the boxed summary)
import re
m=re.search(r"\*\*\u66f2\u7387 / LSI\uff08`\\Gamma_2`\uff09\*\*.*?\n", t)
print("route8 row found:", bool(m))
note = """
**\u26a0\ufe0f \u7b2c 45 \u8f6e\u5f52\u56e0\u66f4\u6b63\uff1a\u4e0a\u8868 8 \u7c7b\u91cc **6 \u7c7b\u4e0e\u9879\u76ee\u5df2\u6709\u7684\u300cH1 \u4e03\u8def\u300d\u91cd\u53e0**\uff08`docs/yang-mills-frontier.md` \u00a718\uff1aQ1 \u975e\u963f\u8d1d\u5c14\u7ea2\u5916\u754c `[NG]`\u3001Q4 Bakry\u2013\u00c9mery+`\\Gamma_2`\u3001Q6 \u903b\u8f91\u5730\u4f4d\u3001Q7 \u7b2c\u516d\u7269\u79cd\uff09\u3002

$$\\boxed{\\ gap\\Rightarrow H1\\ (\\textbf{\u9879\u76ee Q6 \u5df2\u8bc1})\\quad\\Longrightarrow\\quad \\textbf{\u8bc1\u4e0d\u51fa }H1\\textbf{ \u7684\u5de5\u5177\u4e5f\u8bc1\u4e0d\u51fa }gap\\qquad(\\textbf{\u9006\u5426})\\ }$$

**\u21d2 \u672c\u8868\u7684\u4ef7\u503c**\u4e0d\u5728**\u300c\u8def\u7ebf\u7a77\u5c3d\u300d\uff08\u5927\u90e8\u5206\u9879\u76ee\u5df2\u505a\u8fc7\uff09\uff0c\u800c\u5728**\u628a\u5b83\u4eec\u7528 `\\rho(T)`/`m` \u8bed\u8a00\u91cd\u5199 + \u7ed9\u51fa `c_{\\rm req}`\u3001`A=33`\u3001\u65b9\u6848\u65e0\u5173\u5f62\u5f0f**\u3002\u8be6\u89c1 `docs/FORK4-R45-ATTRIBUTION-CORRECTION.md`\u3002

"""
if m:
    t = t[:m.end()] + note + t[m.end():]
    io.open(p,"w",encoding="utf-8").write(t)
    print("attribution note inserted")
else:
    print("ANCHOR MISS")
