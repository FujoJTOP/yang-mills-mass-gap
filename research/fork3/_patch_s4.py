import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
i=s.find("## \u00a74 ")
j=s.find("---",i)
print("start idx",i,"end idx",j)
print("--- segment to replace (first 300 chars) ---")
print(s[i:min(i+300,j)])
new = """## \u00a74 \u5b9a\u7406 C\uff08`[T]$`\uff0c**\u81ea\u7531\u60c5\u5f62\u5b8c\u5168\u95ed\u5408**\uff09\uff1a\u901f\u7387 `a^{2}$` + **\u7cbe\u786e\u5e38\u6570 `\\frac14-\\frac{1}{\\pi^{2}}$**

$$\\boxed{\\ C_\\infty:=\\lim_{a\\to0}\\max_{p\\in{\\rm BZ}}\\frac{\\lvert G_a(p)-G_{\\rm cont}(p)\\rvert}{a^{2}}=\\frac14-\\frac{1}{\\pi^{2}}=0.148678816358\\ldots\\qquad\\textbf{`[T]$`\uff08R40\uff0c\u5b8c\u6574\u8bc1\u660e\uff09}}$$

**\u516b\u6b65\u8bc1\u660e\u94fe\uff08\u5168 `[T]$`\uff09\uff1a**

1. **\u6362\u5143 `x_\\mu=ap_\\mu/2$` \u21d2 `\\frac{G_a-G_{\\rm cont}}{a^{2}}\\to\\frac{T-S}{4ST}$`**\uff08`S=\\sum\\sin^{2}x_\\mu$`\u3001`T=\\sum x_\\mu^{2}$`\uff09
2. **`C_\\infty=\\frac14\\max_x\\big(\\frac1S-\\frac1T\\big)$`**
3. **`h(u)=\\arcsin^{2}\\sqrt u$` \u4e25\u683c\u51f8**\uff1a`h''=\\frac{\\frac12\\sin2a-a\\cos2a}{2(u(1-u))^{3/2}}>0$`\uff08\u56e0 `\\tan t>t$`\uff09
4. **\u51f8\u6027 \u21d2 \u56fa\u5b9a `S$` \u65f6 `T\\le h(S)$` \u21d2 `\\le\\frac14G(S)$`**
5. **`G\\,^\\prime>0\\iff(\\sin a/a)^{3}>\\cos a$`**
6. **\u5f15\u7406\uff08R40 \u00a71\uff09\uff1a`3c^{4/3}G\\,^\\prime(a)=1+2c^{2}-3c^{4/3}=(t-1)^{2}(2t+1)\\ge0$`**\uff08`t=c^{2/3}$`\uff09
7. **`\\max G=G(1)=1-\\frac{4}{\\pi^{2}}$`**
8. **`C_\\infty=\\frac14G(1)=\\frac14-\\frac{1}{\\pi^{2}}$`\uff0c\u5728 `x=(\\pm\\pi/2,0,0,0)$` \u8fbe\u5230**

**\u21d2 R8 \u7684\u53ef\u8bc1\u754c `\\pi^{2}/12=0.8225$`**\u975e\u5c16\u9510**\uff08\u5927 `5.5319$` \u500d\uff09\u3002**

### \u539f\uff08\u8f83\u5f31\uff09\u9648\u8ff0

$$\\boxed{\\ \\lvert G_a(p)-G_{\\rm cont}(p)\\rvert\\le C a^{2},\\quad C\\le\\frac{\\pi^{2}}{12}\\approx0.822;\\qquad \\big\\lvert\\langle G_a-G_a\\circ R,f\\rangle\\big\\rvert\\le2Ca^{2}\\|\\widehat f\\|_1}$$

**\u5b9e\u6d4b `C=0.1428$`\u2013`0.1439$`\uff08\u65e7\u7f51\u683c\u4f30\u8ba1\uff1bR40 \u7684\u771f\u503c\u662f `0.1486788$`\uff09\u3002**

"""
if i>0 and j>i:
    s = s[:i] + new + s[j:]
    io.open(f,"w",encoding="utf-8").write(s)
    print("PATCHED OK")
else:
    print("POSITION FAIL")
