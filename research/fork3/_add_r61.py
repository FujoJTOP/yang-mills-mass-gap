import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
anchor="**\u26a0\ufe0f \u4e0d\u9700\u8981\u5b83\u8d8b\u4e8e 1\uff08R58 \u7684\u9519\u8bef\uff09\uff0c\u4e5f\u4e0d\u9700\u8981\u5b83\u8d8b\u4e8e 0\uff08R59 \u7684\u8fc7\u5f3a\uff09\u2014\u2014\u53ea\u9700**\u6b63\u7684\u56fa\u5b9a\u4e0b\u754c**\u3002**"
add = anchor + """

**\u2605 R61 \u518d\u964d\u4e00\u7ea7\uff08Markov\u3001`[T]$`\uff09\uff1a\u4e00\u9636\u77e9 `\\bar E:=\\frac{\\sum E_nw_n}{\\mathrm{Var}}$`\uff0c\u5219**

$$\\boxed{\\ \\frac{W_{\\gt\\varepsilon/a}}{\\mathrm{Var}}\\ \\le\\ \\frac{a\\,\\bar E}{\\varepsilon}\\qquad\\Longrightarrow\\qquad \\bar E=O(a)\\ \\text{\u65f6}\\ a_n\\Delta_{a_n}\\to0 }$$

**`\\bar E=O(a)$` \u7684\u5e42\u6b21\u4f30\u8ba1\uff08`[C]$`\uff09\uff1a`\\mathrm{Var}(\\mathcal O)=O(a^{8})$`\u3001`\\sum E_nw_n=O(a^{7})$`\uff08\u56e0 `U_p=1-\\tfrac{a^{4}}{2}F^{2}+\\cdots$`\uff09\u21d2 `\\bar E=O(a)$`\u3002**

**\u21d2 7.3 \u7684\u6700\u7ec8\u5f62\u5f0f\uff1a`\\bar E=O(a)$`\uff08plaquette \u6001\u7684\u5e73\u5747\u80fd\u91cf\u662f**\u7269\u7406\u8d28\u91cf\u91cf\u7ea7**\u3001\u800c\u975e\u622a\u65ad\u91cf\u7ea7 `O(1/a)$`\uff09\u3002**
"""
if "R61 \u518d\u964d\u4e00\u7ea7" not in s:
    s=s.replace(anchor,add,1)
    io.open(f,"w",encoding="utf-8").write(s); print("7.3 += R61")
else: print("already")
