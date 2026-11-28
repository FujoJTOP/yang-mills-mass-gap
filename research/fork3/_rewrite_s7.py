import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
i=s.find("## \u00a77 "); j=s.find("## \u00a78 ")
if i<0 or j<0: print("anchor fail"); raise SystemExit(1)
new = """## \u00a77 **\u5269\u4f59 `[U]$\uff08**\u4e09\u6761**\uff0c\u5747\u5df2\u964d\u5230\u6700\u5f31\u5f62\u5f0f\uff09**

### 7.1 `(H-rot)$` \u7684\u975e\u5fae\u6270\u90e8\u5206

$$\\boxed{\\ a^{2}c_{\\rm dyn}(a)\\ \\xrightarrow[a\\to0]{}\\ 0\\qquad\\Big(\\textbf{\u7b49\u4ef7\u4e8e } c_{\\rm dyn}(a)=O(a^{-2+\\varepsilon})\\Big) }$$

**\u5df2\u786e\u8ba4\u4e09\u5c42\uff1a\u6811\u7ea7\uff08`c_{\\rm art}^{(0)}=+1$`\uff0cR22\uff09\u3001\u5bf9\u6570 running\uff08R19 \u5b9a\u7406 19\uff0c\u5bf9**\u4efb\u4f55** `\\kappa$`\uff09\u3001\u5355\u5708\u6709\u9650\u6027\uff08R14\uff09\u3002**

### 7.2 \u975e\u5e73\u51e1\u6027

$$\\boxed{\\ S\\ne S^{\\rm free}\\qquad(\\textbf{\u6216\u7b49\u4ef7\u7684\u53ef\u89c2\u6d4b\u91cf\u975e\u5e73\u51e1}) }$$

**\u5019\u9009\u673a\u5236\u5df2\u679a\u4e3e\u5e76\u9010\u9879\u6392\u6389\uff1atadpole\uff08R14 \u5b9a\u7406 20\uff09\u3001\u5747\u5300 twist\uff08`H_4$` \u5bf9\u79f0\u6027\uff09\u3001renormalon\uff08R16\uff09\u3001\u77ac\u5b50\u5e26\u5e42\u5f8b\u524d\u56e0\u5b50\uff08R18\uff09\u3002**

### 7.3 \u8c31\u4e0d\u584c\u7f29\u7684\u5f31\u5f62\u5f0f

$$\\boxed{\\ \\exists\\delta\\gt0:\\quad \\frac{W_{\\le\\varepsilon/a}(a)}{\\mathrm{Var}(\\mathcal O)(a)}\\ \\ge\\ \\delta\\qquad(\\textbf{\u4e00\u81f4\u4e8e } a) }$$

**\u5176\u4e2d `W_{\\le\\Lambda}:=\\sum_{E_n\\le\\Lambda}w_n$`\u3001`w_n=|\\langle n|\\mathcal O|\\Omega\\rangle|^{2}$`\u3001`\\mathcal O=\\tfrac12\\mathop{\\rm tr}U_p$`\u3002**

**\u5df2\u8bc1\uff08`[T]$`\uff09\uff1a\u8fd9\u4e00\u6761 \u21d2 `R(a)\\ge e^{-\\varepsilon}\\delta\\gt0$` \u21d2 `a\\Delta_a\\le\\varepsilon-\\ln\\delta\\lt\\infty$` \u21d2 `\\sup_{a\\le a_0}a\\Delta_a\\lt\\infty$`\uff08R57/R60\uff09\u3002**

**\u26a0\\ufe0f \u4e0d\u9700\u8981\u5b83\u8d8b\u4e8e 1\uff08R58 \u7684\u9519\u8bef\uff09\u4e5f\u4e0d\u9700\u8981\u5b83\u8d8b\u4e8e 0\uff08R59 \u7684\u8fc7\u5f3a\uff09\u2014\u2014\u53ea\u9700**\u6b63\u7684\u56fa\u5b9a\u4e0b\u754c**\u3002**

---

"""
s = s[:i] + new + s[j:]
io.open(f,"w",encoding="utf-8").write(s)
print("s7 rewritten")
