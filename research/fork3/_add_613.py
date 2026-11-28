import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
anchor="## \u00a77 **\u5269\u4f59 `[U]$\uff08\u4e24\u6761\uff09**"
add = """## \u00a76.13 **\u8c31\u8868\u793a\u4e0b\u7684\u7b2c\u4e09\u6761 `[U]$`\uff08R52\uff09**

$$\\boxed{\\ R(a)=\\big\\langle e^{-Ea}\\big\\rangle_{w}=\\frac{\\sum_{n\\ge1}|c_n|^{2}e^{-E_na}}{\\sum_{n\\ge1}|c_n|^{2}}\\qquad\\textbf{`[T]$`\uff08OS2 \u8c31\u8868\u793a\uff09}}$$

$$\\boxed{\\ 1-R(a)\\ \\le\\ a^{1/2}+\\frac{W_{\\rm high}(a)}{W},\\qquad W_{\\rm high}(a):=\\sum_{E_n\\gt a^{-1/2}}|c_n|^{2}\\ }$$

$$\\boxed{\\ R(a)\\to1\\ \\Longleftarrow\\ \\frac{W_{\\rm high}(a)}{W}\\to0\\quad(\\textbf{\u5c40\u90e8\u7b97\u7b26\u7684\u9ad8\u80fd\u8c31\u6743\u8870\u51cf})\\ }$$

**\u2192 \u7b2c\u4e09\u6761 `[U]$` \u73b0\u4e3a\uff1a`W_{\\rm high}/W\\to0$`\u2014\u2014**\u53ea\u6d89\u53ca} \\mathcal O \\textbf{ \u7684 form factor\uff08UV\uff09**\uff0c**\u4e0d\u6d89\u53ca\u4f4e\u80fd\u8c31**\uff08\u90a3\u662f IR\uff09\u3002**

**\u26a0\\ufe0f \u4e0e R19 \u540c\u65cf\u4f46\u5f31\u5f97\u591a\uff1aR19 \u8981**\u5168\u9636 Borel**\uff0c\u672c\u6587\u53ea\u8981\u8c31\u6743\u7684 `o(1)$`\u3002**

---

"""
if "6.13" not in s:
    s=s.replace(anchor,add+anchor,1)
    io.open(f,"w",encoding="utf-8").write(s); print("added 6.13")
else: print("already")
