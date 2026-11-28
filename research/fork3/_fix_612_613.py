import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old = """$$\\lambda_1\\ \\ge\\ R(a)=\\frac{\\langle\\mathcal O(0)\\mathcal O(a)\\rangle_a-\\langle\\mathcal O\\rangle^{2}}{\\langle\\mathcal O^{2}\\rangle-\\langle\\mathcal O\\rangle^{2}}\\ \\longrightarrow\\ 1$$

$$\\boxed{\\ \\Longrightarrow\\ a_n\\Delta_{a_n}\\le-\\ln R(a_n)\\to0\\qquad\\textbf{`[T]$`（给定短距连续性）}}$$

**\u2192 \u7b2c\u4e09\u6761 `[U]$` \u964d\u4e3a**\u77ed\u8ddd\u4e24\u70b9\u51fd\u6570\u8fde\u7eed\uff08`C^{0}$`\uff09**\uff1b\u518d\u964d\u4e3a \u00a76.13 \u7684 `W_{\\rm high}/W\\to0$`\u3002**"""
new = """$$\\lambda_1\\ \\ge\\ R(a)=\\frac{\\langle\\mathcal O(0)\\mathcal O(a)\\rangle_a-\\langle\\mathcal O\\rangle^{2}}{\\langle\\mathcal O^{2}\\rangle-\\langle\\mathcal O\\rangle^{2}}$$

**\u26a0\\ufe0f **R53 \u66f4\u6b63**\uff1a`R(a)\\to1$` \u662f**\u9519\u7684**\u2014\u2014\u81ea\u7531\u6807\u91cf\u5168\u573a\u7ed9 `R(a)\\to0.10876$`\u3002**

**\u2705 \u4f46\u7ed3\u8bba\u4e0d\u53d8\uff1a\u53ea\u9700 `R(a)\\ge c\\gt0$`\uff1a**

$$\\boxed{\\ a\\Delta_a\\ \\le\\ -\\ln R(a)\\ \\le\\ -\\ln c\\ \\lt\\ \\infty\\qquad(\u81ea\u7531\u6807\u91cf\\ c=0.109,\\ -\\ln c=2.218)}}$$

**\u2192 \u7b2c\u4e09\u6761 `[U]$` = **`R(a)\\ge c\\gt0$`**\uff08\u6bd4 \u00a76.13 \u7684 `W_{\\rm high}/W\\to0$` \u66f4\u5f31\uff09\u3002**"""
if old in s:
    s=s.replace(old,new,1)
    io.open(f,"w",encoding="utf-8").write(s); print("6.12 corrected")
else:
    print("6.12 anchor miss")
# now fix 6.13
old2 = """$$\\boxed{\\ R(a)\\to1\\ \\Longleftarrow\\ \\frac{W_{\\rm high}(a)}{W}\\to0\\quad(\\textbf{\u5c40\u90e8\u7b97\u7b26\u7684\u9ad8\u80fd\u8c31\u6743\u8870\u51cf})\\ }$$

**\u2192 \u7b2c\u4e09\u6761 `[U]$` \u73b0\u4e3a\uff1a`W_{\\rm high}/W\\to0$`\u2014\u2014**\u53ea\u6d89\u53ca} \\mathcal O \\textbf{ \u7684 form factor\uff08UV\uff09**\uff0c**\u4e0d\u6d89\u53ca\u4f4e\u80fd\u8c31**\uff08\u90a3\u662f IR\uff09\u3002**

**\u26a0\\ufe0f \u4e0e R19 \u540c\u65cf\u4f46\u5f31\u5f97\u591a\uff1aR19 \u8981**\u5168\u9636 Borel**\uff0c\u672c\u6587\u53ea\u8981\u8c31\u6743\u7684 `o(1)$`\u3002**"""
new2 = """**\u26a0\\ufe0f **R53 \u64a4\u56de**\uff1a`W_{\\rm high}/W\\to0$` \u662f**\u9519\u7684**\u2014\u2014\u95f8\u70b9 `a^{-1/2}$` \u843d\u5728\u8c31\u7684\u4e2d\u6bb5\uff08\u8c31\u4e0a\u7aef `\\sim1/a$`\uff09\uff0c\u9ad8\u80fd\u6743\u5360 `O(1)$`\uff08\u81ea\u7531\u6807\u91cf `0.89$`\uff09\u3002**

**\u2705 \u6b63\u786e\u7684\u7b2c\u4e09\u6761 `[U]$`\uff08\u89c1 \u00a76.12\uff09\uff1a**

$$\\boxed{\\ R(a)\\ \\ge\\ c\\ \\gt\\ 0\\qquad(\\textbf{\u4e00\u81f4\u4e8e } a) }$$

**\u5373\uff1a`\\mathcal O$` \u7684\u8c31\u6743\u4e0d\u96c6\u4e2d\u5728\u65e0\u7a77\u80fd\u91cf\u4e0a\uff08**\u4e0d**\u9700\u8981\u300c\u9ad8\u80fd\u6743\u6d88\u5931\u300d\uff09\u3002**"""
if old2 in s:
    s=s.replace(old2,new2,1)
    io.open(f,"w",encoding="utf-8").write(s); print("6.13 corrected")
else:
    print("6.13 anchor miss")
