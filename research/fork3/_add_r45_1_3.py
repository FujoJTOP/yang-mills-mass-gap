import io
f=r"docs/FORK3-R45-THEOREM-COMPLETE.md"
s=io.open(f,encoding="utf-8").read()
add = """
### 1.3 \u5b8c\u6574\u6838\u9a8c\uff08`[T]$`\uff0c\u542b\u4e24\u4e2a\u60c5\u5f62\u7684\u5206\u754c\uff09

**`S^{*}=\\frac{1}{1-4/\\pi^{2}}=1.6814769321$`\u3001`v^{*}=S^{*}-1=0.6814769321$`\u3002**

| \u68c0\u67e5 | \u503c |
|---|---|
**\u60c5\u5f62 B \u8303\u56f4 `v\\in[0,v^{*}]$` \u4e0a `\\max\\big[A\\cdot B-(1-(\\frac{\\pi^{2}}{4}-1)v)\\big]$** | **`0.000000\\times10^{0}$** \uff08\u7b49\u53f7\uff09 |
**\u5168\u57df `v\\in[0,1]$` \u4e0a `\\max A\\cdot B$`** | **`1.000000000000000$`**\uff08\u5728 `v=0$`\uff09 |
**`\\max_{S\\in[1,2]}G_2(S)$`** | **`0.594715265430649$**` |
**`G_2(1)=1-\\frac{4}{\\pi^{2}}$`** | **`0.594715265430649$**` |

$$\\boxed{\\ \\textbf{\u4e24\u8005\u76f8\u7b49}\ \\Longrightarrow\\ \\max_{[1,2]}G_2=G_2(1)\\qquad\\checkmark }$$

**\u26a0\\ufe0f \u4e00\u4e2a\u5bb9\u6613\u8e29\u7684\u5751\uff1a`A\\cdot B\\le1-(\\frac{\\pi^{2}}{4}-1)v$` \u8fd9\u4e2a\u5f3a\u5f0f\u5b50**\u53ea\u5728 `B(v)\\ge0$` \u65f6\u6210\u7acb**\uff08\u56e0\u4e3a\u4e58\u4ee5\u8d1f\u6570\u4f1a\u53cd\u5411\uff09\uff1b
**\u82e5\u5728 `v\\gt v^{*}$` \u4e0a\u4e5f\u7528\u5b83\uff0c\u4f1a\u5f97\u5230\u9519\u8bef\u7684\u201c\u8d85\u51fa\u201d\uff08\u5b9e\u6d4b `+4.59\\times10^{-2}$\uff09\u3002\u60c5\u5f62 A \u4e0d\u9700\u8981\u5b83\u3002**

"""
anchor = "### 1.2 \u6570\u503c\u4ea4\u53c9\u6838\u5bf9\uff08`[T]$`\uff09"
if "1.3" not in s:
    s=s.replace(anchor, add+anchor, 1)
    io.open(f,"w",encoding="utf-8").write(s); print("added 1.3")
else: print("already")
