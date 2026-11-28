import io
f=r"docs/FORK3-R40-THEOREM-CLOSED.md"
s=io.open(f,encoding="utf-8").read()
add = """
---

## \u00a71.3 \u72ec\u7acb\u7b2c\u4e8c\u8bc1\u660e\uff08\u5206\u53c9 2\uff0c`[T]$`\uff09

**\u5206\u53c9 2 \u5728 `docs/PROOF-SIN-CUBED-INEQUALITY.md`\uff08commit `10b9de7`\uff09\u7528**\u56db\u6761 Taylor \u5f15\u7406**\u72ec\u7acb\u8bc1\u660e\u4e86\u540c\u4e00\u4e0d\u7b49\u5f0f\uff1a**

- **\u5f15\u7406 A**\uff1a`\\sin a\\gt a-a^{3}/6$`\uff08`f''=a-\\sin a\\gt0$`\u3001`f'(0)=f(0)=0$`\uff09
- **\u5f15\u7406 B**\uff1a`\\cos a\\lt1-a^{2}/2+a^{4}/24$`\uff08`h'=f\\gt0$`\uff09
- **\u5f15\u7406 C**\uff1a`(1-\\frac{a^{2}}{6})^{3}=1-\\frac{a^{2}}{2}+\\frac{a^{4}}{12}-\\frac{a^{6}}{216}$`\uff0c\u5dee `=\\frac{a^{4}}{216}(9-a^{2})\\gt0\\iff a\\lt3$`
- **\u5f15\u7406 D**\uff1a`a-\\frac{a^{3}}{6}\\gt0\\iff a\\lt\\sqrt6$`

**\u88c5\u914d\uff1a`\\pi/2=1.5708\\lt\\sqrt6=2.449\\lt3$` \u21d2 `\\sin^{3}a\\gt(a-\\frac{a^{3}}{6})^{3}=a^{3}(1-\\frac{a^{2}}{6})^{3}\\gt a^{3}(1-\\frac{a^{2}}{2}+\\frac{a^{4}}{24})\\gt a^{3}\\cos a$`**

$$\\boxed{\\ \\textbf{\u2192 \u4e24\u4e2a\u72ec\u7acb\u7684 } [T]\\ \\textbf{\u8bc1\u660e};\quad \\textbf{\u5206\u53c9 2 \u7684\u7248\u672c\u8303\u56f4\u66f4\u5bbd}:\\ (0,\\sqrt6)\\ \\textbf{vs \u672c\u6587\u7684}\\ (0,\\pi/2)\\ }$$

**\uff08\u672c\u6587 \u00a71 \u7684\u8bc1\u660e\u9700 `c=\\cos a\\gt0$`\uff0c\u5373 `a\\lt\\pi/2$`\uff1b\u5206\u53c9 2 \u7684\u8bc1\u660e\u53ea\u9700 `a\\lt\\sqrt6$`\u3002\u4e24\u8005\u90fd\u8986\u76d6\u672c\u5b9a\u7406\u6240\u9700\u7684 `(0,\\pi/2)$\u3002\uff09**

---
"""
anchor = "## \u00a72 \u5b9a\u7406\uff08\u5b8c\u6574 `[T]$`\uff09"
if "1.3" not in s:
    s = s.replace(anchor, add + anchor, 1)
    io.open(f,"w",encoding="utf-8").write(s)
    print("Added 1.3 to R40")
else:
    print("already has 1.3")
