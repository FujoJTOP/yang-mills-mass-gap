import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old_block = """`R58` | **\u6062\u590d R56**\uff1aR56 \u7684\u8bba\u8bc1\u5728 `\\mathrm{Var}\\lt\\infty$` \u65f6\u6b63\u786e\uff08\u89c4\u8303\u7406\u8bba `\\mathrm{Var}\\le1$`\uff09\uff1bR57 \u7684\u53cd\u4f8b\uff08\u81ea\u7531\u6807\u91cf\uff09\u662f `\\mathrm{Var}=\\infty$`\u3001\u8d85\u51fa\u8303\u56f4 |
`R59` | **\u64a4\u56de R58 \u7684 `a_n\\Delta_{a_n}\\to0$`**\uff1a`\\mathrm{Var}\\lt\\infty$` \u53ea\u7ed9\u9010 `a$` \u7684 `W_{\\le\\Lambda}/\\mathrm{Var}\\to1$`\uff0c\u4e0d\u7ed9\u5bf9 `a$` \u4e00\u81f4\uff1b\u9700 `W_{\\gt\\varepsilon/a}/\\mathrm{Var}\\to0$`\uff08\u4e00\u81f4\uff09 |
`R62` | **\u64a4\u56de R61 \u7684 `\\bar E=O(a)$`**\uff1a`\\sum E_nw_n=O(a^{3})$`\uff08\u975e `O(a^{7})$`\uff09\u21d2 `\\bar E\\sim a^{-5}$` \u53d1\u6563 \u21d2 Markov \u4e0a\u754c\u65e0\u610f\u4e49\uff1b7.3 \u56de\u5230\u5f31\u5f62\u5f0f |
`R60` | **\u6f84\u6e05\uff1aR59 \u7684\u64a4\u56de\u53ea\u9488\u5bf9\u5f3a\u5f62\u5f0f**\uff08`\\to1$`/`\\to0$`\uff09\uff1bR57 \u7684**\u5f31\u5f62\u5f0f**\uff08`W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$`\uff09\u662f\u6b63\u786e\u4e14\u8db3\u591f\u7684\uff0c\u4e14\u4e0e R59 \u7684\u53cd\u4f8b\u76f8\u5bb9 |"""
new_block = """`R58` | **\u6062\u590d R56**\uff1aR56 \u7684\u8bba\u8bc1\u5728 `\\mathrm{Var}\\lt\\infty$` \u65f6\u6b63\u786e\uff08\u89c4\u8303\u7406\u8bba `\\mathrm{Var}\\le1$`\uff09\uff1bR57 \u7684\u53cd\u4f8b\uff08\u81ea\u7531\u6807\u91cf\uff09\u662f `\\mathrm{Var}=\\infty$`\u3001\u8d85\u51fa\u8303\u56f4 |
`R59` | **\u64a4\u56de R58 \u7684 `a_n\\Delta_{a_n}\\to0$`**\uff1a`\\mathrm{Var}\\lt\\infty$` \u53ea\u7ed9\u9010 `a$` \u7684 `W_{\\le\\Lambda}/\\mathrm{Var}\\to1$`\uff0c\u4e0d\u7ed9\u5bf9 `a$` \u4e00\u81f4\uff1b\u9700 `W_{\\gt\\varepsilon/a}/\\mathrm{Var}\\to0$`\uff08\u4e00\u81f4\uff09 |
`R60` | **\u6f84\u6e05\uff1aR59 \u7684\u64a4\u56de\u53ea\u9488\u5bf9\u5f3a\u5f62\u5f0f**\uff08`\\to1$`/`\\to0$`\uff09\uff1bR57 \u7684**\u5f31\u5f62\u5f0f**\uff08`W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$`\uff09\u662f\u6b63\u786e\u4e14\u8db3\u591f\u7684\uff0c\u4e14\u4e0e R59 \u7684\u53cd\u4f8b\u76f8\u5bb9 |
`R61` | **7.3 \u7528 Markov \u5316\u4e3a\u4e00\u9636\u77e9 `\\bar E=O(a)$`**\uff08\u540e\u88ab R62 \u64a4\u56de\uff09 |
`R62` | **\u64a4\u56de R61 \u7684 `\\bar E=O(a)$`**\uff1a`\\sum E_nw_n=O(a^{3})$`\uff08\u975e `O(a^{7})$`\uff09\u21d2 `\\bar E\\sim a^{-5}$` \u53d1\u6563 \u21d2 Markov \u4e0a\u754c\u65e0\u610f\u4e49\uff1b7.3 \u56de\u5230\u5f31\u5f62\u5f0f |"""
if old_block in s:
    s=s.replace(old_block,new_block,1); print("ledger reordered + R61 row added")
else: print("ledger block miss")
# fix section 9
old9 = """**\u21d2 GAP-1 \u7684\u672a\u8bc1\u90e8\u5206\uff1a**
**1. `c_{\\rm art}$` \u65e0\u5e42\u5f8b\u578b\u975e\u5fae\u6270\u589e\u5f3a\uff08\u4e09\u5c42\u5df2\u786e\u8ba4\uff0c\u7f3a\u975e\u5fae\u6270\u5c42\uff09\uff1b**
**2. \u975e\u5e73\u51e1\u6027\u3002**"""
new9 = """**\u21d2 GAP-1 \u7684\u672a\u8bc1\u90e8\u5206\uff08**\u4e09\u6761**\uff0c\u89c1 \u00a77\uff09\uff1a**
**1. `a^{2}c_{\\rm dyn}\\to0$`\uff08\u7b49\u4ef7 `c_{\\rm dyn}=O(a^{-2+\\varepsilon})$`\uff1b\u5df2\u786e\u8ba4\u6811\u7ea7/\u5bf9\u6570 running/\u5355\u5708\uff09\uff1b**
**2. \u975e\u5e73\u51e1\u6027\uff1b**
**3. `\\exists\\delta\\gt0$`\uff1a`W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$`\uff08\u8c31\u4e0d\u584c\u7f29\u7684\u5f31\u5f62\u5f0f\uff09\u3002**"""
if old9 in s:
    s=s.replace(old9,new9,1); print("s9 fixed")
else: print("s9 miss")
io.open(f,"w",encoding="utf-8").write(s)
