import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old="**\u2192 \u7b2c\u4e09\u6761 `[U]$` = **`R(a)\\ge c\\gt0$`**\uff08\u6bd4 \u00a76.13 \u7684 `W_{\\rm high}/W\\to0$` \u66f4\u5f31\uff09\u3002**"
new=("**\u2192 \u7b2c\u4e09\u6761 `[U]$` = **`R(a)\\ge c\\gt0$`**\u3002**\n\n"
"**\u2605 R57 \u7684\u7cbe\u786e\u5f62\u5f0f\uff08`[T]$`\uff09\uff1a**\n\n"
"$$\\boxed{\\ R(a)\\ \\ge\\ e^{-\\varepsilon}\\cdot\\frac{W_{\\le\\varepsilon/a}}{\\mathrm{Var}}\\qquad\\Big(W_{\\le\\Lambda}:=\\sum_{E_n\\le\\Lambda}w_n\\Big) }$$\n\n"
"**\u21d2 \u7b2c\u4e09\u6761 `[U]$` \u7b49\u4ef7\u4e8e\uff1a`\\exists\\delta\\gt0$`\u3001`W_{\\le\\varepsilon/a}/\\mathrm{Var}\\ge\\delta$`\uff08\u4e00\u81f4\u4e8e `a$`\uff09\u2014\u2014**plaquette \u7684\u8c31\u6743\u4e0d\u5168\u90e8\u96c6\u4e2d\u5728 `\\varepsilon/a$` \u4ee5\u4e0a**\u3002\n\n"
"**\u26a0\\ufe0f R56 \u66fe\u58f0\u79f0 `W_{\\gt\\varepsilon/a}/\\mathrm{Var}\\to0$`\u3001\u7531\u6b64\u5f97 `a_n\\Delta_{a_n}\\to0$`\u2014\u2014**\u5df2\u88ab R57 \u64a4\u56de**\uff08\u81ea\u7531\u6807\u91cf\u7ed9 `3/4$`\uff09\u3002**")
if "R57 \u7684\u7cbe\u786e\u5f62\u5f0f" not in s:
    s=s.replace(old,new,1)
    io.open(f,"w",encoding="utf-8").write(s); print("6.12 += R57")
else: print("already")
