import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
anchor="**\u2192 \u7b2c\u4e09\u6761 `[U]$` = **`R(a)\\ge c\\gt0$`**\uff08\u6bd4 \u00a76.13 \u7684 `W_{\\rm high}/W\\to0$` \u66f4\u5f31\uff09\u3002**"
add = anchor + """

**\u2605 \u81ea\u7531\u6807\u91cf\u7684\u4e25\u683c\u754c\uff08R55\uff0c`[T]$`\uff09\uff1a\u6309\u80fd\u6807\u5288\u5206 + \u4f18\u5316\uff08`\\varepsilon=2$`\uff09\u7ed9**

$$\\boxed{\\ R(a)\\ \\ge\\ \\frac{1}{4e^{2}}\\ =\\ 0.0338338\\ldots\\qquad\\Longrightarrow\\qquad a\\Delta_a\\ \\le\\ 2+\\ln4\\ =\\ 3.386294\\ldots\\ }$$

**\uff08\u7528 `\\omega_{\\max}\\le4/a$` \u4e0e `W(\\Lambda)\\approx\\Lambda^{2}/8\\pi^{2}$\uff09\u3002\u6570\u503c\u771f\u503c\uff08R54\uff09\uff1a`c=0.1088$`\uff08`m=0.5/1/2$` \u4e00\u81f4\u5230 `0.1\\%$`\uff09\u21d2 `a\\Delta_a\\le2.2184$`\u3002**
"""
if "\u81ea\u7531\u6807\u91cf\u7684\u4e25\u683c\u754c\uff08R55" not in s:
    s=s.replace(anchor,add,1)
    io.open(f,"w",encoding="utf-8").write(s); print("6.12 extended with R55")
else: print("already")
