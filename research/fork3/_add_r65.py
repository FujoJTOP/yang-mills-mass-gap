import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
# after 7.2 body
a2="**\u5019\u9009\u673a\u5236\u5df2\u679a\u4e3e\u5e76\u9010\u9879\u6392\u6389\uff1atadpole\uff08R14 \u5b9a\u7406 20\uff09\u3001\u5747\u5300 twist\uff08`H_4$` \u5bf9\u79f0\u6027\uff09\u3001renormalon\uff08R16\uff09\u3001\u77ac\u5b50\u5e26\u5e42\u5f8b\u524d\u56e0\u5b50\uff08R18\uff09\u3002**"
n2=a2+"\n\n**\u2605 R65\uff1a**\u5df2\u7531 `(C2)$` \u8574\u542b**\uff08`[T]$`\uff09\u2014\u2014\u82e5 `\\Delta_a\\to m\\gt0$`\uff0c\u5219\u6781\u9650\u7406\u8bba\u6709\u8c31\u9699\u3001**\u4e0d\u662f\u81ea\u7531\u573a**\uff08\u81ea\u7531\u7406\u8bba\u8c31\u65e0\u9699\uff09\u3002\u21d2 7.2 \u5f52\u5165 `(C2)$\uff08\u5206\u53c9 2/4\uff09\u3002**"
if a2 in s and "R65\uff1a**\u5df2\u7531" not in s:
    s=s.replace(a2,n2,1); print("7.2 noted")
# after 7.3 body
a3="**\u26a0\ufe0f \u4e0d\u9700\u8981\u5b83\u8d8b\u4e8e 1\uff08R58 \u7684\u9519\u8bef\uff09\u4e5f\u4e0d\u9700\u8981\u5b83\u8d8b\u4e8e 0\uff08R59 \u7684\u8fc7\u5f3a\uff09\u2014\u2014\u53ea\u9700**\u6b63\u7684\u56fa\u5b9a\u4e0b\u754c**\u3002**"
n3=a3+"\n\n**\u2605 R63\uff1a`W_{\\le\\varepsilon/a}\\gt0$ **\u76f4\u63a5**\u7ed9 `a\\Delta_a\\le\\varepsilon$`\uff08\u65e0 `-\\ln\\delta$\uff09\u3002**\n\n**\u2605 R65\uff1a**\u5df2\u7531 `(C2)$` \u8574\u542b**\uff08`[T]$`\uff09\u2014\u2014`(C2)$\uff08`\\Delta_a\\to m\\gt0$`\uff09\u7ed9 `a\\Delta_a=am+o(a)\\to0$`\uff0c**\u8fdc\u5f3a\u4e8e** 7.3 \u7684 `O(1)$`\u3002\u21d2 7.3 \u5f52\u5165 `(C2)$\uff08\u5206\u53c9 2/4\uff09\u3002**"
if a3 in s and "R63\uff1a`W_" not in s:
    s=s.replace(a3,n3,1); print("7.3 noted")
# add a summary line right after the 7.3 section header block
a4="### 7.3 \u8c31\u4e0d\u584c\u7f29\u7684\u5f31\u5f62\u5f0f"
n4=a4+"\n\n> **\u5206\u53c9 3 \u7684\u72ec\u6709 `[U]$` \u53ea\u6709 7.1\uff1b7.2 \u4e0e 7.3 \u5df2\u8bc1\u4e3a `(C2)$ \u7684\u63a8\u8bba\uff08R65\uff09\u3002**\n"
if a4 in s and "\u5206\u53c9 3 \u7684\u72ec\u6709 `[U]$` \u53ea\u6709 7.1" not in s:
    s=s.replace(a4,n4,1); print("7.3 header noted")
io.open(f,"w",encoding="utf-8").write(s)
