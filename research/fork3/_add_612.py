import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
anchor="## \u00a77 **\u5269\u4f59 `[U]$\uff08\u4e24\u6761\uff09**"
add = """## \u00a76.12 **\u8c31\u4e0d\u584c\u7f29\u7684 UV \u8f93\u5165\uff08R50\uff09**

$$\\boxed{\\ T_a=e^{-aH_a},\\quad H_a\\ge0,\\quad \\|T_a\\|=1\\quad(\\textbf{\u8c31\u5728 }[0,1])\\qquad\\textbf{`[T]$`\uff08\u7531 OS2\uff09}}$$

$$\\boxed{\\ \\textbf{\u8c31\u4e0d\u584c\u7f29}\\iff a\\Delta_a\\to0\\ (\\textbf{UV})\\ \\textbf{\u4e14}\\ \\Delta_a\\to m\\gt0\\ (\\textbf{IR}) }$$

**UV \u4fa7\u7ed9\u51fa\uff08\u5168 `[T]$`\uff09\uff1a`H_a\\ge0$`\u3001`\\|T_a\\|=1$`\u3001`T_a$` \u77e9\u9635\u5143\u6536\u655b\uff08\u5b9a\u7406 A\uff09\u3001\u6781\u9650\u4e2d\u7684 `O(4)$`-\u534f\u53d8\u6027\uff08R45\uff09\u3002**

**UV \u4fa7**\u4e0d\u80fd**\u7ed9\u51fa\uff1a`\\Delta_a\\to m\\gt0$`\u2014\u2014`\\Delta_a$` \u662f\u52a8\u529b\u5b66\u91cf\uff0c\u5c5e\u4e8e `(C2)$`\uff08\u5206\u53c9 2/4\uff09\u3002**

**\u5269\u4e00\u6761**\u7eaf UV**\u9648\u8ff0\u672a\u8bc1\uff1a`\\sup_{a\\le a_0}a\\Delta_a\\lt\\infty$`\uff08\u683c\u70b9\u9699\u5728\u683c\u70b9\u5355\u4f4d\u4e0b\u4e0d\u53d1\u6563\uff09\u3002**

---

"""
if "6.12" not in s:
    s=s.replace(anchor,add+anchor,1)
    io.open(f,"w",encoding="utf-8").write(s); print("added 6.12")
else: print("already")
