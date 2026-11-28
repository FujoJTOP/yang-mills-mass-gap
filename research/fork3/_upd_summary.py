import io
f=r"docs/FORK3-FINAL-SUMMARY.md"
s=io.open(f,encoding="utf-8").read()
anchor="## \u00a74 **\u5269\u4f59 `[U]$\uff08\u4e24\u6761\uff09**"
add = """## \u00a73.5 **\u8c31\u4e0d\u584c\u7f29\u7684 UV \u8f93\u5165\uff08R50\uff09**

$$\\boxed{\\ T_a=e^{-aH_a},\\ H_a\\ge0,\\ \\|T_a\\|=1\\quad(\\textbf{`[T]$`\uff0c\u7531 OS2)}}$$

$$\\boxed{\\ \\textbf{\u4e0d\u584c\u7f29}\\iff a\\Delta_a\\to0\\ (\\textbf{UV})\\ \\textbf{\u4e14}\\ \\Delta_a\\to m\\gt0\\ (\\textbf{IR})}$$

**UV \u4fa7\u7ed9\u51fa\uff08\u5168 `[T]$`\uff09\uff1a`H_a\\ge0$`\u3001`\\|T_a\\|=1$`\u3001\u77e9\u9635\u5143\u6536\u655b\uff08\u5b9a\u7406 A\uff09\u3001`O(4)$`-\u534f\u53d8\u6027\uff08R45\uff09\u3002**
**UV \u4fa7\u4e0d\u80fd\u7ed9\u51fa `\\Delta_a\\to m$`\uff08\u5c5e `(C2)$`\uff09\u3002**
**\u5269\u4e00\u6761\u7eaf UV \u9648\u8ff0\uff1a`\\sup_a a\\Delta_a\\lt\\infty$`\u3002**

---

"""
if "3.5" not in s:
    s=s.replace(anchor,add+anchor,1)
    io.open(f,"w",encoding="utf-8").write(s); print("summary updated")
else: print("already")
