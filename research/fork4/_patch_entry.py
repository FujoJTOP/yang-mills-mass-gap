import io
p="docs/FORK4-I3F-ENTRY.md"
t=io.open(p,encoding="utf-8").read()
old="## \u00a73 `[T]$ \u4efb\u4f55\u6210\u529f\u8def\u7ebf\u5fc5\u987b\u6ee1\u8db3\u7684\u6761\u4ef6"
new = """## \u00a72bis `[T]$ **\u4e09\u6761\u5426\u5b9a\u5224\u636e**\uff08R72/R73/R74\uff0c\u4efb\u4e00\u547d\u4e2d\u5fc5\u8d25\uff09

$$\\boxed{\\ \\begin{aligned}
&\\textbf{(i)}\\ \\textbf{\u5fae\u6270/}\\beta\\textbf{-\u5c55\u5f00} &\\Longrightarrow\\ \\textbf{\u6052\u4e3a\u96f6}\ (m\\ \\textbf{\u5728 }\\beta=\\infty\\ \\textbf{\u5e73\u5766}) &\\textbf{(R73)}\\\\
&\\textbf{(ii)}\\ \\textbf{\u9010\u70b9/\u6b63\u6027\u754c} &\\Longrightarrow\\ \\textbf{\u4f53\u79ef\u6307\u6570\u6216 }O(V) &\\textbf{(R57-B, R74)}\\\\
&\\textbf{(iii)}\\ \\textbf{\u8c31\u91cf\u6c42\u503c} &\\Longrightarrow\\ \\textbf{\u53ea\u7ed9\u4e0a\u754c\uff08L14\uff09} &\\textbf{(R37)}\\\\
\\end{aligned}\\ }$$

**\u2192 19 \u6761\u7ebf\u5168\u90e8\u843d\u5165\u5176\u4e2d\u81f3\u5c11\u4e00\u6761\u3002\u4e0b\u4e00\u624b\u5fc5\u987b**\u540c\u65f6\u907f\u5f00\u4e09\u6761**\u3002**

---

## \u00a73 `[T]$ \u4efb\u4f55\u6210\u529f\u8def\u7ebf\u5fc5\u987b\u6ee1\u8db3\u7684\u6761\u4ef6"""
if old in t:
    t=t.replace(old,new,1)
    io.open(p,"w",encoding="utf-8").write(t)
    print("entry: section 2bis inserted")
else:
    print("MISS 2bis")

t=io.open(p,encoding="utf-8").read()
old2="`(16) \u7b2c\u4e94\u6761\u7ed3\u6784\u6027\u8d28`"
# append rows to the candidate table in sec 7
anchor="## \u00a78 \u8ddd\u79bb Clay"
add = """## \u00a77bis \u7b2c 16\u201319 \u6761\u7ebf\u7684\u7ed3\u679c\uff08\u5df2\u5b8c\u6210\uff09

| \u7ebf | \u5185\u5bb9 | \u5224 |
|---|---|---|
| 16 | \u516c\u7406\u5316\uff08\u53cd\u5c04\u6b63\u6027\u5b9a\u91cf\u7248 / `C^*$`-\u4ee3\u6570 / \u7b2c\u4e94\u6761\u6027\u8d28\uff09 | **`[NG]$`\uff1a\u65e0\u8d28\u91cf\u81ea\u7531\u573a\u6ee1\u8db3\u5168\u90e8\u516c\u7406\u6027\u8d28 \u21d2 **\u5143\u5224\u636e**\uff08R71\uff09 |
| 17 | Wilson \u4f5c\u7528\u91cf\u7684\u5177\u4f53\u5f62\u5f0f | **`[NG]$`\uff1aW1/W2/W3 \u4e0d\u9274\u522b\u81ea\u7531\u573a\uff1b\u9010\u70b9\u754c\u53d1\u6563\uff08R72\uff09 |
| 18 | Borel \u5947\u70b9 vs `c_{\\rm req}$` | **`[NG]$`**\uff1a`m$` \u5728 `\\beta=\\infty$` **\u5e73\u5766** \u21d2 \u5fae\u6270\u7ea7\u6570 `\\equiv0$` \u21d2 Borel \u53d8\u6362 `=0$`\uff08R73\uff09 |
| 19 | `T$` \u6838\u7684\u4e00\u81f4\u6b63\u6027\u7387 | **`[NG]$`**\uff1a`T\\ge e^{-O(V)}$ \u21d2 `m\\le O(V)$\uff08\u4f53\u79ef\u91cf\u7ea7\uff09\uff08R74\uff09 |

**\u21d2 \u5171 **19 \u6761\u7ebf**\uff0c\u5168\u90e8\u5931\u8d25\uff0c\u4e14\u5931\u8d25\u6a21\u5f0f\u5f52\u4e3a `\u00a72bis$` \u7684\u4e09\u6761\u3002**

---

"""
if anchor in t:
    t=t.replace(anchor,add+anchor,1)
    io.open(p,"w",encoding="utf-8").write(t)
    print("entry: section 7bis inserted")
else:
    print("MISS 7bis")
