import io
def fix(p, subs, tag):
    t=io.open(p,encoding="utf-8").read(); n=0; miss=0
    for a,b in subs:
        if a in t: t=t.replace(a,b); n+=1
        else: miss+=1
    io.open(p,"w",encoding="utf-8").write(t)
    print(tag,"fixed",n,"miss",miss)

# R14 L7
fix("docs/FORK4-R14-MINIMAL-LEMMA-LIST.md",[
 ("### L7\uff08\u8981\u6c42\u7684\u673a\u5236**\u975e\u534a\u7ecf\u5178**\uff09`[T]$`",
  "### L7\uff08**\u5df2\u64a4\u56de**\uff0c\u7b2c 50 \u8f6e\uff09`[NG]$`\n\n"
  "> **\u26a0\ufe0f \u64a4\u56de\u8bf4\u660e\uff08`FORK4-R50`\uff09**\uff1a\u539f L7 \u58f0\u79f0 `c_{\\rm req}\\notin\\{0\\}\\cup\\{2n\\pi^2/k\\}`\uff08`k=22/3$`\uff09\u3002\n"
  "> **\u9519\u5728\u628a `n$` \u56fa\u5b9a\u6210 1**\u3002`n=3$` \u65f6 `k=2\\cdot3\\pi^2/c_{\\rm req}=22=11h^\\vee$` **\u662f\u6574\u6570**\uff0c\u4e14\n"
  "> `2\\cdot3\\pi^2/22=2.691710291206=c_{\\rm req}$` **\u9010\u4f4d\u76f8\u540c**\u3002\n"
  "> **\u21d2 \u534a\u7ecf\u5178\u65cf\u4e0d\u88ab\u6392\u9664\u3002**\u9879\u76ee\u53f0\u8d26\uff08`INDEX-CANONICAL.md` \u00a73 \u7b2c 6 \u6761\uff09\u5df2\u65e9\u5df2\u64a4\u56de\u540c\u4e00\u547d\u9898\u3002\n"
  "> **\u21d2 \u771f\u5b9e\u969c\u788d\u662f `\\rho\\lt1$`\uff08\u4e0e **L14** \u4e00\u81f4\uff09\u3002**"),
], "R14 L7")

# R19 L7 row
fix("docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md",[
 ("**L7** | \u8981\u6c42\u7684\u673a\u5236\u975e\u534a\u7ecf\u5178 | `c_{\\rm req}\\notin\\{0\\}\\cup\\{2n\\pi^2/k\\}$`\uff08`k=22/3\\notin\\mathbb Z$`\uff09 |",
  "**L7** | **\u5df2\u64a4\u56de\uff08\u7b2c 50 \u8f6e\uff09** | ~~`c_{\\rm req}\\notin\\{0\\}\\cup\\{2n\\pi^2/k\\}$`~~ **\u9519**\uff1a`n=3,k=22=11h^\\vee$` \u7ed9 `c_{\\rm req}=2\\cdot3\\pi^2/22$` **\u9010\u4f4d\u76f8\u540c** \u21d2 \u534a\u7ecf\u5178\u65cf**\u4e0d**\u88ab\u6392\u9664\uff1b\u771f\u5b9e\u969c\u788d\u662f `\\rho\\lt1$` |"),
], "R19 L7")
