import io
def fix(p, subs, tag):
    t=io.open(p,encoding="utf-8").read(); n=0; miss=0
    for a,b in subs:
        if a in t: t=t.replace(a,b); n+=1
        else: miss+=1
    io.open(p,"w",encoding="utf-8").write(t)
    print(tag,"fixed",n,"miss",miss)

fix("docs/FORK4-R14-MINIMAL-LEMMA-LIST.md",[
 ("### L7\uff08**\u5df2\u64a4\u56de**\uff0c\u7b2c 50 \u8f6e\uff09`[NG]$`",
  "### L7\uff08**\u7ed3\u8bba\u6062\u590d**\uff0c\u7b2c 51 \u8f6e\uff1b\u8bc1\u660e\u5df2\u6362\uff09`[T]$`\n\n"
  "$$\boxed{\ \\min_{Q\\ne0}\\frac{S}{\\beta}=2\\pi^2=19.7392\\ \\gt\\ c_{\\rm req}=2.6917\\ \\Longrightarrow\\ \\textbf{\u62d3\u6251\u673a\u5236\u7ed9\u4e0d\u51fa }c_d=c_{\\rm req}\\ }$$\n\n"
  "> **\u8bc1\u660e\uff08\u7b2c 51 \u8f6e\uff09**\uff1aBogomolny \u4e0b\u754c `S\\ge8\\pi^2|Q|/g^2`\uff08`\\beta=4/g^2`\uff09\u3002**\u9650\u5b9a**\uff1a\u53ea\u6392\u9664 `Q\\ne0`\uff1b`Q=0`\uff08sphaleron \u7b49\uff09\u4e0d\u88ab\u672c\u6761\u8986\u76d6\u3002\n"
  "> **\u26a0\ufe0f \u539f\u8bc1\u660e\uff08`k=22/3\\notin\\mathbb Z`\uff09\u4ecd\u64a4\u56de**\uff1a`n=3,k=22` \u7ed9 `2n\\pi^2/k=c_{\\rm req}`\u3002\u6570\u96c6\u53ef\u8fbe \u2260 \u6784\u578b\u53ef\u5b9e\u73b0\u3002"),
], "R14 L7 restore")

fix("docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md",[
 ("~~`c_{\\rm req}\\notin\\{0\\}\\cup\\{2n\\pi^2/k\\}$`~~ **\u9519**\uff1a`n=3,k=22=11h^\\vee$` \u7ed9 `c_{\\rm req}=2\\cdot3\\pi^2/22$` **\u9010\u4f4d\u76f8\u540c** \u21d2 \u534a\u7ecf\u5178\u65cf**\u4e0d**\u88ab\u6392\u9664\uff1b\u771f\u5b9e\u969c\u788d\u662f `\\rho\\lt1$` |",
  "**\u7ed3\u8bba\u6062\u590d\uff08\u7b2c 51 \u8f6e\uff09**\uff1a`\\min_{Q\\ne0}S/\\beta=2\\pi^2=19.7392\\gt c_{\\rm req}=2.6917$` \u21d2 **\u62d3\u6251\u673a\u5236\u7ed9\u4e0d\u51fa `c_d=c_{\\rm req}$`**\uff08\u4ec5 `Q\\ne0$`\uff09\uff1b\u539f\u8bc1\u660e\uff08`k\\notin\\mathbb Z$`\uff09\u4ecd\u64a4\u56de |"),
], "R19 L7 restore")
