# -*- coding: utf-8 -*-
"""Prepend supersession banners to the two superseded round-124..137 docs.
PREPEND only (no cutting) => no truncation risk (lesson 23)."""
import io, os

banners = {
    "docs/S1-TRUNCATION-CRITICAL-CONDITION.md": """> **\u26a0\ufe0f\u26a0\ufe0f \u5df2\u88ab\u53d6\u4ee3\uff08\u7b2c 132 \u8f6e\uff09**
>
> \u672c\u6587\u7684\u300c\u4e34\u754c\u6761\u4ef6 `n_*^{2}\\varphi'(n_*)\\to\\infty`\u300d\u5728**\u5f62\u5f0f\u4e0a\u6b63\u786e**\uff08\u5b83\u5b9a\u4f4d\u4e86\u6700\u4f18\u622a\u65ad\u70b9\uff09\uff0c
> \u4f46\u7b2c 132 \u8f6e\u7ed9\u51fa\u4e86**\u66f4\u5f3a\u4e14\u66f4\u7b80\u5355**\u7684\u7ed3\u679c\uff1a
>
> $$S=\\sum_{n\\le n_*}(n!)^{\\sigma}u^{n}\\ \\le\\ 1+n_*u$$
>
> \u21d2 **`|\\Phi|\\le3` \u5bf9\u4efb\u610f `\\sigma\\gt0`** \u21d2 **\u589e\u957f\u6761\u4ef6\u51e0\u4e4e\u7a7a\u6d1e**\u3002
>
> **\u21d2 \u672c\u6587\u7684\u300c\u4e34\u754c\u6761\u4ef6\u300d\u4e0d\u518d\u662f\u74f6\u9888\uff1b\u8bf7\u4ee5 `docs/S1-GROWTH-CONDITION-IS-NEARLY-VACUOUS.md` \u4e3a\u51c6\u3002**
>
> \uff08\u672c\u6587\u7684 `f(n_*)=-n_*^{2}\\varphi'(n_*)` \u63a8\u5bfc\u4ecd\u7136\u6210\u7acb\u4e14\u6709\u7528\u3002\uff09

---

""",
    "docs/S1-UNIF-REMAINDER-CONSTANT-TARGET.md": """> **\u26a0\ufe0f\u26a0\ufe0f \u5df2\u88ab\u53d6\u4ee3\uff08\u7b2c 135 \u8f6e\uff09**
>
> \u672c\u6587\u8ba1\u7b97\u7684\u300c\u6251\u7d20\u5c55\u5f00\u7684\u5269\u4f59\u5e38\u6570 `e^{cL^{2}}`\u300d\u662f**\u9010\u56fe\u5c55\u5f00**\u7684\u5e38\u6570\uff0c
> **\u5b83\u4e0d\u662f `\\Phi` \u81ea\u8eab\u7684\u4f59\u9879**\u3002
>
> \u7b2c 135 \u8f6e\u8bc1\u660e\uff1a**`c_{\\rm dyn}` \u662f\u81ea\u80fd\u5dee\u7684 `p\\to0` \u7cfb\u6570 \u21d2 \u5c40\u90e8\u91cf \u21d2 \u4e0e `L` \u65e0\u5173**\uff08\u4f53\u79ef\u4fee\u6b63 `O(e^{-c/a})`\uff09\uff0c
> \u6545 **`(A)_{\\rm unif}` \u4e0d\u9700\u8981\u4efb\u4f55\u4f53\u79ef\u4f30\u8ba1**\u3002
>
> **\u21d2 \u672c\u6587\u7684 `e^{o(L)}` \u76ee\u6807\u4e0d\u518d\u662f\u74f6\u9888\uff1b\u8bf7\u4ee5 `docs/S1-UNIF-REDUCES-TO-LOCALITY.md` \u4e3a\u51c6\u3002**
>
> \uff08\u672c\u6587\u7684 `{\\rm coef}_k(n)\\sim n^{k}/k!` \u4ecd\u7136\u6210\u7acb\uff0c\u4e14\u662f\u300c\u9010\u56fe\u5c55\u5f00\u5bb9\u6613\u7206\u70b8\u300d\u7684\u6709\u6548\u8bf4\u660e\u3002\uff09

---

""",
}

for path, banner in banners.items():
    if not os.path.exists(path):
        print("SKIP missing:", path); continue
    with io.open(path, encoding="utf-8") as f:
        txt = f.read()
    if "\u5df2\u88ab\u53d6\u4ee3" in txt[:400]:
        print("already has banner:", path); continue
    with io.open(path, "w", encoding="utf-8") as f:
        f.write(banner + txt)
    print("banner prepended:", path)
print("done")
