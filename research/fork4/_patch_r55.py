import io
p="docs/FORK4-R55-STATIC-POTENTIAL-BOUND.md"
t=io.open(p,encoding="utf-8").read()
anchor="## §6 \u72b6\u6001"
add = """## \u00a75bis `[T]$ `\\mu$\u7684\u76f8\u6d88\u5019\u9009\u5168\u90e8\u5931\u8d25\uff08`research/fork4/_mu_cancellation_check.py`\uff09

**`V_{\\rm repr}(R)=\\sigma_{\\rm repr}R+2\\mu_{\\rm repr}$`\uff1b`{\\rm SU}(2)$`\uff1a`C_2({\\rm fund})=3/4$`\u3001`C_2({\\rm adj})=2$` \u21d2 `\\sigma_{\\rm adj}/\\sigma_{\\rm fund}=8/3$`\u3002**

| \u5019\u9009 | \u5f62\u5f0f | `\\mu$` \u76f8\u6d88\uff1f | \u7ed3\u679c |
|---|---|---|---|
**A** | `V_f(R)-V_a(R)$` | **\u2717** | `(\\sigma_f-\\sigma_a)R+2(\\mu_f-\\mu_a)$`\uff1a`\\mu$` \u53d8\u6210\u5e38\u6570\u5dee |
**B** | `V_f(R)-\\tfrac{C_f}{C_a}V_a(R)$` | **\u2717** | `\\sigma$` \u9879\u5b8c\u7f8e\u76f8\u6d88\uff0c**\u4f46\u5269 `2(\\mu_f-\\tfrac38\\mu_a)$` \u5e38\u6570** |
**C** | `V_f(R+1)-V_f(R)$` | **\u2713** | **`=\\sigma_f$` \u2014\u2014 \u7ed9 `\\sigma$`\uff0c**\u4e0d**\u7ed9 `m$` |
**D** | `V_f(R)-V_f(R')$` | **\u2713** | **`=\\sigma_f(R-R')$` \u2014\u2014 \u540c\u4e0a** |

$$\\boxed{\\ \\textbf{\u21d2 }\\mu\\ \\textbf{\u53ea\u5728}\u5dee\u5206\\textbf{\u91cc\u76f8\u6d88\uff0c\u800c\u5dee\u5206\u53ea\u7ed9 }\\sigma\\textbf{\uff1b\u4efb\u4f55\u542b**\u7edd\u5bf9** }V\\textbf{ \u7684\u7ec4\u5408\u90fd\u5e26 }\\mu\\ }$$

**\u21d2 \u300c`\\mu$` \u76f8\u6d88\u300d\u8fd9\u6761\u4fee\u8865**\u4e0d\u6210\u7acb**\u3002**

**\u26a0\ufe0f \u5173\u952e\u5bf9\u6bd4**\uff1a**`m$` \u672c\u8eab\uff08`=-\\ln\\lambda_2(T)$`\uff09\u662f\u8c31\u91cf\u3001**\u65e0** perimeter \u9879\uff1b`V(R)$` **\u5e26** `2\\mu$`\u3002**\u21d2 \u7528 `V(R)$` \u53bb\u754c `m$` \u5728\u7ed3\u6784\u4e0a\u5c31\u88ab `\\mu$` \u963b\u65ad\u3002**

---

"""
if anchor in t:
    t=t.replace(anchor, add+anchor,1)
    io.open(p,"w",encoding="utf-8").write(t)
    print("5bis inserted")
else:
    print("ANCHOR MISS")
