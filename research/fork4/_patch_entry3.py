import io
p="docs/FORK4-I3F-ENTRY.md"
t=io.open(p,encoding="utf-8").read()
anchor="## \u00a78 \u8ddd\u79bb Clay"
add = """## \u00a77quater **\u56fa\u5316\u5230 R108**\uff08\u7b2c 29\u201351 \u6761\u7ebf + \u5168\u90e8\u66f4\u6b63\uff09

### `[T]$` \u4e09\u4e2a**\u7ed3\u6784\u6027\u5b9a\u7406**

| # | \u5185\u5bb9 | \u51fa\u5904 |
|---|---|---|
| **\u5b9a\u7406 38** | **\u4efb\u4f55\u53ea\u6d89\u53ca `\\{Z_n\\}$` \u7684\u4e0d\u7b49\u5f0f\u90fd\u88ab\u771f\u5b9e\u8c31\u81ea\u52a8\u6ee1\u8db3** \u21d2 \u77e9\u8def\u7ebf\u5c01\u95ed | `R103` |
| **\u5b9a\u7406 39** | **`\\rho(m)=1=\\rho(\\sqrt\\sigma)$\uff1b`\\sqrt\\sigma$` \u662f\u552f\u4e00\u540c\u901f\u7387\u5019\u9009** | `R105` |
| **BV \u7b49\u4ef7** | **`\\int|d(m/\\sqrt\\sigma)/d\\beta|\\lt\\infty\\iff(I3f)$** \u21d2 **\u65e0\u4e2d\u95f4\u5f3a\u5ea6** | `R107` |

### `[T]$` **\u4e94\u6b21\u66f4\u6b63**\uff08\u5168\u90e8\u843d\u6863\uff09

| # | \u64a4\u56de/\u66f4\u6b63 | \u4f9d\u636e |
|---|---|---|
| 1 | `R76` \u00a72.2/\u00a74\uff1a`\\mathrm{Var}(\\widehat W_R)\\sim e^{-mR}$` | \u9519\uff08\u5468\u957f\u5f8b\uff09\u2014\u2014 `R99` |
| 2 | `R67` \u00a73\uff1a`Z_n$` \u5173\u4e8e `\\beta$` \u9012\u51cf | \u9519\uff08\u9012\u589e\uff09\u2014\u2014 `R102` |
| 3 | `R98` \u00a73\uff1a\u8de8\u6247\u533a\u7a77\u4e3e\u8868\u7b2c 1 \u884c | \u9519\u2014\u2014 `R99` |
| 4 | `R101` \u00a71\uff1a`Z_n$` \u9012\u51cf \u21d2 \u4e00\u81f4\u4e0b\u754c | \u9519\uff08\u5047\u89e3\uff09\u2014\u2014 `R101` |
| 5 | `R106` \u00a74\uff1a\u300c\u5f3a\u5ea6\u533a\u95f4\u300d`o(1)`\\lt BV \\lt `O(a^2)$` | \u9519\uff08BV \u2261 `(I3f)$`\uff09\u2014\u2014 `R107` |

### `[T]$` \u4e24\u6761**\u68c0\u6d4b\u5668**

| # | \u68c0\u6d4b\u5668 | \u6293\u4f4f\u8fc7 |
|---|---|---|
| **D1** | \u4efb\u4f55\u7ed9 `m/\\sqrt\\sigma\\le c$` \u4e14 `c\\lt3.5$` \u7684\u8bba\u8bc1\u5fc5\u9519 | `R98` |
| **D2** | \u4efb\u4f55\u7ed9 `m(\\beta)\\ge c\\gt0$` \u5bf9\u4e00\u5207 `\\beta$` \u4e00\u81f4\u7684\u8bba\u8bc1\u5fc5\u9519 | `R101` |

### `[T]$` \u6700\u7ec8\u7f3a\u53e3\u4e0e\u552f\u4e00\u5019\u9009

$$\\boxed{\\ \\textbf{\u7f3a\u53e3}:\\ \\liminf_{\\beta\\to\\infty}\\frac{m}{\\sqrt\\sigma}\\gt0;\\qquad \\textbf{\u552f\u4e00\u5019\u9009}:\\ Q=\\sqrt\\sigma\\ (\\textbf{\u5b9a\u7406 39});\\qquad \\textbf{\u65e0\u4e2d\u95f4\u5f3a\u5ea6}\\ (R107)\\ }$$

### `[T]$` \u7b2c 29\u201351 \u6761\u7ebf\u7684\u5931\u8d25\u5f52\u7c7b

**\u5747\u843d\u5165 `R91` \u7684 `F1`\u2013`F6`\uff08`F1` \u5360\u591a\u6570\uff09\u3001\u6216\u88ab\u4e0a\u8ff0\u4e09\u4e2a\u5b9a\u7406\u5c01\u95ed\u3002**

---

"""
if anchor in t:
    t=t.replace(anchor,add+anchor,1)
    io.open(p,"w",encoding="utf-8").write(t)
    print("7quater inserted")
else:
    print("MISS")
