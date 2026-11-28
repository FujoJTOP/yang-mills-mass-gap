import io
p="docs/FORK4-R19-FINAL-CONSOLIDATED-STATE.md"
t=io.open(p,encoding="utf-8").read()
anchor="**\u21d2 \u5341\u56db\u6761\u5168\u90e8**\u4e0d\u80fd**\u63a8\u51fa `(I3f)`\uff08`FORK4-R14` \u00a73 \u9010\u6761\u969c\u788d\uff09\u3002**"
cov = anchor + """

**\u26a0\ufe0f \u7b2c 42 \u8f6e\uff1a\u6570\u503c\u8986\u76d6\u8868**\uff08`research/fork4/_CONSOLIDATED_VERIFY.py`\uff0c9 \u4e2a\u677f\u5757\uff0c`ALL CHECKS PASSED: OK`\uff09

| \u5f15\u7406 | \u6570\u503c\u6838\u9a8c | \u5907\u6ce8 |
|---|---|---|
| L1 | \u2014 | \u8c31\u8868\u793a\uff0c\u7ed3\u6784\u6027 |
| **L2 / L2\u2032 / L2\u2033** | **\u2713** | \u5939\u903c\u3001\u66f4\u7d27\u3001\u6536\u655b\u7387\uff084 \u6d4b\u5ea6 + 2000 \u968f\u673a\uff09 |
| L3 | \u2014 | \u7531 L14 \u63a8\u51fa |
| L4 | \u2014 | \u4e09\u5206\u6cd5\uff0c\u5206\u7c7b\u6027 |
| L5 | \u2014 | \u5e42\u5f8b\u81f4\u547d\uff0c\u89e3\u6790 |
| **L6 / L7** | **\u2713** | \u5e38\u6570 `c_req`\u3001`k=22/3\u2209\u2124`\uff08\u00a70\uff09 |
| **L8** | **\u2713** | \u8def\u5f84\u94fe `0.2251`\u3001\u73af\u9762 `8\u03c0\u00b2d` |
| L9 | \u2014 | \u6247\u533a\u6027\uff0c\u7ed3\u6784\u6027 |
| **L10** | **\u2713** | 4 \u7ec4 `\u00d7` 5 `\\beta` \u7cbe\u786e |
| L11 | \u2014 | \u9762\u79ef\u5f8b \u21d2 \u975e\u5e73\u51e1\uff0c\u7ed3\u6784\u6027 |
| L12 | \u2014 | `n`-\u70b9\u805a\u7c7b\uff0c\u89e3\u6790\uff08Cauchy\u2013Schwarz\uff09 |
| **L13 / L14** | **\u2713** | `\\rho=0.9/0.5/0.1`\uff1a\u968f\u673a sup `\u2264\\rho`\u3001\u6700\u4f18 `=\\rho` |

**\u21d2 \u53ef\u6570\u503c\u5316\u7684 8 \u6761\u5168\u90e8\u8986\u76d6\uff1b\u5269\u4e0b 6 \u6761\uff08L1/L3/L4/L5/L9/L11/L12\uff09\u662f\u7ed3\u6784/\u89e3\u6790\u6027\u3002**"""
if anchor in t:
    t=t.replace(anchor,cov,1)
    io.open(p,"w",encoding="utf-8").write(t)
    print("coverage table inserted")
else:
    print("ANCHOR MISS")
