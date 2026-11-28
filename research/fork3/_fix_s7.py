import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
old = """## \u00a77 **\u5269\u4f59 `[U]$\uff08\u4e24\u6761\uff09**"""
new = """## \u00a77 **\u5269\u4f59 `[U]$\uff08**\u4e09\u6761**\uff0c\u5747\u5df2\u964d\u5230\u6700\u5f31\u5f62\u5f0f\uff09**"""
s=s.replace(old,new,1)
# also fix the "两条" inside the section body if present
s=s.replace("\u2192 \u7b2c\u4e09\u6761 `[U]$` \u964d\u4e3a**\u77ed\u8ddd\u4e24\u70b9\u51fd\u6570\u8fde\u7eed\uff08`C^{0}$`\uff09**\u3002**",
            "\u2192 \u7b2c\u4e09\u6761 `[U]$` \u964d\u4e3a**\u77ed\u8ddd\u4e24\u70b9\u51fd\u6570\u8fde\u7eed\uff08`C^{0}$`\uff09**\uff1b\u518d\u964d\u4e3a \u00a76.13 \u7684 `W_{\\rm high}/W\\to0$`\u3002**")
io.open(f,"w",encoding="utf-8").write(s); print("s7 header fixed")
