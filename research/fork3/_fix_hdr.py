import io
f=r"docs/FORK3-CONSOLIDATED-STATE.md"
s=io.open(f,encoding="utf-8").read()
s=s.replace("## \u00a76.11 **\u5404\u5411\u5f02\u6027\u5e38\u6570 `A_\\infty=\\frac18$`\uff08R41\u2013R48\uff09**",
            "## \u00a76.11 **\u5404\u5411\u5f02\u6027\u5e38\u6570 `A_\\infty=\\frac18$`\uff08R41\u2013R49\uff0c\u5168 `[T]$`\uff09**")
s=s.replace("**\u4e03\u6b65\u94fe\uff08\u5168 `[T]$`\uff09\uff1a**","**\u516b\u6b65\u94fe\uff08\u5168 `[T]$`\uff09\uff1a**")
io.open(f,"w",encoding="utf-8").write(s); print("headers fixed")
