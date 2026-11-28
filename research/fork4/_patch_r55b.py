import io
p="docs/FORK4-R55-STATIC-POTENTIAL-BOUND.md"
t=io.open(p,encoding="utf-8").read()
lines=t.split("\n")
note=("> **\u26a0\ufe0f \u7b2c 56 \u8f6e\u8865\u6ce8\uff08\u7b2c\u4e8c\u4e2a\u72ec\u7acb\u7f3a\u9677\uff09**\uff1a\u4e2d\u5fc3\u5bf9\u79f0\u7cbe\u786e\u65f6 `\\langle W_{\\rm fund}\\rangle=0$`\uff08`SU(2)$` \u7684 `Z_2$` \u4e2d\u5fc3\uff09\u3002\u21d2 \u672c\u6587 §2 \u7684\u8c31\u5206\u89e3\u5199\u6cd5 `\\langle W(R,T)\\rangle=\\sum|\\langle\\Omega|\\widehat W_R|n\\rangle|^2e^{-E_nT}$` \u9690\u542b `\\langle W\\rangle\\ne0$`\uff0c**\u5728\u6709\u9650\u4f53\u79ef\u4e0d\u6210\u7acb**\u3002\n"
      "> **\u21d2 `V(R)$` \u5fc5\u987b\u5728\u4e2d\u5fc3\u5bf9\u79f0\u7834\u7f3a\u7684\u8bbe\u5b9a\uff08\u6216\u5148\u53d6 `R\\to\\infty$`\uff09\u4e0b\u5b9a\u4e49\u3002\u672c\u6587\u7ed3\u8bba `m\\le V(R)$` \u4ecd\u5728\u8be5\u8bbe\u5b9a\u4e0b\u6210\u7acb\uff0c\u4f46**\u591a\u4e86\u4e00\u6761\u524d\u63d0**\u3002\u8be6\u89c1 `FORK4-R56` §4\u3002\n")
out=[lines[0],""]+[note]+lines[1:]
io.open(p,"w",encoding="utf-8").write("\n".join(out))
print("R55 note inserted")
