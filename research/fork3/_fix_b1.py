import io
f="docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md"
s=io.open(f,encoding="utf-8").read()
old="**\u7b49\u4ef7\u7684\u5177\u4f53\u5f62\u5f0f\uff08\u672c\u9879\u76ee\u7528\u8fc7\u7684\u4e09\u79cd\uff0c\u4e92\u76f8\u53ef\u63a8\uff09\uff1a**"
new=("**\u26a0\ufe0f \u5df2\u64a4\u56de\uff1a\u4e0d\u662f\u300c\u4e92\u76f8\u53ef\u63a8\u300d\u3002** `(H\\text{-}UV)_2$` **\u4e25\u683c\u5f3a\u4e8e** `(H\\text{-}UV)_1$`\uff08\u5b83\u542b\u8d28\u91cf\u9699\uff1a`G(0)=\\chi$`\uff09\uff1b"
     "\u81ea\u7531\u65e0\u8d28\u91cf\u573a\u7ed9 `(H\\text{-}UV)_1$` \u771f\u3001`(H\\text{-}UV)_2$` \u5047\u3002\u94fe\u4e0a\u53ea\u80fd\u7528 `(H\\text{-}UV)_1$`\u3002"
     "\u89c1 `FORK3-R99-CORRECT-HUV2.md`\u3002\n\n**\u5177\u4f53\u5f62\u5f0f\uff08\u4e09\u79cd\uff0c**\u5f3a\u5f31\u4e0d\u540c**\uff09\uff1a**")
n=s.count(old)
s=s.replace(old,new)
io.open(f,"w",encoding="utf-8").write(s)
print("replaced:",n)
