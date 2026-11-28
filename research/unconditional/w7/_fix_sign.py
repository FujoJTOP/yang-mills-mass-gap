import io, os
note = """

> **?? ?????? 106 ???? 2?**??? `m=\\ln\\frac{1-\\sigma_{(1)}/(2\\beta)}{1-\\sigma_{(2)}/(2\\beta)}`?`\\sigma_{(1)}\\ge\\sigma_{(2)}`?
> ?? `m<0`?**???**??????
> $$m=\\ln\\frac{1-\\sigma_{(2)}/(2\\beta)}{1-\\sigma_{(1)}/(2\\beta)}+O(e^{-\\beta\\Delta'})$$
> ???? `m=-\\ln\\frac{1-\\sigma_{\\max}/(2\\beta)}{1-\\sigma_{\\min}/(2\\beta)}`
> ????`T|_P=e^{\\beta v_1}(1-\\sigma/(2\\beta))` ? **`T` ????????**??**? `\\sigma`**??
> **???`m\\to0`???**?????? `docs/FORK2-FINAL-STATE-R67.md` ? 106 ??
"""
targets = [
 "docs/CONDITIONAL-THEOREM-FINAL.md",
 "docs/FORK2-CLEAN-STATE.md",
 "docs/FORK2-FINAL-TECHNICAL-SUMMARY.md",
 "docs/THEOREM-MODEL-CLASS-CLOSURE.md",
 "docs/TJ-SECOND-ORDER-CLOSED-FORM.md",
]
for t in targets:
    with io.open(t,"a",encoding="utf-8") as f:
        f.write(note)
    print("appended note to",t)
