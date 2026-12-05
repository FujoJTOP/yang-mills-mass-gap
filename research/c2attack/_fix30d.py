p=r'docs\C2ATTACK-30.md'
s=open(p,encoding='utf-8').read()
s=s.replace("""**等价读法（`[T]`，同一条式子的概率形式）**""",
"""**`b=2`（`m=4`）的显式一维化（`[T]`，下一轮的现成武器）**：`K*K(θ)=2πI_0(2βcos(θ/2))`（因 `cos(θ−ψ)+cosψ=2cos(θ/2)cos(ψ−θ/2)`），而 `W_2` 有 Bessel 闭式，故
$$W_4(\theta)\\ \\propto\\ \\int_0^\\pi\\Bigl[I_0\\bigl(2\\beta\\cos\\tfrac{\\theta-\\psi}2\\bigr)-I_0\\bigl(2\\beta\\cos\\tfrac{\\theta+\\psi}2\\bigr)\\Bigr]\\,\\sin\\psi\\,\\frac{I_1(2\\beta\\cos(\\psi/2))}{2\\beta\\cos(\\psi/2)}\\,d\\psi .$$
**核对**：`β=10`、`N=1200` 上该式给的 `F` 与 §1.3 的 `m=4` 迭代差 `≤5.2×10^{−4}`（标度 `1.04`，差来自 3000 点积分）。⇒ **`b=2` 的靶可以只在 `I_0,I_1` 的 1D 积分上做**；这是唯一一个能把 `m=4` 完全显式化的情形。

**等价读法（`[T]`，同一条式子的概率形式）**""")
open(p,'w',encoding='utf-8').write(s)
print("ok")
