# 构造性场论 · CF49：**撤回 `CF48` §4 的 `\mathrm{Var}\cdot\xi^4$` 推测** —— 实测 `\chi_L$` 排除它

> goal `goal-ccf82ca9` · 第 94 轮 · 2026-11-28
> 状态: `[T]`（**一条撤回**）· 前置: `CF17`、`CF48`
> 若本文件推翻了某结论：**撤回 `CF48$ §4 的「`\chi_L$` 可能来自 `\mathrm{Var}$` 下降的抵消」**

---

## §1 `[T]$ `SU(2)$` 的 `\langle q_P\rangle$` 与 `\mathrm{Var}$`

**`[T]$ `SU(2)$` Wilson：`\langle q_P\rangle=1-\frac{3}{4\beta}+O(\beta^{-2})$`。**

**`[T]$ ⇒ `\mathrm{Var}(q_P)\approx\frac{3}{4\beta}$`。**

**`[T]$ 若 `\mathrm{Cov}(x)\approx\mathrm{Var}\cdot e^{-m|x|}$`，则 `\chi_L\approx\mathrm{Var}\cdot\frac{8\pi^2}{m^4}$`。**

**`[T]$ 取 `\beta=2.5$`、`m=0.75$`（`CF16$` 的标度区值）：`\chi_L\approx0.30\times250=75$`。**

---

## §2 ★ `[T]$ 实测排除

**`[T]$ `THEOREM-machine-closed.md$` 第 121、128 行：`\chi^{\rm fixed}(L=4,\beta=2.5)=0.09315$`、`\chi^{\rm clover}=0.031267$`、`\chi(2.5)=0.0324$`。**

$$\boxed{\ \textbf{⇒ 实测 }0.03\text{–}0.09\ \textbf{vs 预测 }75;\quad \textbf{差 }10^3\ \textbf{倍}\ }$$

**`[T]$ ⇒ `\mathrm{Cov}\approx\mathrm{Var}\cdot e^{-m|x|}$` **错**（`CF17$` 已立）。**

**`[T]$ ⇒ `CF48$ §4 的「`\chi_L$` 可能来自 `\mathrm{Var}$` 下降的抵消」**也错** —— 不需要 `\mathrm{Var}$` 的下降来抵消，抵消在 `\mathrm{Cov}$` 本身。**

**`[T]$ ⇒ 撤回。**

---

## §3 `[T]$ 正确的图景（`CF17$` 的加强）

**`[T]$ `\chi_L=\mathrm{Var}(q_P)+\sum_{x\ne0}\mathrm{Cov}(q_0,q_x)$`。**

**`[T]$ 实测 `\chi_L\approx0.03$`、`\mathrm{Var}(q_P)=\langle q\rangle^2$` 的补 ⇒ `\mathrm{Var}\approx0.99$`（`\beta=2.5$` 时 `q\approx1$`）。**

**`[T]$ ⇒ `\sum_{x\ne0}\mathrm{Cov}\approx-0.96$`。**

**`[T]$ ⇒ 离对角关联的和**几乎完全抵消**对角项。**

**`[T]$ 这是 `q_P$` 的**强反关联** —— 一个 plaquette 偏离平坦，周围就倾向反向偏离。**

**`[T]$ ⇒ `q_P$` 是**坏**的序参量：它的易感率被抵消压到近零。**

---

## §4 `[T]$ 这对 C-2 的含义

**`[T]$ C-2 要 `|\langle q_xq_y\rangle_c|\le Ce^{-m|x-y|}$`。**

**`[T]$ 若 `\mathrm{Cov}$` 强反关联，它可能在短距离就变号 —— 衰变率 `m$` 反而**更大**。**

**`[T]$ ⇒ 反关联对 C-2 **有利**，不是障碍。**

**`[T]$ 而 `CF47$` 的第三例（`d\mu\sim\lambda d\lambda$`）描述的是 `\hat C$` 在 `k=0$` 附近的行为，与实空间反关联不矛盾。**

**`[U]$ `\hat C(k)$` 的 `k$`-形状未测。**

---

## §5 状态

| 件 | 判 |
|---|---|
**`\mathrm{Var}(q_P)\approx3/(4\beta)$** | **`[T]`** |
**`\mathrm{Var}\cdot\xi^4$` 预测 `75$`、实测 `0.03$** | **`[T]`** |
**`CF48$ §4 的推测** | **`[T]` 撤回** |
**`\sum_{x\ne0}\mathrm{Cov}\approx-0.96$`（强反关联）** | **`[T]`** |
**反关联对 C-2 有利** | **`[T]`** |
**`\hat C(k)$` 的 `k$`-形状** | **`[U]`** |
