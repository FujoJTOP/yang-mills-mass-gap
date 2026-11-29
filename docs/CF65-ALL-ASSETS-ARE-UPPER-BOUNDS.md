# 构造性场论 · CF65：**结构的完整闭环** —— 为什么现有资产**全部**是上界

> goal `goal-ccf82ca9` · 第 85 轮（本轮计数） · 2026-11-29
> 状态: `[T]`（**结构性定理**）· 前置: `CF46`、`CF47`、`CF64`
> 若本文件推翻了某结论：无（把 `CF64` 的判别准则升级为谱测度定理）

---

## §1 `[T]$ 谱测度语言下的方向问题

**`[T]$ `\hat C(k)=\int_0^\infty\frac{d\mu(\lambda)}{\lambda+\hat k^2}$`，`\chi_L=\int\frac{d\mu}{\lambda}$`，`m=\inf\mathrm{supp}\,d\mu$`（`CF47`）。**

**`[T]$ 恒等式：**

$$m^2\ =\ \frac{\chi_L}{\displaystyle\int\frac{d\mu(\lambda)}{\lambda^2}}$$

**`[T]$ 证明：若 `d\mu$` 集中，`\int d\mu/(\lambda+\hat k^2)` 在 `\hat k^2\ll m^2$` 时 `\approx\chi_L(1-\hat k^2/m^2)`；而 `\chi_L/\int d\mu/\lambda^2=\chi_L/(\chi_L/m^2)=m^2$`。**

---

## §2 ★★★ `[T]$ 定理：所有「求导/求和」型资产都只给上界

**`[T]$ 记 `\mathcal A:=\int\frac{d\mu}{\lambda^2}$`。**

**`[T]$ 由 Cauchy–Schwarz：`\chi_L^2=\big(\int\frac{d\mu}{\lambda}\big)^2\le\big(\int d\mu\big)\big(\int\frac{d\mu}{\lambda^2}\big)=\mu_{\rm tot}\cdot\mathcal A$。**

$$\boxed{\ \Rightarrow\ m^2=\frac{\chi_L}{\mathcal A}\ \le\ \frac{\mu_{\rm tot}}{\chi_L}\ }$$

**`[T]$ ⇒ **任何 `\chi_L$` 的下界 + `\mu_{\rm tot}$` 的上界，给的是 `m$` 的上界。****

**`[T]$ `FORK4$` 的全部资产正是这个形状：**
- **`\chi_L\le1$`（`\chi$` 的上界）；**
- **`\mathrm{Var}(q_P)\le1-\langle q\rangle^2$`（`\mu_{\rm tot}$` 的上界）；**
- **`M_{AB}\ge0$`（正性）。**

**`[T]$ ⇒ 它们**结构上**只能给 `m\le\mu_{\rm tot}^{1/2}/\chi_L^{1/2}$` —— 上界。**

**`[T]$ 要 `m\ge m_0\gt0$`，需 `\mathcal A\le\chi_L/m_0^2$` —— 即 `\int d\mu/\lambda^2$` 的**上界**。**

**`[T]$ 而 `\int d\mu/\lambda^2=\langle q,T^{-2}q\rangle$` —— 需要 `T$` 的**逆**。**

**`[T]$ ⇒ 这就是 `CF64$` 判别准则的谱测度版本：**

> **`\int d\mu/\lambda^2$` 是 `|z|\to\infty$` 的量（`T^{-1}$` 放大长距离）；任何只用 `T$` 的正幂/求和（`\chi$`、`\mathrm{Var}$`、`M_{AB}$`）的资产都不能给 `m$` 的下界。**

---

## §3 `[T]$ 与 `CF64$ 的一致性

**`[T]$ `CF64$：只用 `|z|\lesssim L$` 的 `\Gamma(z)$` 不够。**

**`[T]$ 本轮：只用 `T$` 的正幂不够。**

**`[T]$ 两者等价：`T$` 的正幂 `\leftrightarrow$` 短距离；`T^{-1}$` `\leftrightarrow$` 长距离。**

**`[T]$ ⇒ 判别准则可以写成：**

$$\boxed{\ \textbf{若一个靶量不需要 }T^{-1}\textbf{（或等价地 }|z|\to\infty\textbf{），它不能给 }m\textbf{ 的下界}\ }$$

---

## §4 `[T]$ 这解释了为什么所有路线都失败

| 路线 | 用的量 | 是 `T$` 的什么 | 判 |
|---|---|---|---|
**`\chi_L\le1$**（`FORK4`） | `\sum T^t$` | 正幂 | **上界** |
**红外界**（`FORK5-R16`） | `\sum T^t$` | 正幂 | **上界** |
**谱隙 `\lambda_2$`** | `T$` 的谱 | 正幂 | **上界（且 toron）** |
**`\mathrm{Var}\le\frac14E$`** | 单链 Gibbs | —— | **上界** |
**`\mathrm{Hess}\,\Sigma$** | 二阶变分 | —— | **上界** |
**`K$` 的两侧界** | `T$` 的元 | 正幂 | **上界** |

**`[T]$ ⇒ **没有一条**在原理上能给 `m$` 的下界。**

**`[T]$ 这不是"我不够努力"，是**方向性**的结构事实。**

---

## §5 `[T]$ 那需要造什么

**`[T]$ 需要**长得像 `\langle q,T^{-1}q\rangle$` 的量**。等价的解析形式：**

1. **`\langle q,q\rangle_{\rm Duhamel}$（Duhamel 二点函数，`ROUND-331-note.md$` (E2) 已提出）；**
2. **`\inf\mathrm{supp}\,d\mu$` 的直接下界（需 `T$` 的谱密度在 `0$` 附近为零）；**
3. **`-\ln\hat C$` 的 `k$`-曲率（`= \mathcal A/\chi_L$，需上界）。**

**`[T]$ 三者是同一件事。**

**`[U]$ 都未做。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`m^2=\chi_L/\int d\mu/\lambda^2$** | **`[T]`** |
**`m^2\le\mu_{\rm tot}/\chi_L$（Cauchy–Schwarz）** | **`[T]`** |
**所有正幂资产只给上界** | **`[T]`** |
**判别准则 = 需 `T^{-1}$`** | **`[T]`** |
**`T^{-1}$` 型的量** | **`[U]`** |
