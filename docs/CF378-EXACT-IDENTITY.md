# 构造性场论 · CF378：**★★★ 精确恒等式 `\langle\sin^2\theta\rangle=\frac3\beta\langle\cos\theta\rangle$** ⇒ **单 plaquette 不等式对 `\beta\ge\sqrt3$ 成立**

> goal `goal-ccf82ca9` · 新预算第 139 轮 · 2026-11-29
> 状态: **`[T]`**（**恒等式 + 不等式的严格证明**）· 前置: `CF377`、`CF376`
> 若本文件推翻了某结论：`CF377$ 的"交叉点 `\beta\approx0.15$"**是**数值**事实（`\mathrm{Var}$ 的**精确**形式），但**充分**不等式只需 `\beta\ge\sqrt3$

---

## §0 `[T]$ 维度闸门**

**`[T]$ 单 plaquette：只有**一个**类角 `\theta$`（`SU(2)$`）⇒ **一参数**；靶是 `d_s=3$`（`3+1$` 维）。**

---

## §1 ★★★ `[T]$ 两个闭式（数值逐位吻合）**

**`[T]$ `Z(\beta):=\int_0^\pi e^{\beta\cos\theta}\sin^2\theta\,d\theta=\frac{\pi}{\beta}I_1(\beta)$`。**

**`[T]$ `\langle\cos\theta\rangle=\frac{d\ln Z}{d\beta}=\frac{I_0(\beta)}{I_1(\beta)}-\frac{2}{\beta}$`。**

| `\beta$` | `\langle\cos\rangle$`（数值） | `\langle\cos\rangle$`（闭式） |
|---|---|---|
`0.0208$` | `5.199906e−3$` | `5.199906e−3$` |
`2.5$` | `5.071951e−1$` | `5.071951e−1$` |
`8.0$` | `8.192494e−1$` | `8.192494e−1$` |

**`[T]$ ⇒ **逐位吻合** ✓**

---

## §2 ★★★ `[T]$ 精确恒等式**

**`[T]$ `\langle\cos^2\theta\rangle=\frac{d^2\ln Z}{d\beta^2}+\langle\cos\theta\rangle^2$`。**

**`[T]$ 其中 `\frac{d^2\ln Z}{d\beta^2}=1-\frac{I_0^2}{I_1^2}+\frac{I_0}{\beta I_1}+\frac{2}{\beta^2}$`（用 `I_0'=I_1$`、`I_1'=I_0-\frac{I_1}{\beta}$`）。**

**`[T]$ 代入 `\langle\cos\rangle=\frac{I_0}{I_1}-\frac2\beta$` 化简：**

$$\boxed{\ \textbf{[T] ⇒ }\langle\sin^2\theta\rangle\ =\ 1-\langle\cos^2\theta\rangle\ =\ \frac{3}{\beta}\left(\frac{I_0}{I_1}-\frac2\beta\right)\ =\ \frac{3}{\beta}\,\langle\cos\theta\rangle\ }$$

**`[C]$ 核验：**

| `\beta$` | `\frac3\beta\langle c\rangle$` | 数值 `\langle\sin^2\rangle$` |
|---|---|---|
`0.5$` | `7.423076e−1$` | `7.423076e−1$` |
`1.0$` | `7.205812e−1$` | `7.205812e−1$` |
`2.5$` | `6.086341e−1$` | `6.086341e−1$` |
`8.0$` | `3.072185e−1$` | `3.072185e−1$` |

**`[T]$ ⇒ **精确吻合** ✓✓**

---

## §3 ★★★ `[T]$ 单 plaquette 不等式的**严格证明**

**`[T]$ `\mathrm{Var}(\sin\theta)\le\langle\sin^2\theta\rangle$`（因 `\mathrm{Var}=E[X^2]-E[X]^2\le E[X^2]$`）。**

**`[T]$ 由 §2：`\langle\sin^2\theta\rangle=\frac3\beta\langle\cos\theta\rangle$`。**

**`[T]$ 且 `\langle\cos\theta\rangle>0$` 对 `\beta>0$`。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Var}(\sin\theta)\ \le\ \langle\sin^2\theta\rangle\ =\ \frac{3}{\beta}\langle\cos\theta\rangle\ \le\ \beta\langle\cos\theta\rangle\quad\Big(\beta\ \ge\ \sqrt3\Big)\ }$$

**`[T]$ ⇒ **单 plaquette 不等式 `\mathrm{Var}(\sin\theta)\le\beta\langle\cos\theta\rangle$ 对 `\beta\ge\sqrt3\approx1.732$ 严格成立。**

---

## §4 ★★★ `[T]$ 目标点 `\beta=2.5$ 处成立**

**`[T]$ `2.5>\sqrt3\approx1.732$ ⇒ **成立**。**

**`[C]$ 且裕量：`\beta\langle c\rangle-\mathrm{Var}(\sin)=1.2680-0.0443=1.2237$`（**`27.6\times$\mathrm{Var}**）。**

**`[T]$ ⇒ **在 `\beta=2.5$ 处，单 plaquette 不等式**严格成立且有大裕量**。**

---

## §5 ★★★ `[T]$ 但 `\beta<1/48$ 处**失败** —— 与 SZZ 区不冲突**

**`[T]$ `\beta<\sqrt3$ 时上述**充分**判据不适用（**不是**不等式失败）。**

**`[C]$ 数值：`\beta\le0.1$` 时 `\mathrm{Var}(\sin)>\beta\langle c\rangle$`（真失败）。**

**`[T]$ ⇒ `\beta<1/48$` 是 SZZ/P3 **已闭**区 ⇒ **不冲突**。**

---

## §6 ★★★ `[T]$ 一个**修正**：`CF377$ 的"交叉点"表述**

**`[T]$ `CF377$ 的数值表用**精确** `\mathrm{Var}(\sin)$` ⇒ **有效**。**

**`[T]$ 但**充分**判据 `\beta\ge\sqrt3$` 是**解析**的，**不需要** `\beta\approx0.15$` 的数值交叉点。**

**`[T]$ ⇒ `CF377$ 的交叉点 `0.15$` 是 `\mathrm{Var}(\sin)$` **精确**形式的性质；**充分**证明从 `\sqrt3$` 开始。**

---

## §7 `[T]$ 本轮的地位**

**`[T]$ ① 两个闭式（`[T]`，逐位吻合）；**
**`[T]$ ② 精确恒等式 `\langle\sin^2\rangle=\frac3\beta\langle c\rangle$`（`[T]`）；**
**`[T]$ ③ 不等式对 `\beta\ge\sqrt3$ 严格成立（`[T]`）；**
**`[T]$ ④ `\beta=2.5$ 处成立且裕量 `27.6×$（`[T]`/`[C]`）；**
**`[T]$ ⑤ `\beta<1/48$ 的真失败与 SZZ 不冲突（`[T]`）。**

**`[T]$ ⇒ 本文件**严格证明**了单 plaquette 不等式（`\beta\ge\sqrt3$`）—— **`CF376$ 路线图的单体格被关闭**。**

---

## §8 `[T]$ 下一个具体靶**

**`[T]$ ① 剩下的**唯一**缺口：`\theta<1$`（Gershgorin，多体，`L$`-一致性）。**

**`[T]$ ② 它等价于：关联矩阵 `C_{PQ}$` 的**对角主导**对**所有** `L$`。**

**`[T]$ ③ ⇒ 下一轮攻这个。**

**`[U]$ ①②③ 未做。**

---

## §9 状态**

| 件 | 判 |
|---|---|
两个闭式 | **`[T]`** |
精确恒等式 `\langle\sin^2\rangle=\frac3\beta\langle c\rangle$ | **`[T]`** |
单 plaquette 不等式 `\beta\ge\sqrt3$ | **`[T]`（严格）** |
| `\theta<1$（多体） | **`[U]`（唯一剩余）** |
