# 分叉4 · 第 125 轮（第 12 轮）：**纯群论：`\Sigma$` 在偶扇区是**纯非对角**的**；两级截断给**正**号（`(I3f)$` 在此失败）——**但截断漏掉了奇扇区**

> goal `goal-ae804fcc` · 第 125 轮 · 2026-11-28
> 状态: `[T]`（融合规则 + 闭式两级解 + **截断的致命缺陷**） · 前置: `R124`
> 若推翻某结论：无（新增；**但指出下一轮必须包含奇扇区**）

---

## §1 `[T]$ 融合规则：`\Sigma$` 在偶扇区纯非对角

**`\Sigma=\sum_p{\rm Re\,tr}U_p$`、`{\rm Re\,tr}U_p=\chi_{1/2}(U_1U_2U_3U_4)$`。**

**`[T]$`（`SU(2)$` 融合）：**

$$\frac12\otimes\frac12\otimes\frac12\otimes\frac12\ =\ 0\oplus1\oplus2\qquad(\textbf{只有整数自旋})$$

$$\boxed{\ \textbf{⇒ }j=\tfrac12\ \textbf{不在乘积里} \Longrightarrow \langle\text{all-}\tfrac12|\,\chi_{1/2}(U_p)\,|\text{all-}\tfrac12\rangle\ =\ 0\ }$$

**（一致检验：乘积含 `j=1$`，故 `\langle\text{all-}\tfrac12|\chi_1(U_p)|\text{all-}\tfrac12\rangle\ne0$；但 `\Sigma$` 用 `\chi_{1/2}$`。）**

$$\boxed{\ \textbf{⇒ 在两级截断 }\{\text{all-}0,\ \text{all-}\tfrac12\}\ \textbf{里}\quad \Sigma\ =\ v\,\sigma_x\quad(\textbf{纯非对角})\ }$$

---

## §2 `[T]$ 两级模型**闭式**解

**`T=e^{\beta_sv\sigma_x}K e^{\beta_sv\sigma_x}$`、`K={\rm diag}(1,t)$`、`c=\cosh(\beta_sv)$`、`s=\sinh(\beta_sv)$`：**

$$T\ =\ \begin{pmatrix}c^2+s^2t & cs(1+t)\\ cs(1+t) & s^2+c^2t\end{pmatrix}$$

**`[T]$` 关键：**

$$T_{00}-T_{11}\ =\ (1-t)\big(c^2-s^2\big)\ =\ (1-t)\cosh(2\beta_sv)\ \gt\ 0\qquad(t\lt1)$$

**`[T]$` 且 `{\rm tr}\Sigma=0$` ⇒ `\langle\Sigma\rangle_2=-\langle\Sigma\rangle_1$` **精确** ⇒ `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2=2\langle\Sigma\rangle_1$`。**

| `v$` | `\beta_s$` | `T_{00}-T_{11}$` | `\langle\Sigma\rangle_1$` |
|---|---|---|---|
`0.3$` | `1.0$` | `+0.7000$` | `+0.229059$` |
`1.0$` | `4.0$` | `+0.7000$` | `+1.000000$` |
`3.0$` | `2.0$` | `+0.7000$` | `+3.000000$` |

$$\boxed{\ \textbf{⇒ 两级截断里符号}\textbf{恒为正}\ (\langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2)\ \Longrightarrow\ (I3f)\ \textbf{在此失败}\ }$$

---

## §3 ★★ `[T]$ 但两级截断有**致命缺陷**

**`[T]$` 该截断只含**偶数个 `1/2$`**（`0$` 或 `4$`）。而 `\Sigma$` 的**对角元**在**奇数个 `1/2$`** 的扇区**不为零**：**

$$1/2\otimes1/2\otimes1/2\ =\ 1/2\oplus3/2\quad(\textbf{含 }1/2\ !)$$

$$\boxed{\ \textbf{⇒ 奇扇区（}1\textbf{ 或 }3\textbf{ 条链在 }j=1/2\textbf{）有 } \Sigma\ \textbf{的非零对角元};\quad \textbf{两级截断}\textbf{完全漏掉}\textbf{它们}\ }$$

**`[T]$` 而 `K$` 在这些扇区的权是 `t^1$`、`t^3$` —— **比 `t^4$` 大**（`t\lt1$`）⇒ 奇扇区**更重要**。**

**⇒ 两级截断的「恒为正」**不能代表规范理论**。**

---

## §4 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 融合规则 ⇒ 偶扇区 `\Sigma$` 纯非对角** | **`[T]$`** |
**§2 两级闭式 `T$`；`T_{00}-T_{11}=(1-t)\cosh(2\beta_sv)\gt0$** | **`[T]$`** |
**§2 `\langle\Sigma\rangle_2=-\langle\Sigma\rangle_1$` 精确** | **`[T]$`** |
**§2 两级符号恒正 ⇒ `(I3f)$` 在截断内失败** | **`[T]$`** |
**§3 奇扇区（`1/2\otimes3\ni1/2$`）有非零对角、被截断漏掉** | **`[T]$`** |
**§3 奇扇区的 `K$`-权更大（`t^1,t^3\gt t^4$）** | **`[T]$`** |
**含奇扇区的符号** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §5 下一手（第 13 轮，具体）

**⇒ 由 §3，必须把**奇扇区**（`1$` 或 `3$` 条链在 `j=1/2$`）纳入。**

**`[T]$` 最小完整截断：`\{\text{all-}0,\ \text{one-}1/2,\ \text{all-}1/2\}$` —— 三维。**

**`[T]$` 在该截断里：**

| 态 | `K$`-权 | `\Sigma$` 对角 | `\Sigma$` 非对角 |
|---|---|---|---|
**all-`0$** | `1$` | `0$` | 到 one-`1/2$`：`v_1$` |
**one-`1/2$** | `t$` | `s_1\ne0$` | 到 all-`1/2$`：`v_2$` |
**all-`1/2$** | `t^4$` | `0$`（§1） | — |

**`[T]$` 关键：`one-1/2$` 态有 `s_1\ne0$` ⇒ **`\Sigma$` 有对角元** ⇒ 符号可以变。**

**★★ 第 13 轮：算这个三维模型的 `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2$` 的符号，作为 `(v_1,v_2,s_1,t,\beta_s)$` 的函数。**

**`[T]$` 若存在 `s_1$` 使符号为负 ⇒ `(I3f)$` 与规范理论**相容**。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净，**融合规则 + 闭式两级解 + 截断的致命缺陷**）：**

$$\boxed{\ \tfrac12^{\otimes4}=0\oplus1\oplus2\ \Longrightarrow\ \Sigma\ \textbf{在偶扇区纯非对角};\quad \langle\Sigma\rangle_2=-\langle\Sigma\rangle_1;\quad T_{00}-T_{11}=(1-t)\cosh(2\beta_sv)\gt0\ }$$

$$\boxed{\ \textbf{⇒ 两级截断符号恒正（}(I3f)\ \textbf{在此失败）};\quad \textbf{但它漏掉奇扇区}\ \big(\tfrac12^{\otimes3}\ni\tfrac12\big)\ }$$

**⇒ 本轮给出了**纯群论的、精确的**两级解，并**证明了那个截断的致命缺陷** —— 漏掉奇扇区，而奇扇区的 `K`-权更大。**

**⇒ 这是**第一次**把符号问题化为**一个有限维、可算、且群论上正确**的模型。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{含奇扇区的三维截断}.\ }$$
