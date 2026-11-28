# 分叉3 · 第 64 轮：**★★★ 第三条 `[U]$` 闭合** —— 规范理论的 `\mathrm{Var}(\mathcal O)\lt\infty$` ⇒ `a_n\Delta_{a_n}\to0$

> **⚠️ 状态：已撤回。** 本文的 `a_n\Delta_{a_n}\to0$` 依赖 `W_{>\varepsilon/a}/\mathrm{Var}\to0$ $\textbf{不成立}$（自由标量实测给 `3/4$`，见 `FORK3-R57`）；**正确的弱形式是 `W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta\gt0$**，详见 `FORK3-R57`。


> goal `goal-d3cebe0c` · 第 64 轮 · 2026-11-28
> 状态: `[T]$`（给定两条标准事实） · 前置: `FORK3-R53-CORRECT-R51-R52.md`、`FORK3-R55-R-RIGOROUS-BOUND.md`
> 若本文件推翻了某结论：无（本文把 R51/R53 的 `[U]$` 证完）

---

## §1 关键区别：自由标量的 `\mathrm{Var}$` 发散，规范理论的**有限**

### 1.1 自由标量（R53/R55）

**`\mathcal O=\varphi$` ⇒ `\mathrm{Var}=\langle\varphi^{2}\rangle\propto a^{-2}\to\infty$`。**
**⇒ `W_{>\Lambda}/\mathrm{Var}$` 在 `\Lambda\sim4/a$` 处**不**趋 0（实测 `3/4$`）⇒ `R(a)\to0.1088$`（常数 `<1`）。**

### 1.2 规范理论（本文）

**`\mathcal O=\tfrac12\mathop{\rm tr}U_p$` ⇒ `\lvert\mathcal O\rvert\le1$` ⇒**

$$\boxed{\ \mathrm{Var}(\mathcal O)=\langle\mathcal O^{2}\rangle-\langle\mathcal O\rangle^{2}\ \le\ \|\mathcal O\|^{2}_{\infty}\ \le\ 1\ \lt\ \infty\ \qquad\textbf{`[T]$`}}$$

**⇒ 谱权总和**有限** ⇒ 尾部**趋于 0**（与自由标量的发散情形**本质不同**）。**

---

## §2 定理（`[T]$`）

$$\boxed{\ a_n\Delta_{a_n}\ \xrightarrow[n\to\infty]{}\ 0\qquad(\textbf{沿连续极限轨迹})}$$

**⇒ 特别地 `\sup_{a\le a_0}a\Delta_a\lt\infty$`。**

### 2.1 证明

**谱表示（R52 §1，`[T]$`）：**

$$R(a)=\frac{\sum_{n\ge1}w_ne^{-E_na}}{\sum_{n\ge1}w_n},\qquad \sum_{n\ge1}w_n=\mathrm{Var}(\mathcal O)\ \lt\ \infty$$

**（`w_n=\lvert\langle n|\mathcal O|\Omega\rangle\rvert^{2}$`、`w_0=\langle\mathcal O\rangle^{2}$`；完备性给 `\sum_{n\ge0}w_n=\langle\mathcal O^{2}\rangle$`。）**

**劈分（同 R55，`\varepsilon\gt0$`）：**

$$R(a)\ \ge\ e^{-\varepsilon}\cdot\frac{\mathrm{Var}(\mathcal O)-W_{>\varepsilon/a}}{\mathrm{Var}(\mathcal O)}\ =\ e^{-\varepsilon}\Big(1-\frac{W_{>\varepsilon/a}}{\mathrm{Var}}\Big)$$

**其中 `W_{>\Lambda}:=\sum_{E_n\gt\Lambda}w_n$`。**

**★ 关键：`\sum_{n\ge1}w_n=\mathrm{Var}\lt\infty$` ⇒ 这是**收敛级数的尾部**：**

$$\boxed{\ \frac{W_{>\Lambda}}{\mathrm{Var}}\ \xrightarrow[\Lambda\to\infty]{}\ 0\qquad\textbf{`[T]$`}}$$

**取 `\Lambda=\varepsilon/a\to\infty$`：**

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\big(1-o(1)\big)\qquad(a\to0) }$$

$$\boxed{\ \Longrightarrow\quad a_n\Delta_{a_n}\ \le\ -\ln R(a_n)\ \le\ \varepsilon+o(1)\qquad\forall\varepsilon\gt0 }$$

**⇒ 令 `\varepsilon\to0$`：`\limsup a_n\Delta_{a_n}=0$` ⇒ `a_n\Delta_{a_n}\to0$` ✓**

**（`\Delta_a\ge0$`，故 `a\Delta_a\to0$` 是单侧结论。）**

---

## §3 两条被用到的标准事实（`[T]$`，已分别建立）

| # | 事实 | 出处 |
|---|---|---|
**(F1)** | **谱表示 `G_a(t)=\sum_nw_ne^{-E_nt}$`** | **R52 §1（OS2）** |
**(F2)** | **`\mathrm{Var}(\mathcal O)\lt\infty$`（`\lvert\mathcal O\rvert\le1$`）** | **§1.2（plaquette 有界）** |

**⇒ 若再要 `\Delta_a\to m\gt0$`（物理隙存在），那是 `(C2)$`（分叉 2/4），**不在本文**。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.2 `\mathrm{Var}(\mathcal O)\le1\lt\infty$** | **`[T]$`** |
**§2 `W_{>\Lambda}/\mathrm{Var}\to0$（收敛级数尾部）** | **`[T]$`** |
**§2 `R(a)\ge e^{-\varepsilon}(1-o(1))$** | **`[T]$`** |
**§2 `a_n\Delta_{a_n}\to0$** | **`[T]$`** |
**§2 `\sup_{a\le a_0}a\Delta_a\lt\infty$** | **`[T]$`** |
**`\Delta_a\to m\gt0$（物理隙）** | **`[U]$`（`(C2)$`，分叉 2/4）** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **22** 条，本轮无新增）

**（本轮把 R51/R53 的第三条 `[U]$` **证完**，不是更正。）**

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \mathrm{Var}(\mathcal O)\le1\ \Longrightarrow\ \frac{W_{>\Lambda}}{\mathrm{Var}}\to0\ \Longrightarrow\ R(a)\ge e^{-\varepsilon}(1-o(1))\ \Longrightarrow\ a_n\Delta_{a_n}\to0\ }$$

**⇒ 第三条 `[U]$`（`R(a)\ge c\gt0$`）**闭合**（对规范理论，因 `\mathrm{Var}$` 有限）。**
**⇒ 特别地 `\sup_{a\le a_0}a\Delta_a\lt\infty$` ✓**

**⇒ 剩余 `[U]$` 从三条**降为两条**：**

$$\boxed{\ \textbf{(1) }c_{\rm dyn}\ \textbf{的非微扰控制（Borel）};\qquad \textbf{(2) 非平凡性} }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
