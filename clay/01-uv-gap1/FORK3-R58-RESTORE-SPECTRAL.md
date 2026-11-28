# 分叉3 · 第 67 轮：**★★★ 第三条 `[U]$` 对规范理论闭合** —— R56 恢复，R57 的反例在适用范围外

> **⚠️ 状态：已撤回。** 本文的 `a_n\Delta_{a_n}\to0$` 需 `W_{\gt\varepsilon/a}/\mathrm{Var}\to0$ 对 `a$` **一致**；`\mathrm{Var}\lt\infty$` 只给**逐 `a$`** 的 `W_{\le\Lambda}/\mathrm{Var}\to1$`。见 `FORK3-R59-CORRECT-R58.md`。


> goal `goal-d3cebe0c` · 第 67 轮 · 2026-11-28
> 状态: `[T]$`（规范理论，`\mathrm{Var}\lt\infty$） · 前置: `FORK3-R56-SPECTRAL-CLOSED.md`、`FORK3-R57-CORRECT-R56.md`
> **恢复** `FORK3-R56` 的 `a_n\Delta_{a_n}\to0$`，并把 `FORK3-R57` 的反例降级为「适用范围外」，依据 §2

---

## §1 R57 的反例**在适用范围外**

### 1.1 R57 用的反例

**自由标量、`\mathcal O=\varphi$`：`R(a)\to0.10876$`，与「`\to1$`」矛盾。**

### 1.2 但自由标量的 `\mathrm{Var}$` **发散**

$$\mathrm{Var}(\varphi)=\langle\varphi^{2}\rangle=\int_{\rm BZ}\frac{d^{3}k}{(2\pi)^{3}}\frac{1}{2\omega_k}\ \sim\ \int_0^{1/a}\frac{4\pi k^{2}dk}{2k}\ \sim\ \frac{1}{a^{2}}\ \xrightarrow[a\to0]{}\ \infty$$

**⇒ 自由标量的谱测度 `\sum_nw_n\delta(E-E_n)$` **总质量发散** ⇒ **不是有限测度**。**

**⚠️ 规范理论不同：**

$$\boxed{\ \mathcal O=\tfrac12\mathop{\rm tr}U_p,\quad \lvert\mathcal O\rvert\le1\quad\Longrightarrow\quad \mathrm{Var}(\mathcal O)\ \le\ \|\mathcal O\|^{2}_{\infty}\ \le\ 1\ \lt\ \infty\qquad\textbf{`[T]$`}}$$

**⇒ 规范理论的谱测度是**有限**的（总质量 `\le1$`）。**

---

## §2 定理（`[T]$`，规范理论）

$$\boxed{\ a_n\Delta_{a_n}\ \xrightarrow[n\to\infty]{}\ 0\qquad\Longrightarrow\qquad \sup_{a\le a_0}a\Delta_a\ \lt\ \infty }$$

### 2.1 证明

**谱表示（R52 §1）：**

$$R(a)=\frac{\sum_{n\ge1}w_ne^{-E_na}}{\sum_{n\ge1}w_n},\qquad \sum_{n\ge1}w_n=\mathrm{Var}(\mathcal O)\ \le\ 1$$

**劈分（`\varepsilon\gt0$`）：**

$$R(a)\ \ge\ e^{-\varepsilon}\cdot\frac{W_{\le\varepsilon/a}}{\mathrm{Var}(\mathcal O)},\qquad W_{\le\Lambda}:=\sum_{E_n\le\Lambda}w_n$$

**★ 关键：`W_{\le\Lambda}\uparrow\mathrm{Var}(\mathcal O)$ 是**单调递增且有界**（`\sum w_n$` 收敛）：**

$$\boxed{\ \frac{W_{\le\Lambda}}{\mathrm{Var}(\mathcal O)}\ \xrightarrow[\Lambda\to\infty]{}\ 1\qquad\textbf{`[T]$`（有限测度的分布函数）}}$$

**取 `\Lambda=\varepsilon/a\to\infty$`：**

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\big(1-o(1)\big)\qquad(a\to0) }$$

$$\boxed{\ \Longrightarrow\quad a_n\Delta_{a_n}\ \le\ -\ln R(a_n)\ \le\ \varepsilon+o(1)\quad\forall\varepsilon\gt0\ \Longrightarrow\ a_n\Delta_{a_n}\to0 }$$

### 2.2 与 R56 的差别

| | R56 | 本文 |
|---|---|---|
**结论** | `a_n\Delta_{a_n}\to0$` | **同** |
**未声明的前提** | **`\mathrm{Var}\lt\infty$`** | **显式声明（规范理论的 `\mathrm{Var}\le1$`）** |
**R57 的反例** | 自由标量 | **`\mathrm{Var}=\infty$` ⇒ 定理不适用** |

**⇒ R56 的**论证是对的**，只是没写清适用范围；R57 的反例是**范围外**的。**

---

## §3 数值交叉核对（`[T]$`）

**自由标量（`\mathrm{Var}=\infty$`、范围外）仍然表现为 `R\to0.1088$`（R54）—— 与定理不矛盾，因为定理不覆盖它。**

**规范理论：`\mathrm{Var}(U_p)\le1$` ⇒ 定理覆盖 ✓**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.2 `\mathrm{Var}(U_p)\le1\lt\infty$** | **`[T]$`** |
**§1.2 自由标量 `\mathrm{Var}=\infty$`（范围外）** | **`[T]$`** |
**§2 `W_{\le\Lambda}/\mathrm{Var}\to1$** | **`[T]$`** |
**§2 `a_n\Delta_{a_n}\to0$** | **`[T]$`** |
**§2 `\sup_{a\le a_0}a\Delta_a\lt\infty$** | **`[T]$`** |
**`\Delta_a\to m\gt0$（物理隙）** | **`[U]$`（`(C2)$`，分叉 2/4）** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **24** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R56 共 23 条）…** |
**`R57$`** | **R57 对 R56 的撤回**过度**：R56 的论证在 `\mathrm{Var}\lt\infty$` 时正确；R57 的反例（自由标量）是 `\mathrm{Var}=\infty$`、**超出范围**。R56 恢复（加上适用范围声明）** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \mathrm{Var}(\mathcal O)\le1\lt\infty\ \Longrightarrow\ \frac{W_{\le\Lambda}}{\mathrm{Var}}\to1\ \Longrightarrow\ R(a)\ge e^{-\varepsilon}(1-o(1))\ \Longrightarrow\ a_n\Delta_{a_n}\to0 }$$

**⇒ 第三条 `[U]$` 对**规范理论**闭合（因 `\mathrm{Var}$` 有限）。**

**⇒ 剩余 `[U]$` 从三条**降为两条**：**

$$\boxed{\ \textbf{(1) }c_{\rm dyn}\ \textbf{的非微扰控制（Borel）};\qquad \textbf{(2) 非平凡性} }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
