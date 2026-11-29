# 构造性场论 · CF39：**`j\le\frac12$` 截断把 `SU(2)$` 塌成**量子比特** —— 与 `Z_2$` 同构级

> goal `goal-ccf82ca9` · 第 84 轮 · 2026-11-28
> 状态: `[T]`（**结构定理 + 一条方法论警告**）· 前置: `CF38`
> 若本文件推翻了某结论：**判死「用 `j\le\frac12$` 截断的 `SU(2)$` 数值去推 `SU(2)$ 的物理」**

---

## §1 `[T]$ 单链算符

**`[T]$ `q_\ell=\frac12\mathrm{tr}U_\ell=\chi_{1/2}(U_\ell)$`。**

**`[T]$ `\chi_{1/2}$` 是类函数 ⇒ `\langle j'm'n'|\chi_{1/2}|jmn\rangle` 只在 `(\frac12)\otimes j\ni j'$` 时非零。**

**`[T]$ 在 `j\le\frac12$` 中：`\frac12\otimes0=\frac12$` ✓（`0\leftrightarrow\frac12$` 允许）；`\frac12\otimes\frac12=0\oplus1$` **不含** `\frac12$` ⇒ 对角为零；`\frac12\otimes0$` 不含 `0$` ⇒ `\langle0|\chi|0\rangle=0$`。**

**`[T]$ 显式：**

$$\langle\tfrac12,m,n|\chi_{1/2}|0\rangle=\frac{\delta_{mn}}{\sqrt2},\qquad \langle0|\chi_{1/2}|\tfrac12,m,n\rangle=\frac{\delta_{mn}}{\sqrt2}$$

**`[T]$ 其余全零。**

**`[C]$ 数值核验：`\int\chi_{1/2}dg=9.0\times10^{-17}$`（应为 0）✓；`\int\chi_{1/2}^2dg=1.000000$` ✓。**

---

## §2 `[T]$ 谱

**`[C]$ `q$` 在 5 维链空间的本征值：`-1,\ 0,\ 0,\ 0,\ +1$`。**

**`[T]$ 本征向量：**
- **`+1$`：`(|0\rangle+|\uparrow\rangle)/\sqrt2$`，`|\uparrow\rangle:=\frac{|++\rangle+|--\rangle}{\sqrt2}$`；**
- **`-1$`：`(|0\rangle-|\uparrow\rangle)/\sqrt2$`；**
- **`0$`：`|\downarrow\rangle:=\frac{|++\rangle-|--\rangle}{\sqrt2}$`、`|+-\rangle`、`|-+\rangle`。**

$$\boxed{\ \textbf{⇒ }q_\ell\ \textbf{在 }\mathrm{span}\{|0\rangle,|\uparrow\rangle\}\ \textbf{上}\ \textbf{恰好}=\sigma_x\ }$$

**`[C]$ 核验：`q|0\rangle=|\uparrow\rangle$`、`q|\uparrow\rangle=|0\rangle$`、`q|\downarrow\rangle=q|\pm\mp\rangle=0$` —— 全部 `\mathrm{True}$`。**

---

## §3 ★★★ `[T]$ 方法论警告

**`[T]$ `q_\ell$` 作为**乘性算符**在 `L^2(SU(2))$` 上的谱是**连续的 `[-1,1]$`**。**

**`[T]$ `j\le\frac12$` 截断**只保留了端点 `\pm1$`**。**

**`[T]$ ⇒ 截断把连续谱塌成两点 ⇒ **把 `SU(2)$` 塌成量子比特（`Z_2$` 级）**。**

$$\boxed{\ \textbf{⇒ }j\le\tfrac12\ \textbf{截断的 }SU(2)\ \textbf{不能代表 }SU(2)\ }$$

**`[T]$ 这是 `FORK5` 那条教训（`K_{\rm overlap}$` 是伪值）的**同源**：截断丢掉的正是要害。**

---

## §4 `[T]$ 对 `CF20`–`CF37$` 的影响

**`[T]$ 那些 `Z_q$` 数值已因退化（`CF26$`）而不可用。**

**`[T]$ 而若用 `j\le\frac12$` 的 `SU(2)$`，得到的会是 `Z_2$` 的答案，**不是 `SU(2)$**`。**

**`[T]$ ⇒ **必须保留连续谱**：要么用 `j$` 上界大得多（`j\le J$`，`J\to\infty$`），要么不用截断。**

**`[U]$ `j\le J$` 所需的维数：`\sum_{j=0}^{J}(2j+1)^2\approx\frac43J^3$` 每链；`(2,1,1)$` 有 6 链 ⇒ `(\frac43J^3)^6$`。`J=1$` ⇒ `(2+9+16? )$` —— 爆炸。**

---

## §5 `[T]$ 但它给出一个**正面的**结构

**`[T]$ `M_f$` 与 `K$` 都由 `q_p=\frac12\mathrm{tr}U_p$` 构成。**

**`[T]$ 在 `j\le\frac12$` 中 `q_p$` 也是 `\sigma_x$` 型（同一论证）⇒ 模型是**量子比特**的。**

**`[T]$ 而真正的 `SU(2)$` 需要 `j$` 全谱 ⇒ 必须**不截断**。**

**`[T]$ ⇒ 精确对角化路线在 `SU(2)$` 上**没有**可行的小格点 —— 与 `Z_2$` 的 `(2,2,2)$` 不同。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`\langle\frac12,mn|\chi_{1/2}|0\rangle=\delta_{mn}/\sqrt2$** | **`[T]`** |
**`q_\ell$` 谱 `\pm1,0,0,0$`** | **`[C]`** |
**`q_\ell=\sigma_x$` 在 2 维子空间上** | **`[T]`** |
**截断塌成量子比特** | **`[T]`** |
**⇒ `j\le\frac12$` 的 `SU(2)$` 不能代表 `SU(2)$** | **`[T]`** |
**`SU(2)$` 的精确对角化小格点** | **`[T]` 判死** |
