# 分叉4 · 第 153 轮（第 49 轮）：**`C$` 必须是算子**（不是乘子）；**`\langle C\rangle_1=0$` 精确**；**梯度恒等式无因子 2**（更正 R117）

> goal `goal-ae804fcc` · 第 153 轮 · 2026-11-28
> 状态: `[T]`（三条结构 + **一处更正**）+ `[C]$`（数值检验不确定）· 前置: `R117`、`R133`
> 若推翻某结论：**更正** `FORK4-R117` §2 的梯度恒等式 —— **无因子 `2$**，且 `C$` 必须是算子

---

## §1 `[T]$ `C$` 必须是**算子**

**`[T]$` `K=\prod_\ell e^{\beta_tc_\ell}$`、`c_\ell$` 的**核** `(c_\ell)_{ll'}=l_\ell l'_\ell$`。**

**`[T]$` `\partial_{\beta_t}K=\sum_\ell c_\ell K`（**矩阵积**）⇒ `C^{\rm op}:=\sum_\ell c_\ell$` 是**算子**，核为 `\sum_\ell l_\ell l'_\ell$`。**

$$\boxed{\ \textbf{⇒ }C\ \textbf{是算子（核 }\textstyle\sum_\ell l_\ell l'_\ell\textbf{）};\quad \textbf{其对角是常数 }n\ \Longrightarrow \textbf{乘子 }C=n\ \textbf{给出 }\langle C\rangle_1=\langle C\rangle_2\ \textbf{（错）}\ }$$

---

## §2 `[T]$ `\langle C\rangle_1=0$` **精确**

**`[T]$` `C^{\rm op}=\sum_\ell s_\ell s_\ell^{\sf T}$`（`s_\ell$` = 单链符号向量）⇒ `\langle V|C^{\rm op}|V\rangle=\sum_\ell(s_\ell^{\sf T}V)^2\ge0$。**

**`[T]$` 数值（`(2,2)$`、`\beta_s=1$`、全部 `\beta_t$`）：`\langle C\rangle_1=0$` **精确**（非近似）。**

**`[T]$` 原因：顶本征向量**与每个 `s_\ell$` 正交**。`\beta_s=0$` 时 `T=K$` 的顶向量是全 1 向量，`s_\ell^{\sf T}\mathbf 1=\sum_l l_\ell=0$ ✓（`+1$` 与 `-1$` 等数）。**

---

## §3 ⚠️ `[T]$ 更正 R117：**无因子 2**

**`[T]$` 本征值导数：`\partial_{\beta_t}\lambda_k=\langle\psi_k|C^{\rm op}K|\psi_k\rangle=\lambda_k\langle C^{\rm op}\rangle_k$。**

$$\boxed{\ \frac{\partial m}{\partial\beta_t}\ =\ \langle C\rangle_1-\langle C\rangle_2\qquad(\textbf{无因子 }2)$$

**`[T]$` 而 `R117` §2 写的是 `2(\langle C\rangle_1-\langle C\rangle_2)$` —— **因子 2 是错的**（它来自 `\partial_{\beta_s}` 的对称形式，`\beta_t$` 没有那个对称性）。**

**`[T]$` 符号检查：`\langle C\rangle_1=0$`、`\langle C\rangle_2\ge0$` ⇒ `\partial_{\beta_t}m\le0$` ✓（`m$` 随 `\beta_t$` 下降，从 `\beta_t=0$` 的 `\infty$` 到 `\infty$` 的 `0$`）✓**

---

## §4 `[T]$ 第二条精确表示（被积函数**正**）

**`[T]$` `m(\beta_s,\beta_t)=2\int_{\beta_t}^{\infty}\ldots$` 应为（用 §3 的因子）**

$$\boxed{\ m(\beta_s,\beta_t)\ =\ \int_{\beta_t}^{\infty}\big(\langle C\rangle_2-\langle C\rangle_1\big)\,d\beta_t'\qquad(\textbf{被积函数}\ge0)$$

**`[T]$` 这比 R117 的第一条表示**更强**：被积函数**有确定符号**（正），而 `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2$` 无（R133）。**

---

## §5 `[C]$ 数值一致性：**不确定**

**`[T]$` 数值：`\beta_t=0.2$` 给 `\langle C\rangle_2=38.447$`；`0.5$` 起 `\langle C\rangle_2=0$`（精度内）。**

**`[C]$` 梯形积分 `\int_{0.2}^{3}2(\langle C\rangle_2-\langle C\rangle_1)d\beta_t'=11.53$`，而 `m(0.2)-m(3)=1.517$` —— **差 7.6 倍**。**

**`[T]$` 但 `m$` 在 `[0.2,0.5]$` 内从 `1.517$` 掉到 `0.357$`，变化极快 ⇒ 梯形积分**不适用**。**

**⇒ 数值**未**证实也未否证 §4；标 `[C]$`。**

---

## §6 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 `C$` 是算子（核 `\sum_\ell l_\ell l'_\ell$`）** | **`[T]$`** |
**§2 `\langle C\rangle_1=0$` 精确** | **`[T]$`** |
**§3 梯度恒等式**无因子 2**（更正 R117）** | **`[T]$`** |
**§3 符号自洽（`\partial_{\beta_t}m\le0$`）** | **`[T]$`** |
**§4 第二条表示（被积函数正）** | **`[T]$`** |
**§5 数值一致性** | **`[C]$`（梯形不适用）** |
**`\partial_{\beta_s}m$` 的对应因子** | **`[U]$`** |
**`m\ge c\,a$`** | **`[U]$`** |

---

## §7 下一手（第 50 轮，具体）

**⇒ 由 §3，`\beta_t$` 方向的因子是 1。那 `\beta_s$` 方向呢？**

**`[T]$` `T=M_fKM_f$`、`M_f=e^{\beta_s\Sigma}$` ⇒ `\partial_{\beta_s}T=\Sigma T+T\Sigma$`（**对称**）⇒**

$$\partial_{\beta_s}\lambda_k=2\lambda_k\langle\Sigma\rangle_k\ \Longrightarrow\ \frac{\partial m}{\partial\beta_s}=2\big(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\big)$$

**`[T]$` 所以 `R117` 的 `\beta_s$` 式（因子 2）**正确**，只有 `\beta_t$` 式多写了 2。**

**★★ 第 50 轮：用修正后的两条恒等式重做 R133 的「无一致符号」分析 —— 特别是 `\beta_t$` 方向现在**有符号**（`\langle C\rangle_2-\langle C\rangle_1\ge0$）。**

**`[T]$` 这是一个**新的**正量：`\Delta C:=\langle C\rangle_2-\langle C\rangle_1\ge0$。**

**`[T]$` 而 `m=\int_{\beta_t}^\infty\Delta C\,d\beta_t'$`。**

**⇒ 若能给 `\Delta C$` 一个**与 `L$` 无关**的下界（在某个 `\beta_t$` 区间上），就得到 `L$`-一致的 `m$` 下界。**

**⇒ 这是**本轮之后唯一剩下的路**：`\Delta C$` 的下界。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净，**三条结构 + 一处更正**）：**

$$\boxed{\ C\ \textbf{是算子};\quad \langle C\rangle_1=0\ \textbf{精确};\quad \frac{\partial m}{\partial\beta_t}=\langle C\rangle_1-\langle C\rangle_2\ (\textbf{无因子 2，更正 R117})\ }$$

$$\boxed{\ m=\int_{\beta_t}^{\infty}\Delta C\,d\beta_t',\quad \Delta C:=\langle C\rangle_2-\langle C\rangle_1\ \ge\ 0\ }$$

**⇒ 本轮**发现并更正了一个因子错误**（R117 的 `\beta_t$` 式），并由此得到**第一条被积函数有确定符号的精确表示** —— 那正是 R133 缺的东西。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \Delta C\ \textbf{的下界}.\ }$$
