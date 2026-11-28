# 分叉4 · 第 33 轮：**L4 的 `\rho$`-语言精化** —— `\rho(T_a)\to0$` **$\Longleftrightarrow$ 平凡**；且 `\rho^k$` 因子化界**是 sharp 的**

> 分叉4（goal `goal-433d8102`）。分叉2 第 80 轮撤回了「`\limsup$` 可省」的猜测，并给出 `m\to\infty\Rightarrow\lambda_2/\lambda_1\to0\Rightarrow T$` 秩一 ⇒ 平凡。
> **本轮把这条写成 `[T]$` 定理，并给出 `\rho^k $` 界的 sharpness。**

---

## §1 定理 31（`[T]$）：`\rho(T_a)\to0\iff$ 平凡`

### 1.1 陈述

**设 `T$` 自伴、`0\le T\le1$`、`T\Omega=\Omega$`、`\rho(T)=\|(1-P_\Omega)T(1-P_\Omega)\|$`。则**

$$\boxed{\ \rho(T)=0\ \Longleftrightarrow\ T=|\Omega\rangle\langle\Omega|\ \Longleftrightarrow\ \textbf{全部连通关联恒为 }0\ \Longleftrightarrow\ \textbf{理论平凡}\ }$$

### 1.2 证明

**① `\rho(T)=0$` ⇒ 在 `\Omega^\perp$` 上 `T=0$` ⇒ `T=P_\Omega$` ✓**
**② `T=P_\Omega$` ⇒ 对任意有界 `A,B$`：`\langle AT^kB\rangle_c=\langle\Omega|A|\Omega\rangle\langle\Omega|B|\Omega\rangle-\langle A\rangle\langle B\rangle=0$` ✓（全因子化）**
**③ 全因子化 ⇒ OS 重构给的理论只有真空（`{\rm spec}H=\{0\}$`）⇒ 平凡 ✓**
**④ 反之显然。** `\blacksquare$`

### 1.3 与 R6 三分法的合并（**L4 的最终形式**，`[T]$`）

$$\boxed{\ \begin{cases}
1-\rho(T_a)=o(a) & \textbf{无质量隙}\quad(\rho\to1)\\[4pt]
1-\rho(T_a)=C\,a+o(a),\ C\in(0,\infty) & \textbf{Clay}\\[4pt]
\rho(T_a)\to0 & \textbf{平凡}\quad(T_a\to|\Omega\rangle\langle\Omega|)
\end{cases}\ }$$

**⇒ 这就是 R6 的三分法，只是**平凡支**现在有了等价的算子刻画：`\rho\to0$`。**

**⇒ 也解释了为什么 `\limsup\lt\infty$` 不可省（R31）：`C=\infty$` 正是 `\rho\to0$` 那支。**

---

## §2 定理 32（`[T]$）：`\rho^k$` 因子化界是 **sharp** 的

### 2.1 上界

$$\big|\langle A\,T^kB\rangle_c\big|\ \le\ \|A\|\,\|B\|\,\rho(T)^k$$

**（`T^k=\sum w_i^k|v_i\rangle\langle v_i|$`；扣真空项后用 Cauchy–Schwarz。）**

### 2.2 **sharpness**（解析）

**取 `A=B=|\Omega\rangle\langle v_2|+|v_2\rangle\langle\Omega|$`（`v_2$` = `\rho$`-本征向量，Hermitian、`\|A\|=1$`）：**

**`\langle\Omega|A|\Omega\rangle=\langle\Omega|v_2\rangle=0$`；`B|\Omega\rangle=|v_2\rangle$`；`T^k|v_2\rangle=\rho^k|v_2\rangle$`；`A|v_2\rangle=|\Omega\rangle$`。**

$$\Longrightarrow\quad \langle\Omega|A\,T^kB|\Omega\rangle\ =\ \rho^k\qquad(\textbf{精确相等})$$

$$\boxed{\ \textbf{⇒ 上界被**饱和**}:\ \sup_{A,B}\frac{|\langle AT^kB\rangle_c|}{\|A\|\|B\|}\ =\ \rho(T)^k\ }$$

### 2.3 数值（`[T]$`，`research/fork4/_rho_trivial.py`，`n=60$`、`k=8$`）

| `\rho$` | `\rho^8$` | `|\langle AT^8B\rangle_c|$` | 比值 |
|---|---|---|---|
`0.9$` | `4.304672\times10^{-1}$` | `4.304672\times10^{-1}$` | **`1.0000$**` |
`0.5$` | `3.906250\times10^{-3}$` | `3.906250\times10^{-3}$` | **`1.0000$**` |
`0.1$` | `1.000000\times10^{-8}$` | `1.000000\times10^{-8}$` | **`1.0000$**` |
`0.01$` | `1.000000\times10^{-16}$` | `1.002286\times10^{-16}$` | **`1.0023$**` |
`10^{-3}$` | `10^{-24}$` | `4.46\times10^{-19}$` | **精度受限** |
`10^{-6}$` | `10^{-48}$` | `2.59\times10^{-18}$` | **精度受限** |

**⚠️ 诚实说明**：`\rho\le10^{-3}$` 时 `\rho^8\le10^{-24}$` **低于双精度可分辨范围**（相对 `T$` 矩阵元的 `O(1)$` 尺度），故那里的偏离是**舍入**而非物理。**`\rho\in[0.01,0.9]$` 区间内比值 `1.0000$`–`1.0023$` ⇒ sharp ✓**；**解析证明（§2.2）覆盖全部 `\rho$`。**

---

## §3 平凡极限的数值（`[T]$`）

| `\rho$` | `\|T-|\Omega\rangle\langle\Omega|\|_F$` | 数值秩 |
|---|---|---|
`10^{-3}$` | `4.514767\times10^{-3}$` | `60$` |
`10^{-6}$` | `4.062260\times10^{-6}$` | `60$` |
`10^{-9}$` | `4.451439\times10^{-9}$` | `55$` |
`10^{-12}$` | `4.562359\times10^{-12}$` | **`1$`** |

**⇒ `\|T-P_\Omega\|_F\approx\rho$` ⇒ `\rho\to0$` 时 `T\to P_\Omega$` ✓（秩也塌到 1）**

---

## §4 本轮**抓到的两个脚本 bug**（诚实记录，`AGENTS.md §1`）

1. **`np.concatenate([[rho],[rng.uniform(...)],[1.0]])`$` —— 中间的 `[...]$` 把 1-D 数组包成 2-D，报 `ValueError`。** 改为逐个赋值。
2. **第一版用 `tr(AT^kB)$` 而非**真空期望** `\langle\Omega|AT^kB|\Omega\rangle$` —— 前者含 `i=1$` 项 `w_1^k\langle\Omega|BA|\Omega\rangle=1$`，把 `\rho^k$` 淹掉，得出「比值 `10^{27}$`」的假结果。**
   **⇒ 修正后比值 `1.0000$`（§2.3）。**

**⇒ 教训（第 4 条）：**在算子模型里测关联函数，必须用**真空期望**，不能用迹。**迹会混入真空-真空项。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 定理 31（`\rho=0\iff$ 平凡）** | **`[T]$`** |
**§1.3 L4 最终形式（三分法 + 平凡支的算子刻画）** | **`[T]$`** |
**§2.1 因子化上界** | **`[T]$`** |
**§2.2 sharpness（解析：`\rho^k$` 精确饱和）** | **`[T]$`** |
**§2.3 数值（`\rho\ge0.01$` 比值 `1.0000$`–`1.0023$`）** | **`[T]$`** |
**§2.3 `\rho\le10^{-3}$` 精度受限** | **诚实标注** |
**§3 `\|T-P_\Omega\|_F\approx\rho$（秩塌到 1）** | **`[T]$`** |
**(I1)、(I3f)** | **`[U]$`** |

---

## §6 下一手

**由 §1，L4 的平凡支现在有算子刻画（`\rho\to0$`）。**

**⇒ 这把 R1–R7 的「三分法」闭环：三支分别对应 `\rho\to1$`、`\rho=1-Ca$`、`\rho\to0$`，且第三支的「平凡」不再只是「`m_{\rm phys}\to\infty$`」的描述，而是 `T$` 的**秩塌缩**。**

**⇒ 下一轮：把 L4 的最终形式同步进 `FORK4-R14`（L4 条目）。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \rho(T_a)\to0\ \Longleftrightarrow\ T_a\to|\Omega\rangle\langle\Omega|\ \Longleftrightarrow\ \textbf{全因子化}\ \Longleftrightarrow\ \textbf{平凡}\ }$$

$$\boxed{\ \sup_{A,B}\frac{|\langle AT^kB\rangle_c|}{\|A\|\|B\|}=\rho(T)^k\qquad(\textbf{界是 sharp 的，解析精确})}$$

**⇒ 本轮把「平凡支」从「`m_{\rm phys}\to\infty$`」的描述升级为 `T$` 的**秩塌缩**（`\rho\to0$`），并证明 `\rho^k$` 因子化界**饱和**。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
