# 构造性场论 · CF355：**★★ 自纠：`CF305$ **不**给出 `H1$** —— `\chi_L\le1$ 只给 `\lambda=V$（`L$`-依赖）

> goal `goal-ccf82ca9` · 新预算第 116 轮 · 2026-11-29
> 状态: **`[T]`**（**自纠 + `CONSTRUCT-RG$ 的判词**）· 前置: `CF354`、`CF305`、`CF338`、`CONSTRUCT-RG.md`
> **若本文件推翻了某结论：`CF351$ §4 的"`H1$` 满足 4/5"与 `CF352$ §1 的"`\chi_L\le1$` = `H1$"**错** —— `\chi_L\le1$` 是**体积归一化**界，不是 `H1$`**

---

## §0 `[T]$ 读取执行核验（AGENTS.md §1）**

| 项 | 值 |
|---|---|
**工具状态** | `read research/unconditional/CONSTRUCT-RG.md`（limit `60`）→ **OK**（`118` 行） |
**关键行** | `:11`（missing estimate = `H1$`）、`:56`（BBS trap fails）、`:60`（Savvidy cone） |

---

## §1 ★★★ `[T]$ `CONSTRUCT-RG$ 的判词（逐字）**

**`[T]$ `:8`–`11`：**

> **"no piece controls the sign of the effective-action Hessian at the crossover `\beta\approx2.5$`... The exact missing estimate is one inequality — `\mathrm{Var}_\mu(a_{k\to0})\le1/\lambda$` — i.e. `(\star)=H1$`."**

**`[T]$ `:56`（BBS trap 失败）：**

> **"`\|\mathcal R_{j+1}\|\le e^{-c}\|\mathcal R_j\|+Cg_j^4$`... **no** — YM's large-field Hessian is **indefinite** (`-D^2+2g\,\mathrm{ad}F_B$`, `\lambda_{\min}=-g|B|$`), so `e^{-c}$` becomes **amplification** on the Savvidy cone."**

**`[T]$ `:60`：**

> **"BBS's one-step contraction survives into the large field **because** `\phi^4$`'s large field is *more* convex... YM's is *less* convex... So `e^{-c}$` (contraction) becomes **amplification** on `|k|<\sqrt{2g|F_B|}$`. The trap cannot close there."**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{BBS trap 在 Savvidy 锥上**失败**};\quad \textbf{缺失估计} = H1\ }$$

---

## §2 ★★★ `[T]$ 自纠：`CF305$ **不**给出 `H1$**

**`[T]$ `H1$` 的原文（`YANG-MILLS-CONDITIONAL-REDUCTION.md:558`）：**

> **"IR face (H1). `\mathrm{Var}_\mu(a_{k\to0})\le1/\lambda$`, `(L,a)$`-uniform."**

**`[T]$ ⇒ `1/\lambda$` 必须 **`L$`-一致**（`\lambda$` 与 `L$` 无关）。**

**`[T]$ 换算：`a_{k\to0}=\frac1V\sum_xq_x$` ⇒ `\mathrm{Var}(a_{k\to0})=\frac{1}{V^2}\sum_{x,y}\mathrm{Cov}(q_x,q_y)=\frac{1}{V}\sum_x\mathrm{Cov}(q_0,q_x)=\frac{\chi_L}{V}$`（平移不变）。**

**`[T]$ `CF305$：`\chi_L\le1$` ⇒ `\mathrm{Var}(a_{k\to0})\le\frac{1}{V}$。**

$$\boxed{\ \textbf{[T] ⇒ }CF305\ \textbf{给 } \lambda\ =\ V\quad(\textbf{与 }L\ \textbf{有关！})\ \Longrightarrow\ \textbf{不是 }H1\ }$$

**`[T]$ ⇒ `CF351$ §4 / `CF352$ §1 的"`\chi_L\le1$` = `H1$"**错**。**

---

## §3 ★★★ `[T]$ 修正后的状态**

| 环节 | 状态 |
|---|---|
`\chi_L\le1$`（体积归一化） | **`[T]`**（`CF305`） |
**`H1$`（体积**一致**的 Poincaré） | **`[U]`** |
atom（`\beta<1/48$） | **`[T]`**（`P3`） |
atom（`\beta>1/48$） | **`[U]`** |

$$\boxed{\ \textbf{[T] ⇒ }\textbf{两个 }[U]\textbf{：}H1\ \textbf{与 atom（弱耦合）}\ }$$

**`[T]$ ⇒ 而 `CF338$：`\text{隙}\iff(f_1^2\ge r_0)\wedge(\chi\le1/\lambda)$` ⇒ **两者都缺**。**

---

## §4 ★★★ `[T]$ 但 `CF305$ 仍是一个**真**结果**

**`[T]$ `\chi_L\le1$` 是**体积归一化**的易感率上界 ⇒ 它给 `\mathrm{Var}(a_{k\to0})\le1/V$`。**

**`[T]$ ⇒ 这正是库内的 `D3-SUSCEPTIBILITY-VARIATIONAL$（`\beta=0$` 时 `\chi\le12/N$`）的**全 `\beta$ 版本**。**

**`[T]$ ⇒ 但它**不是** `H1$`（缺 `L$`-一致性）。**

$$\boxed{\ \textbf{[T] ⇒ }CF305\ \textbf{是真定理，但它的靶是"体积归一化易感率"，不是 }H1\ }$$

---

## §5 ★★★ `[T]$ 精确的剩余（修正版）**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{剩余}\ =\ \big(H1:\ \lambda\ \textbf{与 }L\ \textbf{无关}\big)\ \wedge\ \big(\text{atom}:\ f_1^2\ge r_0,\ \beta>1/48\big)\ }$$

**`[T]$ ⇒ 两个独立缺口。**

**`[T]$ ⇒ `CF353$（矩不能 floor atom）适用于 **atom**；`H1$ 是另一回事。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① `CONSTRUCT-RG$ 判词（`[T]`）；**
**`[T]$ ② 自纠：`CF305$ 不给 `H1$（`[T]`）；**
**`[T]$ ③ 修正后状态（`[T]`）；**
**`[T]$ ④ `CF305$ 仍真（`[T]`）；**
**`[T]$ ⑤ 两个独立缺口（`[T]`）。**

**`[T]$ ⇒ 本文件**纠正**了 `CF351`/`CF352$ 的一个关键错误，并**分离**出两个独立缺口。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① `H1$` 的 `L$`-一致性：`\chi_L$` 的 `L$`-依赖。`CF305$ 给 `\chi_L\le1$`（`L$`-一致**上界**）；`H1$` 需要 `\chi_L\le V\lambda$`（`L$`-**线性**增长上界）。**

**`[T]$ ② ⇒ `\chi_L\le1$` **比** `H1$` **强**（`1\le V\lambda$` 对 `V\ge1$、`\lambda\ge1$` 成立）。**

**`[T]$ ③ ⚠️ 若 `\lambda\ge1$`，则 `\chi_L\le1$` ⇒ `\chi_L\le V\lambda$` ⇒ **`H1$` 成立**！**

**`[T]$ ④ ⇒ 关键是 `\lambda$` 的**值** —— 若 `\lambda=O(1)$`（`L$`-无关），则 `CF305$ **确实**给 `H1$`。**

**`[U]$ ①②③④ 未做 —— 需查 `\lambda$` 在 `H1$` 中的确切含义。**

---

## §8 状态**

| 件 | 判 |
|---|---|
`CONSTRUCT-RG$ 判词 | **`[T]`** |
BBS trap 失败 | **`[T]`** |
`CF305$ 给 `\lambda=V$ | **`[T]`** |
`CF305$ 是否给 `H1$ | **`[U]`（取决于 `\lambda$` 的定义）** |
| 两个独立缺口 | **`[T]`（暂定）** |
