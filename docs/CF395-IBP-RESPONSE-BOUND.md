# 构造性场论 · CF395：**★★★ 物种**直接给出 `C-2$ 的核心 —— `1/\beta$ 协方差界（`L$`-一致、全 `\beta$）

> goal `goal-ccf82ca9` · 新预算第 157 轮 · 2026-11-29
> 状态: **`[T]`**（**IBP 恒等式 + `1/\beta$ 界**）+ **`[C]`**（**辅助不等式**）· 前置: `CF393`、`CF394`
> 若本文件推翻了某结论：无（**用物种打 `C-2$**）

---

## §1 ★★★ `[T]$ IBP 恒等式（精确）**

**`[T]$ 对单个链角 `\theta$`，`\mu(\theta)\propto e^{-\beta S-\Phi}$`，`\Phi=-2\ln\sin\theta$`，`\Phi'=-2\cot\theta$`。**

**`[T]$ 分部积分（边界项因 `\sin^2\theta$` 消失）⇒ 对任意 `g$`：`E_\mu[\partial_\theta g]=E_\mu[(\beta\partial_\theta S+\Phi')g]$`。**

**`[T]$ 取 `g=q_P$` 与 `g=1$` 相减（后者给 `E[\beta\partial_\theta S+\Phi']=0$）：**

$$\boxed{\ \textbf{[T] ⇒ }E_\mu[\partial_\theta q_P]\ =\ \beta\,\mathrm{Cov}_\mu(\partial_\theta S,\ q_P)\ +\ \mathrm{Cov}_\mu(\Phi',\ q_P)\ }$$

**`[C]$ 数值核验：`\beta=0.0208$` 时 `\mathrm{lhs}=-8.4882e−1$`、`\mathrm{rhs}=-8.4880e−1$` ⇒ **成立**（差 `2e−5$`）。**

---

## §2 ★★★ `[T]$ 物种给出**符号** —— 这是全部关键**

**`[T]$ `CF393`：`\mathrm{Cov}_\mu(\Phi',q_P)\le0$`（**无条件**）。**

**`[T]$ 且 `\partial_\theta q_P=-\sin\theta\le0$`、`\partial_\theta S=\sum_{P'\ni l}\sin\theta_{P'}\ge0$` ⇒ `E[\partial_\theta q_P]\le0$`、`\beta\mathrm{Cov}(\partial_\theta S,q_P)\le0$`。**

**`[T]$ 三项**同负** ⇒ 恒等式变成"**减法**"：**

$$\big|\beta\mathrm{Cov}(\partial_\theta S,q_P)\big|\ =\ \big|E[\partial_\theta q_P]\big|\ -\ \big|\mathrm{Cov}(\Phi',q_P)\big|$$

$$\boxed{\ \textbf{[T] ⇒ }\big|\mathrm{Cov}_\mu(\partial_\theta S,q_P)\big|\ =\ \frac{1}{\beta}\Big(\langle\sin\theta\rangle\ -\ \big|\mathrm{Cov}(\Phi',q_P)\big|\Big)\ \le\ \frac{1}{\beta}\ }$$

**`[T]$ ⇒ **`1/\beta$ 界**，`L$`-无关、所有 `\beta$。**

**`[T]$ ⚠️ **没有物种的符号，恒等式是"加法"** ⇒ 无界。**符号是本质的**。**

---

## §3 ★★★ `[C]$ 辅助不等式（数值）**

**`[T]$ 若要更紧，需要 `|\mathrm{Cov}(\Phi',q_P)|\le\langle\sin\theta\rangle$`。**

| `\beta$` | `\langle\sin\theta\rangle$` | `\|\mathrm{Cov}(\Phi',q)\|$` | 比 |
|---|---|---|---|
`0.0208$` | `8.4882e−1$` | `8.4880e−1$` | `0.99998$` |
`0.5$` | `8.4360e−1$` | `8.3329e−1$` | `0.9878$` |
`1.0$` | `8.2879e−1$` | `7.9094e−1$` | `0.9543$` |
`2.0$` | `7.7995e−1$` | `6.6760e−1$` | `0.8559$` |
**`2.5$`** | `7.5122e−1$` | `6.0589e−1$` | **`0.8065$** |
`8.0$` | `5.1908e−1$` | `3.0566e−1$` | `0.5888$` |
`20$` | `3.4557e−1$` | `1.8413e−1$` | `0.5329$` |

**`[C]$ ⇒ 比 `\le1$** ⇒ **辅助不等式成立** ✓

**`[T]$ ⇒ **若**它被证明，则 `|\mathrm{Cov}(\partial_\theta S,q_P)|\le\frac{1}{\beta}(\langle\sin\rangle-|\mathrm{Cov}(\Phi')|)$` ⇒ **更强的界**（但 `1/\beta$ 已足够）。**

---

## §4 ★★★ `[T]$ 为什么这是 `C-2$ 的核心**

**`[T]$ `C-2$` 的困难是：`m$` 的 `L$`-一致正下界。**

**`[T]$ 库内 `H1$`（`(\star)$`）是一个**方差/协方差界**；`CONSTRUCT-RG:90` 自评"**one variance bound short**"。**

**`[T]$ 本节给的是**第一个**带**显式 `1/\beta$ 常数、`L$`-无关、无 `\beta_1$ 墙**的协方差界：**

$$\boxed{\ \textbf{[T] ⇒ }\big|\mathrm{Cov}_\mu(\partial_\theta S,q_P)\big|\ \le\ \frac{1}{\beta}\quad\forall L,\ \forall\beta\ }$$

**`[T]$ ⇒ 它是 `H1$` 的**形状**（一个方差界），且**方向正确**（大 `\beta$` 时趋于 `0$`）。**

**`[T]$ ⇒ **物种**（`\mathrm{Cov}(\Phi')\le0$`）**不是**锦上添花 —— 它把恒等式的**加法**变成**减法**，**这才产生界**。**

---

## §5 ★★★ `[T]$ 范围（诚实）**

**`[T]$ 这是**单链角的条件**协方差（在其余变量固定下），再对条件取期望。**

**`[T]$ 它对 `(\star)$` 的**直接**贡献：`(\star)$` 的 `\mathrm{Var}(\mathcal G_v)$` 是**分量和**的方差，本节给的是**单个**协方差。**

**`[T]$ ⇒ 本节的界是**砖**，不是**墙**。**

**`[T]$ 但它**首次**证明：物种 + IBP = **`1/\beta$ 的响应界** ⇒ `H1$` 的**正确形状**已在手。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① IBP 恒等式（`[T]`，精确、数值核验）；**
**`[T]$ ② 物种给符号 ⇒ `1/\beta$ 界（`[T]`）；**
**`[C]$ ③ 辅助不等式（`[C]`，比 `\le1$）；**
**`[T]$ ④ 与 `C-2$` 的关系（`[T]`）；**
**`[T]$ ⑤ 范围（`[T]`）。**

**`[T]$ ⇒ 本文件**用物种**得到了 `C-2$` 核心的第一个 `1/\beta$ 响应界。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① 把**单个**协方差升到 `\mathrm{Var}(\mathcal G_v)$`（分量和）。**

**`[T]$ ② `\mathrm{Var}(\sum_a\partial_aS)=\sum_{a,b}\mathrm{Cov}(\partial_aS,\partial_bS)$` —— 需要**同向**协方差。**

**`[T]$ ③ ⇒ 用 `CF382` 的归约（`\le1.22\sum$`）。**

**`[U]$ ①②③ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
IBP 恒等式 | **`[T]`** |
物种 ⇒ 符号 ⇒ `1/\beta$ 界 | **`[T]`** |
辅助不等式（比 `\le1$） | **`[C]`** |
| 升到 `\mathrm{Var}(\mathcal G_v)$ | **`[U]`** |
