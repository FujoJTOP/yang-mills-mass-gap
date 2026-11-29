# 构造性场论 · CF368：**★★★ `\chi$ 的**二义性** —— 时间积分 vs 等时空间；`CF357$ 的链**依赖它**

> goal `goal-ccf82ca9` · 新预算第 129 轮 · 2026-11-29
> 状态: **`[T]`**（**二义性的精确定位**）+ **`[U]`**（**哪一个是库内的 `H1$**）· 前置: `CF367`、`CF357`、`CF338`、`CF305`
> **若本文件推翻了某结论：`CF357`/`CF358`/`CF363$ 的链**条件性**被揭示 —— 它们依赖 `\chi_{\rm time}=\chi_{\rm spat}$（未证）**

---

## §0 `[T]$ 复查执行核验（AGENTS.md §1 + 用户指示）**

| 项 | 值 |
|---|---|
**工具状态** | `read`（`offset 548`、`limit 18`）**OK** |
**关键行** | `:551`（`X\in[-0.09,+0.16]$`）、`:558`（`H1$` 逐字）、`:560`（one species two scales）、`:564`（sixth species） |

---

## §1 ★★★ `[T]$ `H1$` 的**逐字**表述**

**`[T]$ `:558`：**

> **"IR face (H1). `\mathrm{Var}_\mu(a_{k\to0})\le1/\lambda$`, `(L,a)$`-uniform. This is G2's open cell."**

**`[T]$ `:560`：**

> **"The shapes coincide because `\mathrm{Var}\ge0$` can only supply a lower edge, while in `G''=E[H]-\mathrm{Var}+W$` the variance subtracts."**

**`[T]$ ⇒ `H1$` 是关于**方差** `\mathrm{Var}_\mu(a_{k\to0})$` 的。**

---

## §2 ★★★ `[T]$ 两个 `\chi$`**

**`[T]$ 定义 1（**时间积分**）：`\chi_{\rm time}:=\int s^{-1}d\nu$`。**

**`[T]$ 而 `C(t)=\int e^{-st}d\nu$` ⇒ `\int_0^\infty C(t)dt=\int s^{-1}d\nu$` ✓ ⇒ `\chi_{\rm time}=\int_0^\infty dt\,C(t)$`。**

**`[T]$ 定义 2（**等时空间**）：`\chi_{\rm spat}:=\sum_x\mathrm{Cov}(q_0,q_x)$`（`CF305`/`CLAUDE.md` §5.0）。**

$$\boxed{\ \textbf{[T] ⇒ }\chi_{\rm time}\ \textbf{时间积分}\ \ne\ \chi_{\rm spat}\ \textbf{等时空间}\quad(\textbf{一般})\ }$$

**`[T]$ `a_{k\to0}=\frac1V\sum_xq_x$`（**空间**零模、**等时**）⇒ `\mathrm{Var}(a_{k\to0})=\frac1V\sum_{x,y}\mathrm{Cov}(q_x,q_y)=\frac1V\chi_{\rm spat}$`。**

---

## §3 ★★★ `[T]$ 库内**等同**了它们（未证）**

**`[T]$ `CF338` (ii) 逐字："For any such `\nu$` with susceptibility `\chi=\mathrm{Var}(a)=\int s^{-1}d\nu$`"。**

**`[T]$ ⇒ 库内**断言** `\mathrm{Var}(a)=\int s^{-1}d\nu$`。**

**`[T]$ ⇒ 对 `a=\int dt\,O(t)$`（**时间积分**）这是对的；对 `a=a_{k\to0}$`（**等时**）这需要证明。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{库内把两个 }\chi\ \textbf{等同是**未证**的}\ }$$

---

## §4 ★★★ `[T]$ 对本线的影响`

**`[T]$ `CF357` 的链 `m_1^2\ge f_1^2/\chi\ge f_1^2$` 用的是**挤压**（`\chi=\chi_{\rm time}$`）**和** **`CF305`**（`\chi_{\rm spat}\le1$`）。**

**`[T]$ ⇒ 只有当 `\chi_{\rm time}\le\chi_{\rm spat}`（或相等）时链才成立。**

$$\boxed{\ \textbf{[T] ⇒ }CF357\ \textbf{的链是**条件性**的：} \chi_{\rm time}\ \le\ \chi_{\rm spat}\ }$$

**`[T]$ ⚠️ 而这个不等式**没有**被证明。**

---

## §5 ★★★ `[T]$ 但仍有一个**真**的结论**

**`[T]$ `CF305` 给 `\chi_{\rm spat}\le1$` ⇒ `\mathrm{Var}(a_{k\to0})\le1/V\le1$`（`CF356`）。**

**`[T]$ ⇒ 若 `H1$` 的 `\mathrm{Var}(a_{k\to0})$` 是**等时**的 ⇒ `H1$` **成立**。**

**`[T]$ ⇒ 所以 `CF305$ **确实**给 `H1$`（在等时读法下）。**

**`[T]$ 但**挤压**的 `\chi$` 是**时间积分** ⇒ `H1$` **不能**直接代入挤压。**

$$\boxed{\ \textbf{[T] ⇒ }H1\ \textbf{成立（等时读法）};\quad \textbf{但它不是挤压所需的 }\chi\ }$$

---

## §6 ★★★ `[T]$ 缺的**桥****

**`[T]$ 需要：`\chi_{\rm time}=\int_0^\infty dt\,C(t)\le\chi_{\rm spat}$`。**

**`[T]$ `C(t)$` 与等时关联的关系：`C(t)=\sum_x\langle q_x(t)q_0(0)\rangle_c$`（空间求和）⇒ `C(0)=\chi_{\rm spat}$`。**

**`[T]$ ⇒ 若 `C(t)\le C(0)$` 对所有 `t$`，则 `\int_0^\infty C(t)dt$` **发散**（除非 `C(t)\le Ce^{-mt}$`）。**

**`[T]$ ⇒ `\chi_{\rm time}=\int_0^\infty C(t)dt$` **需要质量隙才能有限**！**

$$\boxed{\ \textbf{[T] ⇒ }\chi_{\rm time}\ \textbf{有限} \Longleftrightarrow\ m>0\quad(\textbf{循环！})\ }$$

**`[T]$ ⇒ ⇒ `\chi_{\rm time}\le\chi_{\rm spat}$` **正是**要证的东西。**

---

## §7 `[T]$ 本轮的地位**

**`[T]$ ① `H1$` 的逐字（`[T]`）；**
**`[T]$ ② 两个 `\chi$（`[T]`）；**
**`[T]$ ③ 库内等同（`[T]`）；**
**`[T]$ ④ `CF357` 条件性（`[T]`）；**
**`[T]$ ⑤ `\chi_{\rm time}$ 有限 ⟺ `m>0$（`[T]`，循环）。**

**`[T]$ ⇒ 本文件**揭示** `CF357` 的链是**条件性**的，且所需条件**等价于**目标。**

---

## §8 `[T]$ 下一个具体靶**

**`[T]$ ① 库内的 `H1$` 到底用哪个 `\chi$？读 `P3-CYLINDER-RESIDUE` 与 `INVENT-TRANSPORT-INEQ` 的 `\chi$` 定义。**

**`[T]$ ② 若 `H1$` 用 `\chi_{\rm time}$` ⇒ `CF305$ **不**给 `H1$。**

**`[T]$ ③ ⇒ 下一轮读那两处。**

**`[U]$ ①②③ 未做。**

---

## §9 状态**

| 件 | 判 |
|---|---|
`H1$` 的逐字 | **`[T]`** |
两个 `\chi$` 不同 | **`[T]`** |
库内等同 `\chi_{\rm time}=\mathrm{Var}(a)$ | **`[T]` 未证** |
`CF357` 的链 | **`[T]` 条件性** |
| `\chi_{\rm time}$ 有限 ⟺ `m>0$ | **`[T]`（循环）** |
