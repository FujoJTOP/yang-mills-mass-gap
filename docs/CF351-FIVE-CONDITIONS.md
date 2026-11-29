# 构造性场论 · CF351：**缺失工具的五条判据 + 本线的审计** —— `H1$ 满足 4/5，缺的是**符号**

> goal `goal-ccf82ca9` · 新预算第 111 轮 · 2026-11-29
> 状态: **`[T]`**（**五条判据 + one-cell 归约 + 本线审计**）· 前置: `CF350`、`CF338`、`CF305`、`YANG-MILLS-CONDITIONAL-REDUCTION.md` §8
> 若本文件推翻了某结论：无（**给出**缺失工具的精确规格与本线的符合度）

---

## §0 `[T]$ 读取执行核验（AGENTS.md §1）**

| 项 | 值 |
|---|---|
**工具状态** | `read docs/YANG-MILLS-CONDITIONAL-REDUCTION.md`（offset `606`、limit `55`）→ **OK** |
**内容** | `§8`（五条判据）、`§8.1`（六个等价形式 + one-cell）、`§8.2`（机器不存在）、`§8.3`（一物种两尺度） |

---

## §1 ★★★ `[T]$ 五条判据（逐字）**

**`[T]$ `YANG-MILLS-CONDITIONAL-REDUCTION.md:610`–`614`：**

| # | 判据 | 逐字要点 |
|---|---|---|
**1** | **Nonperturbative** | "valid outside every convergent expansion, at `\beta\approx2.5$`, where `g\approx1.5$` and **no small parameter exists**" |
**2** | **Sign-controlling lower bound** | "must produce a *lower* bound `m_{\rm eff}^2(k\to0)\ge\lambda>0$` (equivalently `G''\ge\lambda$`, `f_1^2\ge r_0$`), **not another upper bound**. This is the rarest direction" |
**3** | **Non-circular** | "must not assume the gap, the threshold, or the isolation it is meant to prove" |
**4** | **Non-SUSY and fails the free field** | "must **fail** on the free massless field, where `f_1^2=0$`, `G''=0$`. This is the **acid test**" |
**5** | **Uniform lower bound** | "uniform in `(L,a)$` — volume- and cutoff-uniform — and **survive the continuum limit**" |

---

## §2 ★★★ `[T]$ 六个等价形式，归约到**一个 cell**（`:620`–`627`）**

**`[T]$ 六个等价形式：`H1$`（粗 Poincaré）/ `(CP)$`（单相 + Kato 保持 + 一致隔离）/ atom `f_1^2>0$` / `G''(0)>0$`（`=S-D$`）/ 连续极限的 `\det(1-zT_O)$` 零点 / Savvidy 符号。**

**`[T]$ `:627` 逐字：**

> **"These are not six problems; they are one... The campaign's final convergence further reduces them to **one cell**: the '**typical field × high momentum**' cell of the (field × momentum) plane, requiring `\mathrm{Var}_\mu(\langle v,\nabla S\rangle|0)\le W_{\rm geo}$`. Every other cell is closed: low field by `\Phi''\succeq N/12$` + BL, the high-field cone by WSTC (measure starvation), the AF-UV cone by `g\to0$`. **That cell is a variance-upper-bound species**, the same species as G1's L3, at a different scale."**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{唯一开格} = (\textbf{典型场}\times\textbf{高动量}),\ \textbf{需}\ \mathrm{Var}_\mu(\langle v,\nabla S\rangle|0)\le W_{\rm geo}\ }$$

---

## §3 ★★★ `[T]$ `§8.2$：机器**不存在**`

**`[T]$ `:633` 逐字：**

> **"The last step is to give a volume-uniform lower bound on `m_{0^{++}}$` across `[1/48,2.5]$`... What is needed is a machine that carries the strong-coupling gap across the Savvidy/sign crossover continuously to the physical point — **this machine does not exist.**"**

**`[T]$ `:635`："The strongest contemporary rigorous frontier (CPS/CNS 2025) reaches only `\lambda<1/24$`... nowhere near `\beta\approx2.5$`."**

---

## §4 ★★★ `[T]$ 本线的审计：`H1$`（`CF305`）满足 **4/5**，缺的是**符号**

| # | 判据 | `H1$`（`\chi_L\le1$`） |
|---|---|---|
1 | Nonperturbative | **✓**（求和规则 + Ginibre，无展开） |
2 | **Sign-controlling lower bound** | **✗**（`\chi\le1$` 是 `\chi$` 的**上**界 ⇒ `1/\chi$` 的**下**界 ⇒ 对 `m$` 是**上**界） |
3 | Non-circular | **✓** |
4 | **Fails the free field** | **✓**（自由场 `\chi=\infty$` ⇒ `\chi\le1$` **失败**） |
5 | Uniform `(L,a)$ | **✓**（所有 `L$`、所有 `\beta$`） |

$$\boxed{\ \textbf{[T] ⇒ }CF305\ \textbf{满足 }4/5;\quad \textbf{唯一缺的是 #2（符号）}\ }$$

---

## §5 ★★★ `[T]$ 精确的缺失对象**

**`[T]$ `#2` 要求的**同一个**方差界，但**方向正确**：**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{需要}\ \mathrm{Var}_\mu(\cdot|0)\ \textbf{的**上**界},\ \textbf{而它给出**下**界}\ }$$

**`[T]$ 本线的 `CF305$ 给 `\mathrm{Var}_{\mu_0}(q)\le1$`（**上**界 ⇒ 对 `m$` 是**上**界）。**

**`[T]$ ⇒ 需要的不是新对象，是**方向正确的同一个对象**。**

**`[T]$ 这与库内 `§8.3` 一致："one species, two scales"。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① 五条判据（`[T]`）；**
**`[T]$ ② one-cell 归约（`[T]`）；**
**`[T]$ ③ 机器不存在（`[T]`）；**
**`[T]$ ④ 本线审计 4/5（`[T]`）；**
**`[T]$ ⑤ 精确缺失 = 方向正确的方差界（`[T]`）。**

**`[T]$ ⇒ 本文件**给出**缺失工具的精确规格，并**定位**本线的 `H1$ 在 #2 上失败。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① `H1$` 的**证明机制**（`CF305` 的求和规则 `\int_0^\infty\mathrm{Cov}\,d\beta=1$`）能否**反向**用？**

**`[T]$ ② 即：`\mathrm{Var}_{\mu_0}(q)\le1$` 是 `\int_0^\infty(\ldots)d\beta=1$` 的**推论** ⇒ 若积分有**正**的下界 ⇒ 方差有**正**的下界？**

**`[T]$ ③ 但 `\int\ge0$` 只给 `\mathrm{Var}\ge0$`（平凡）。**

**`[T]$ ④ ⇒ 需要**更强的**求和规则（正质量下界）。**

**`[U]$ ①②③④ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
五条判据 | **`[T]`** |
one-cell 归约 | **`[T]`** |
机器不存在 | **`[T]`** |
`H1$ 满足 4/5 | **`[T]`** |
| 精确缺失 = 方向正确的方差界 | **`[T]`** |
