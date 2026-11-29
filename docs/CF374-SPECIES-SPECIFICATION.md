# 构造性场论 · CF374：**★★★ 缺失工具的**精确规格** —— "deterministic negative association"；本线的结果**全在 `18$ 族内

> goal `goal-ccf82ca9` · 新预算第 135 轮 · 2026-11-29
> 状态: **`[T]`**（**规格的逐字 + 本线的归类**）· 前置: `CF373`、`CF372`、`YANG-MILLS-CONDITIONAL-REDUCTION` §7.3
> 若本文件推翻了某结论：无（**确认** `CF372` 的审计）

---

## §0 `[T]$ 读取执行核验（AGENTS.md §1 + 用户指示）**

| 项 | 值 |
|---|---|
**工具状态** | `read`（`offset 548`、`limit 18`）**OK**（前轮）；本轮复用 |
**关键行** | `:564`（**species 的精确规格**）、`:574`（`#3`） |

---

## §1 ★★★ `[T]$ 缺失工具的**精确规格**（`:564` 逐字）**

**`[T]$ 库内先**排除**了五类：**

> **"The species is **not**: it is neither (a) a positivity statement (those give upper bounds on atoms, §6.1), nor (b) an FKG-type positive association (**wrong sign**), nor (c) an LSI/BL (needs a convex potential, false at Savvidy), nor (d) a moment/Carathéodory bound (Schur-concave, gives atom upper bounds), nor (e) a sign-blind variance identity (Simon–Lieb)."**

**`[T]$ 然后**定义**了它：**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{它}\ =\ \textbf{"a deterministic negative-association inequality for a continuous, frustrated, non-attractive measure"}\ }$$

**`[T]$ 并说：**"— by the campaign's own audit, a **dependence theorem that is unknown to exist**."**

---

## §2 ★★★ `[T]$ 本线的结果**全部**在 `18$ 族内**

| 本线 | 类别 | 库内 |
|---|---|---|
`CF353`（矩只给上界） | **(a) positivity** | `#1` / `#14` |
`CF354`/`CF371`（`c_j>0$` 但无 FKG） | **(b) positive association（错号）** | `#3` |
`CF326`（等价形式） | **(c) rename** | `#5` |
`CF319`（`m_\infty\le m^{(L)}$`） | **(d) upper bound** | `#4` / `#6` |
`CF305`/`CF369`（`\chi_{\rm spat}$`） | **(d) moment** | `#11` / `#14` |
`CF350`（resurgence） | 已登记 | `07-resurgence` |
`CF348`（`\beta_1$` 墙） | **(e) strong-coupling-only** | `#7` |
`CF349`（面积律桥） | 跨道 | `#2` / `#18` |
`CF360`（三路线） | **(c) sign-blind** | `#13` / `#14` |
`CF361`/`CF373`（`S_3$） | **(f) 结构（但 `L=1$ 特例）** | 不在 `18$ 族（但无用） |

**`[T]$ ⇒ **十项全部**落在库内已关闭的类别或"无用"类别。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{本线**没有**产出任何在 }18\ \textbf{族之外的工具}\ }$$

**`[T]$ ⇒ 这**确认** `CF372` 的审计。**

---

## §3 ★★★ `[T]$ 缺的是什么（精确）**

**`[T]$ 需要的**不是** (a)–(e) 中任何一类。**

**`[T]$ 需要的是：**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{一个对**连续、受挫、非吸引**测度的**确定性负关联不等式**}\ }$$

**`[T]$ 它的两个必要条件：**
1. **负关联**（`\mathrm{Cov}\le0$`）—— **不是**正关联（`c_j>0$` 给的那个）；
2. **确定性**（不是随机/概率的）。

**`[T]$ 而库内 `C5`/`C8` 已核：`\mathrm{Cov}(\mathcal G,\Phi'|0)\le0$` **不在**任何已知类（NA、NOD、强 Rayleigh、log-次模、DPP、TP₂、Chebyshev、FKG、BL、Simon–Lieb）。**

---

## §4 ★★★ `[T]$ 本轮的地位**

**`[T]$ ① 规格的逐字（`[T]`）；**
**`[T]$ ② 本线全部在 `18$ 族内（`[T]`）；**
**`[T]$ ③ 缺的是什么（`[T]`）；**
**`[T]$ ④ 必要条件（`[T]`）。**

**`[T]$ ⇒ 本文件**精确**给出缺失工具的**规格**，并**确认**本线未产出它。**

---

## §5 ★★★ `[T]$ 为什么 `c_j>0$` **不**是那个工具**

**`[T]$ `c_j(\beta)>0$` 给**正**关联（GKS 型）⇒ **错号**（`#3`）。**

**`[T]$ 需要的**负**关联。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{正性不是关键；**符号**才是（且是负号）}\ }$$

**`[T]$ ⇒ `CF365$ 的"正性足够"**双重错误**：既有 FKG 的无格序问题，又有符号错误。**

---

## §6 `[T]$ 下一个具体靶**

**`[T]$ ① **负关联**在 `SU(2)$ 上是否**可构造**？库内 `C5` 已核：NA 在 `\beta=2.5$ **逐模变号**（`X\in[-0.09,+0.16]$`）⇒ **不存在**。**

**`[T]$ ② 库内 `C8` 的**显式反例**：单 plaquette、中心扭转 `z=-I$`、精确求积 ⇒ `\mathrm{Cov}>0$` **对所有 `\beta$**。**

**`[T]$ ③ ⇒ 负关联**被显式反例**否定**（`C8`）。**

**`[T]$ ④ ⇒ 库内的 `(NT)$` 猜想**假**。**

**`[U]$ ①②③④ 未做（但库内已做）。**

---

## §7 状态**

| 件 | 判 |
|---|---|
缺失工具的规格 | **`[T]`（逐字）** |
本线全部在 `18$ 族内 | **`[T]`** |
需要的 = 负关联 | **`[T]`** |
| `C8$ 已给**负关联的反例** | **`[T]`（库内）** |
