# 构造性场论 · CF371：**★★★ `CF365$ **撤回** —— `SU(N)$ **无格序 FKG**；且 `(\star)$ 的精确形式

> goal `goal-ccf82ca9` · 新预算第 132 轮 · 2026-11-29
> 状态: **`[T]`**（**`(\star)$ 的逐字 + 无 FKG**）+ **`[NG]`**（**`CF365$**）· 前置: `CF370`、`CONSTRUCT-RG` §4–§5
> **若本文件推翻了某结论：`CF365$ 的"FKG/GKS 对所有 `\beta$ 成立"**错** —— `SU(N)$ 无格序 FKG**

---

## §0 `[T]$ 读取执行核验（AGENTS.md §1 + 用户指示）**

| 项 | 值 |
|---|---|
**工具状态** | `read research/unconditional/CONSTRUCT-RG.md`（offset `61`、limit `58`）→ **OK**（`118` 行） |
**关键行** | `:78`（typical-field high-momentum cell）、`:86`（`G''$ 恒等式）、`:88`（`(\star)$`）、`:90`（**"no lattice FKG"**）、`:92`（"missing lower bound on a conditioned variance"） |

---

## §1 ★★★ `[T]$ `(\star)$ 的**逐字**形式（`CONSTRUCT-RG:86`–`88`）**

**`[T]$ 恒等式（IBP，周期）：**

$$\boxed{\ G''(0)\ =\ E_\mu[V''|0]\ -\ \mathrm{Var}_\mu(V'|0)\ }$$

**`[T]$ 所需不等式：**

$$\boxed{\ (\star)\quad \mathrm{Var}_\mu(\langle v,\nabla S\rangle|0)\ \le\ E_\mu[H_{vv}|0]+W-\delta\ \iff\ \mathrm{Var}_\mu(a_{k\to0})\le1/\lambda\ \iff\ m_{\rm eff}^2(k\to0)\ge\delta\ =\ H1\ }$$

**`[T]$ ⇒ 这正是 `H1$`，且它是**一个条件方差的下界**（`CONSTRUCT-RG:92`：<i>"a missing lower bound on a conditioned variance"</i>）。**

---

## §2 ★★★ `[T]$ `CF365$ **撤回**：`SU(N)$ 无格序 FKG**

**`[T]$ `CONSTRUCT-RG:90` 逐字：**

> **"`SU(N)` has no lattice FKG."**

**`[T]$ 而 `CF365$ 断言"FKG/GKS 对纯 `SU(2)$ 对所有 `\beta$ 成立"。**

$$\boxed{\ \textbf{[NG] ⇒ }CF365\ \textbf{的中心断言**错**}\ }$$

**`[T]$ 正确的区分：**
- **`c_j(\beta)>0$`** ⇒ **字符展开**的系数正性 ⇒ 给 **GKS 型**（对**表示变量**）；
- **FKG** 需要群变量上的**格序** ⇒ `SU(2)$ 的群流形**无格序** ⇒ **FKG 失败**。

**`[T]$ ⇒ `CF365$ 把两者**混为一谈**。**

---

## §3 ★★★ `[T]$ 这与库内 `#3` **一致**

**`[T]$ `YANG-MILLS-CONDITIONAL-REDUCTION.md:574`（`#3`）："no lattice order on the quotient"、"FKG wrong-signed"。**

**`[T]$ ⇒ 库内**早已**记下：`SU(N)$ 无 FKG。**

**`[T]$ ⇒ `CF365$ **违反**库内 `#3`。**

---

## §4 ★★★ `[T]$ 本线的**真实**状态（第三次修正）**

**`[T]$ 已撤回：`CF357`（挤压链）、`CF366`（组装定理）、`CF365`（FKG）。**

**`[T]$ 仍成立：**
- `CF353`（矩方法只给上界）；
- `CF354`（`c_j>0$` 对所有 `\beta$` —— 但只给**字符级 GKS**，非 FKG）；
- `CF338`（库内归约）；
- `CF319`（`m_\infty\le m^{(L)}$`）；
- `CF326`（`C-2\iff m_\infty=c\Lambda_{\rm lat}$）；
- `CF314`（`a\propto e^{-2.6917\beta}$`）；
- `CF363`/`CF364`（`L=1$` 空 + 数值永久闭合）。

---

## §5 ★★★ `[T]$ 精确的剩余（最终，与库内 `(\star)$` 一致）**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{剩余}\ =\ (\star):\ \mathrm{Var}_\mu(\langle v,\nabla S\rangle|0)\ \le\ E_\mu[H_{vv}|0]+W-\delta\ }$$

**`[T]$ 且库内 `:90` 说"the sharpest universal bound is `G''\gtrsim-0.08$`（**one variance bound short**）"。**

**`[T]$ ⇒ 缺的是**一个方差界**（不是常数优化）。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① `(\star)$ 的逐字（`[T]`）；**
**`[T]$ ② `CF365$ 撤回（`[NG]`）；**
**`[T]$ ③ 与 `#3` 一致（`[T]`）；**
**`[T]$ ④ 真实状态（`[T]`）；**
**`[T]$ ⑤ 剩余 = `(\star)$（`[T]`）。**

**`[T]$ ⇒ 本文件**撤回** `CF365$，并**对齐**本线的剩余与库内的 `(\star)$。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① `(\star)$` 是**一个条件方差的上界**⇒ **仍然**是"方差上界"物种（库内 `#13`/`§8.3`）。**

**`[T]$ ② 而 `CF353$ 说矩方法只给 atom 上界 ⇒ `(\star)$ 与 `f_1^2$ 的 floor 是**同一个**物种。**

**`[T]$ ③ ⇒ 库内的"one species, two scales"**正确**。**

**`[U]$ ①②③ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
`(\star)$ 的逐字 | **`[T]`** |
`SU(N)$ 无 FKG | **`[T]`** |
`CF365$ | **`[NG]` 撤回** |
与 `#3` 一致 | **`[T]`** |
| 剩余 = `(\star)$ | **`[T]`** |
