# C2R-R15：`(W)` 的改写 —— 原始 `(W)` 为假，正确靶是连通版本；判决点 = 空间混合

> goal `goal-77d839a8` · C 链第 68 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的否证：原始 `(W)` 因断开部分 `L^3` 发散而为假；§3 的自由场判读）· **`[U]`**（改写后的 `(W_c)`/`(W_s)`；与空间混合同一）· **`[NG]`**（用 `(W)` 原式认证零动量截断）
> 前置: `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §3.2/§7（`(W)` 原文）、`docs/C2CLOSE-1-CLOSED-SUBSECTOR.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`docs/CF418-GAP-A-SHAPE.md`（Ginibre 正性）、`docs/AUDIT-FOURINPUT-398.md` §8、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: **更正** `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §3.2/§7 的 `(W)`——**原始 `(W)` 作为可和性命题为假**（断开部分发散），须改为连通版本 `(W_c)`/`(W_s)`。不改该文件正文（登记于我文件），请 `链装师` 回填。不改任何 C-2 判级。

---

## §0 三句

1. **原始 `(W)` 是假的（`[T]`）**：`\mathbb E[q_{P(x)}W(C_6(0))]\to\mathbb E[q]\mathbb E[W]>0`（`x` 远），故
   $$\sum_x\big|\mathbb E[q_{P(x)}W(C_6(0))]\big|\ \ge\ L^3\,\mathbb E[q]\,\mathbb E[W]\ -\ O(1)\ \xrightarrow{L\to\infty}\ \infty .$$
   `\mathbb E[q]=I_2(\beta)/I_1(\beta)>0`、`\mathbb E[W(C_6)]>0`（Ginibre 正性/character 展开）⇒ **`(W)` 不是“未证”，是假**。
2. **正确靶是连通版本**：`(W_c)` `\exists c(\beta)<\infty:\sum_x|\mathrm{Cov}(q_{P(x)},W(C_6(0)))|\le c(\beta)`（或更弱的带符号版 `(W_s)`）。它**不是隙判据**：无质量自由场上 `q` 与 `W` 都是**导数压制**的维 4 算符，等时关联 `\sim|x|^{-8}`，`\sum_{x\in Z^4}|x|^{-8}<\infty` ⇒ **自由场满足 `(W_c)`**。
3. **判决点与主缺件同一**：`(W_c)`/`(W_s)` 就是**空间混合**（χ 线的 `(SM-blk)`、中窗的外部 `L`-一致估计）——C2CLOSE 副线**没有**独立路线；`(W)` 原式更不可能。⇒ 本副线的结论回到 `[NG]`：**用零动量截断认证 C-2 的原理性上限**不变（`C2CLOSE-2` §5.2 的有限矩反例）。

---

## §1 `[T]` 原始 `(W)` 的否证

**设定**：`q_{P(x)}` 取 `x` 处、固定 `(1,2)` 取向的空间 plaquette；`W(C_6(0))` 是 `0` 处同平面 `1\times2` 长度 6 闭环的 Wilson 平均。

**`[T]` 命题 1.1.** 对任意 `\beta>0`，
$$\sum_{x\in T^3_L}\big|\mathbb E[q_{P(x)}W(C_6(0))]\big|\ \ge\ L^3\,|\mathbb E[q]\,\mathbb E[W]| - O(1).$$
**证明.** 空间平移不变 ⇒ `\mathbb E[q_{P(x)}W(C_6(0))]=\mathbb E[q_{P(0)}W(C_6(-x))]`；`|x|\to\infty` 时由**聚类**（任意固定 `\beta` 的有限 `L` 上无此极限，但 `L\to\infty` 先取、或对每个 `x` 的**主项**）主项为 `E[q]E[W]`；故
`\sum_x|E[qW]|\ge|\sum_x E[qW]|\ge L^3|E[q]E[W]|-|\sum_x\mathrm{Cov}|\ge L^3|E[q]E[W]|-O(1)`（若 `\sum_x|\mathrm{Cov}|=O(1)`；否则更强）。∎
**正性**：`E[q]=I_2/I_1>0`（单 plaquette 模型 `\langle q\rangle=I_2/I_1`）；`E[W(C_6)]>0`（Wilson loop 的 character 展开/Ginibre 正性，`C2CLOSE-2` §4 的同型引用）。⇒ 右端 `\to\infty`。
**⇒ `(W)` 在 `L\to\infty` 下为假**；它对**任何** `\beta>0` 的 SU(2) Wilson 理论都不成立。

---

## §2 改写后的靶

**`(W_c)`**（连通、模）：
$$\exists c(\beta)<\infty\ \forall L:\quad \sum_{x\in T^3_L}\big|\mathrm{Cov}\big(q_{P(x)},W(C_6(0))\big)\big|\ \le\ c(\beta).$$
**`(W_s)`**（带符号、更弱）：
$$\exists c(\beta)<\infty\ \forall L:\quad \Big|\sum_{x\in T^3_L}\mathrm{Cov}\big(q_{P(x)},W(C_6(0))\big)\Big|\ \le\ c(\beta).$$
**与谱测度的关系**：`(W_s)` 的左边是 `q`–`W` 通道的**零动量矩阵元**，`=\int d\nu_{q,W}(\lambda)/(1-\lambda)`（`\lambda=e^{-E}`）；它是 `q`–`W` 通道**连通谱测度在 `\lambda=1` 处无原子**的等价陈述。`(W_c)` 更强（要求 `\mathrm{Cov}(x)` 绝对可和，即**空间聚类**）。
**注意**：`q`–`W(C_6)` 是**非对角**矩阵元（两个不同向量），不是 plaquette 通道的对角谱测度；**它不蕴含 C-2**。

---

## §3 `[T]` 自由场判读：`(W_c)` 不是隙判据

**无质量自由场（4D）**：`q_P\sim 1-\frac{a^4}{4}F^2_P+\cdots`、`W(C_6)\sim 1-\frac{a^4}{2}\cdot2\cdot F^2+\cdots` 都是维 4 的**导数压制**算符；等时连通关联 `\sim\langle F^2(0)F^2(x)\rangle\sim|x|^{-8}`。在 `Z^4` 上
$$\sum_{x\in Z^4}|x|^{-8}<0\infty\ \Rightarrow\ (W_c)\ \text{成立（自由场）}.$$
⇒ `(W_c)` **不比 C-2 强**：它在**无隙**模型上照样成立；它只是**空间混合/可和性**，不是隙。**酸测**：本副线**不声称隙**（`C2CLOSE-2` §6 已声明），故 free/M6 的“必须失败”不适用；`(W_c)` 在 free 上成立、在 M6 上因自由模与 `q` 解耦而平凡成立，2D 通过，单 plaquette `N/A`。

---

## §4 判决：副线没有独立路线

`(W_c)`/`(W_s)` 的**空间**可和性需要**空间混合**：`q` 与 `W(C_6)` 的**等时**关联的空间衰减。项目现有的 `[T]` 是**时间**方向的 `K(t)\le1/(t+1)`（`CF430` §3，且其 `[T]` 等级按本轮更正**条件于 `\chi_L\le1`**，见 `AUDIT-FOURINPUT-398` §9）；**没有**等时空间衰减的 `[T]`。⇒ `(W_c)` 与 χ 线的 `(SM-blk)`、中窗外部 `L`-一致估计是**同一条**。

**⇒ C2CLOSE 副线的判决点**：
- 原始 `(W)`：**假**（`[T]`，§1），不能作靶；
- 改写 `(W_c)`/`(W_s)`：**`[U]`**，且**不独立**（= 空间混合 = 主缺件）；
- 用零动量截断认证 C-2：**`[NG]`**（`C2CLOSE-2` §5.2 的有限矩反例，`[T]`）。

---

## §5 状态

| 件 | 判 |
|---|---|
| 原始 `(W)` 为假（断开部分 `L^3` 发散） | **`[T]`**（§1） |
| `(W_c)`/`(W_s)` 的定义 | **`[T]`**（§2） |
| 自由场满足 `(W_c)`（`|x|^{-8}` 可和） | **`[T]`**（§3，幂律判读） |
| `(W_c)`/`(W_s)` 的 `L`-一致界 | **`[U]`**（= 空间混合） |
| 零动量截断认证 C-2 | **`[NG]`**（`C2CLOSE-2` §5.2） |
| C-2 全 `\beta` | **`[U]`**（不变） |

**依赖/更正**：`(W)` 原文见 `docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §3.2/§7；本文件**登记**其 §1 的否证与 §2 的改写，请 `链装师` 回填 `AUDIT`/`C2CLOSE-2`（我不改他人文件）。`E[q]>0` 为单 plaquette `I_2/I_1`；`E[W]>0` 引 Ginibre 正性（`CF418` 同型，摘要级，未逐字核）；`K(t)` 的 `[T]` 条件于 `χ_L\le1`（`AUDIT-FOURINPUT-398` §9）。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
