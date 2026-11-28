# 分叉3 · 第 77 轮：**★ 边界厘清** —— 7.2 与 7.3 由 `(C2)$ 蕴含；真正的 UV `[U]$` 只有 7.1

> **⚠️ 状态：部分撤回。** 本文 §2 证的是 `(C2)\Rightarrow S\ne S^{\rm free}$（**非自由**），但不能推到**非平凡**——反例 `\mathrm{spec}H=\{0\}$`：空间隙空真成立、非自由、但 `\chi=0$`。非平凡需 `\chi_{\rm phys}\gt0$` 单独证。见 `FORK3-R81-CORRECT-R65-NONTRIVIAL.md`。


> goal `goal-d3cebe0c` · 第 77 轮 · 2026-11-28
> 状态: `[T]$`（蕴含关系） · 前置: `FORK3-R64-VARIATIONAL-BOUND.md`
> 若本文件推翻了某结论：无（本文厘清 `[U]$` 的归属）

---

## §1 `(C2)$ 蕴含 7.3（`[T]$`）

**`(C2)$（分叉 2/4）：`\Delta_a\to m\gt0$`。**

$$\boxed{\ a\Delta_a\ =\ a\,(m+o(1))\ =\ am+o(a)\ \xrightarrow[a\to0]{}\ 0 }$$

**⇒ `a\Delta_a=O(1)$ ✓（7.3 成立，且**远强于** 7.3）。**

**★ 注意：7.3 只要 `O(1)$`；`(C2)$ 给 `\to0$`。**

---

## §2 `(C2)$ 蕴含 7.2（`[T]$`，给 `(C2)$ 的语义）

**若连续极限的质量隙 `m\gt0$`（`(C2)$），则极限理论**不是自由场**。**

**理由：自由（Gaussian）理论的谱是 `[0,\infty)$` 连续的、无隙；`m\gt0$ 与自由性矛盾。**

$$\boxed{\ (C2)\ \Longrightarrow\ S\ne S^{\rm free}\qquad(\textbf{7.2}) }$$

**⚠️ 这里用到「自由标量/自由规范场的谱无隙」这一标准事实（`[T]$`，自由场显式解）。**

---

## §3 结论：真正的 UV `[U]$` 只有 **7.1**

$$\boxed{\ \underbrace{(C1)_{\rm UV}}_{\text{我}} = \underbrace{\text{紧性}}_{[T]}+\underbrace{(H\text{-rot})_{\rm pert}}_{[T]}+\underbrace{[(H\text{-rot})_{\rm non\text{-}pert}]}_{[U]\ \textbf{7.1}}+\underbrace{[a\Delta_a=O(1)]}_{[(C2)\Rightarrow]\ \textbf{7.3}}+\underbrace{[S\ne S^{\rm free}]}_{[(C2)\Rightarrow]\ \textbf{7.2}} }$$

**⇒ 分叉3 的**独有** `[U]$` 只有 **7.1**：**

$$\boxed{\ \textbf{7.1}:\quad a^{2}c_{\rm dyn}(a)\ \xrightarrow[a\to0]{}\ 0\quad\Big(\Longleftrightarrow\ c_{\rm dyn}(a)=O(a^{-2+\varepsilon})\Big) }$$

**⇒ 7.2 与 7.3 属**IR**（`(C2)$、分叉 2/4）—— 与 goal 要求的「与 GAP-2 的 IR 输入相接」一致。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `(C2)$ ⇒ 7.3（`a\Delta_a\to0$）** | **`[T]$`** |
**§2 `(C2)$ ⇒ 7.2（`S\ne S^{\rm free}$）** | **`[T]$`（用自由场无隙）** |
**§3 分叉3 的独有 `[U]$` 只有 7.1** | **`[T]$`** |
**7.1（`a^{2}c_{\rm dyn}\to0$）** | **`[U]$`** |
**`(H-rot)$ 的微扰部分** | **`[T]$`（R19 定理 19：任何 `\kappa$` 下成立）** |

---

## §5 更正台账（分叉3 累计 **27** 条，本轮无新增）

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ (C2)\ \Longrightarrow\ a\Delta_a\to0\ \textbf{（} \Rightarrow 7.3\textbf{）};\qquad (C2)\ \Longrightarrow\ S\ne S^{\rm free}\ \textbf{（} \Rightarrow 7.2\textbf{）} }$$

$$\boxed{\ \textbf{分叉3 的独有 }[U]\ \textbf{只有 7.1：}\ a^{2}c_{\rm dyn}\to0 }$$

**⇒ GAP-1 的 UV 缺口现在**精确地**是**一条**：`c_{\rm dyn}$` 的非微扰控制（渐近级数最优截断/Borel）。**
**⇒ 7.2/7.3 已归入 `(C2)$（分叉 2/4）。**

$$\boxed{\ \text{Clay 未证。} }$$
