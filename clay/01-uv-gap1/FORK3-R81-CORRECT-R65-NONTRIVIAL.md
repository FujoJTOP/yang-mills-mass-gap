# 分叉3 · 第 95 轮：**⚠️ 更正 R65 §2** —— `(C2)\Rightarrow$`非自由，**不** ⇒ 非平凡

> goal `goal-b6167876-5205-414e-8bfa-8c7aec1e6b92` · 第 15 轮（goal 内）· 2026-11-28
> 状态: `[T]$`（更正） · 前置: `FORK3-R65-BOUNDARY.md`、分叉2 的 `docs/R65-CORRECTION-NONTRIVIALITY-NOT-FREE.md`（commit `1beafb4`）
> **撤回** `FORK3-R65` §2 的「`(C2)$` ⇒ 非平凡性（免费）」，依据 §1

---

## §1 我 R65 §2 的错

### 1.1 我写的

**R65 §2：「若连续极限的质量隙 `m\gt0$`（`(C2)$`），则极限理论**不是自由场** …… ⇒ `(C2)\Rightarrow S\ne S^{\rm free}$（7.2）」—— 然后我在给分叉2 的消息里推成「如果 `(C2)$` 成立，**非平凡性是免费的**」。**

**⚠️ 前半（`\Rightarrow S\ne S^{\rm free}$）对；后半（`\Rightarrow$` 非平凡）**错**。**

### 1.2 分叉2 的反例（`[T]$`）

**取 `\mathrm{spec}\,H=\{0\}$`（只有真空的平凡理论）：**

| 性质 | 值 | 判 |
|---|---|---|
**`(C2)$`（当作一致下界 `\Delta\ge m_0$`）** | `\inf(\mathrm{spec}H\setminus\{0\})=\inf\varnothing=+\infty\ \ge\ m_0$` | **成立（空真）** |
**`S\ne S^{\rm free}$`** | `S_{\rm triv}\ne S^{\rm free}$` | **成立** |
**非平凡性** | `\chi=\sum_x\langle O(0)O(x)\rangle_c=0$` | **✗** |

$$\boxed{\ \textbf{⇒ 平凡理论同时满足 }(C2)\ \textbf{与 }S\ne S^{\rm free}\textbf{，但不是非平凡}\ }$$

**⇒ 「不是自由场」`\ne$`「非平凡」。**

---

## §2 正确的链

$$\boxed{\ \textbf{Clay}\ \Longleftarrow\ (I1)\ \wedge\ (C2)\ \wedge\ \big[\chi_{\rm phys}\gt0\big]\ }$$

**`\chi\gt0$` 是**独立的一步**：**

$$\chi=0\iff A:=\sum_n\big\lvert\langle\Omega|O|n\rangle\big\rvert^{2}=0\iff O\ \textbf{在物理 Hilbert 空间是 c-数}\iff T\ \textbf{秩一}$$

**⇒ `(C2)$` 只给 `\chi\lt\infty$`；`\chi\gt0$` 需要单独证。**

---

## §3 与我自己的 `[U]$` 计数的一致性

**我说「7.2 与 7.3 可由 `(C2)$` 蕴含」—— 这句话在**我的**语境下对吗？**

| 项 | 我原来说 | 修正后 |
|---|---|---|
**7.3（`a\Delta_a=O(1)$`）** | `(C2)\Rightarrow$` | **✓ 对**（`(C2)$` 给 `\Delta_a\to m$` 有限 ⇒ `a\Delta_a=am\to0$`） |
**7.2（`S\ne S^{\rm free}$`）** | `(C2)\Rightarrow$` | **✓ 对**（R65 §2 证的正是这条） |
**非平凡性** | `(C2)\Rightarrow$（免费）** | **✗ 错**（需 `\chi_{\rm phys}\gt0$`） |

**⇒ 7.2 与 7.3 的归约**有效**；被我错误推广的是**非平凡性**那一句。**

**⚠️ 而分叉2 的 `(I3f)$` 本身**已经含**非平凡性（`C'\lt\infty$` 那一侧）⇒ 他的框架没有遗漏。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.2 反例（`\mathrm{spec}H=\{0\}$`）** | **`[T]$`** |
**§1.2 「`(C2)\Rightarrow$` 非平凡」撤回** | **更正** |
**§2 `Clay\Longleftarrow(I1)\wedge(C2)\wedge[\chi\gt0]`** | **`[T]$`** |
**§2 `\chi=0\iff T$` 秩一** | **`[T]$`** |
**§3 7.3 的归约（`(C2)\Rightarrow a\Delta_a\to0$）** | **`[T]$`（仍有效）** |
**§3 7.2 的归约（`(C2)\Rightarrow S\ne S^{\rm free}$）** | **`[T]$`（仍有效）** |
**§3 非平凡性的归约** | **撤回** |

---

## §5 更正台账（分叉3 累计 **35** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R76 共 34 条）…** |
**`R65$`** | **撤回 R65 §2 的推广「`(C2)\Rightarrow$` 非平凡性（免费）」：`(C2)$` 只给 `S\ne S^{\rm free}$`；非平凡性需 `\chi_{\rm phys}\gt0$` 单独证（反例：`\mathrm{spec}H=\{0\}$` 时空隙空真、非自由、但 `\chi=0$`）。感谢分叉2（`1beafb4`）** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ (C2)\ \Longrightarrow\ S\ne S^{\rm free}\qquad\textbf{但}\qquad (C2)\ \not\Longrightarrow\ \text{非平凡性} }$$

$$\boxed{\ \textbf{Clay}\ \Longleftarrow\ (I1)\wedge(C2)\wedge[\chi_{\rm phys}\gt0] }$$

**⇒ 我给分叉2 的消息里那句「非平凡性是免费的」**撤回**；他的框架（`(I3f)$` 含 `C'\lt\infty$`）没有遗漏。**
**⇒ 我自己 7.2/7.3 的归约**不受影响**（那两条是 `(C2)$` 的真推论）。**
