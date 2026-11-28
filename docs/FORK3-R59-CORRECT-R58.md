# 分叉3 · 第 68 轮：**⚠️ 更正 R58** —— `\mathrm{Var}\lt\infty$` 不够；需**一致性**（谱权集中在 `E\ll1/a$`）

> **⚠️ 状态：部分过强。** 本文对 R58 的撤回**只适用于强形式**（`\to1$`/`\to0$`）；R57 的**弱形式**（`W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$`）并未被推翻——本文的均匀分布反例给 `\delta=\varepsilon/c\gt0$`、**满足弱形式**。见 `FORK3-R60-CLARIFY-CHAIN.md`。


> goal `goal-d3cebe0c` · 第 68 轮 · 2026-11-28
> 状态: `[U]$`（第三条仍开，形式精确化） · 前置: `FORK3-R58-RESTORE-SPECTRAL.md`
> **撤回** `FORK3-R58` 的「`a_n\Delta_{a_n}\to0$`」，依据本文 §1

---

## §1 R58 的漏洞

### 1.1 R58 的论证

**`\mathrm{Var}\le1\lt\infty$` ⇒ 「`W_{\le\Lambda}\uparrow\mathrm{Var}$`（单调递增有界）」⇒ 取 `\Lambda=\varepsilon/a\to\infty$` ⇒ `W_{\le\varepsilon/a}/\mathrm{Var}\to1$`。**

### 1.2 漏洞：**逐 `a$` vs 对 `a$` 一致**

**`W_{\le\Lambda}(a)/\mathrm{Var}(a)\to1$`（`\Lambda\to\infty$`）对**每个固定 `a$`** 成立。**

**⚠️ 但 `\Lambda=\varepsilon/a$` 与 `a$` **耦合**：需要的是**

$$\frac{W_{\gt\varepsilon/a}(a)}{\mathrm{Var}(a)}\ \xrightarrow[a\to0]{}\ 0\qquad(\textbf{对 } a \textbf{ 一致})$$

**★ 这**不**是「有限测度的尾部趋于零」的自动推论。**

### 1.3 反例的要点（自由标量，`\mathrm{Var}=\infty$` 是先前的理由；但即使 `\mathrm{Var}\lt\infty$` 也**可以**失败）

**设某算符的谱测度在 `[0,c/a]$` 上均匀分布（总质量 `\mathrm{Var}$`）。则**

$$\frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\ =\ 1-\frac{\varepsilon}{c}\ \gt\ 0\qquad(\textbf{不趋于 }0)$$

**⇒ 有限 `\mathrm{Var}$` **不充分**；需要谱权**集中**在 `E\ll1/a$`。**

$$\boxed{\ \textbf{⇒ R58 的「}a_n\Delta_{a_n}\to0\textbf{」撤回}}$$

---

## §2 第三条 `[U]$` 的**精确形式**

$$\boxed{\ \frac{W_{\gt\varepsilon/a}(a)}{\mathrm{Var}(\mathcal O)(a)}\ \xrightarrow[a\to0]{}\ 0\qquad(\textbf{某个固定 } \varepsilon\gt0) }$$

**等价地（由 R57 的 `R\ge e^{-\varepsilon}W_{\le\varepsilon/a}/\mathrm{Var}$`）：**

$$\boxed{\ \textbf{plaquette 的谱权集中在 } E\ \ll\ 1/a\ \textbf{ 处（不是均匀铺到截断）} }$$

**★ 物理含义：`\mathcal O=\tfrac12\tr U_p$` 是**软算符**（弱耦合下 `U_p\approx1-\tfrac{a^{4}}{2}F^{2}$`，其涨落由低动量规范场主导）。**

---

## §3 R51–R58 的完整更正链（诚实记录）

| 轮 | 主张 | 状态 |
|---|---|---|
**R51** | `R(a)\to1$` | ⚠️ **错**（R53 撤回） |
**R52** | `W_{\rm high}/W\to0$`（闸点 `a^{-1/2}$`） | ⚠️ **错**（R53 撤回） |
**R53** | 正确要求 `R\ge c\gt0$` | ✓ |
**R55** | 自由标量严格界 `R\ge\frac{1}{4e^{2}}$` | ✓ |
**R56** | `a_n\Delta_{a_n}\to0$`（用 `W_{>\cdot}/\mathrm{Var}\to0$`） | ⚠️ **错**（R57 撤回） |
**R57** | 弱形式 `W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$` | ✓ |
**R58** | 恢复 R56（`\mathrm{Var}\lt\infty$`） | ⚠️ **错**（本文撤回：需一致性） |
**R59（本文）** | **`W_{\gt\varepsilon/a}/\mathrm{Var}\to0$（一致）** | **`[U]$`** |

**⇒ 这条链上我**连续错了三次**（R51/R52、R56、R58）—— 核心教训：**「收敛」必须区分「逐点」与「一致」。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.2 `W_{\le\Lambda}/\mathrm{Var}\to1$ 只逐 `a$` 成立** | **`[T]$`** |
**§1.3 均匀分布的谱测度（`\mathrm{Var}\lt\infty$）使比值不 `\to0$`** | **`[T]$`（反例）** |
**§2 第三条 `[U]$`：`W_{\gt\varepsilon/a}/\mathrm{Var}\to0$（一致）** | **`[U]$`** |
**R55 的自由标量严格界** | **`[T]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **25** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R58 共 24 条）…** |
**`R59$`** | **撤回 R58 的 `a_n\Delta_{a_n}\to0$`：`\mathrm{Var}\lt\infty$` 只给逐 `a$` 的 `W_{\le\Lambda}/\mathrm{Var}\to1$`，不给对 `a$` 一致；需 `W_{\gt\varepsilon/a}/\mathrm{Var}\to0$`（一致），这是谱权集中在 `E\ll1/a$` 的动力学陈述** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{有限 }\mathrm{Var}\ \textbf{不充分};\quad \textbf{需要}\ \frac{W_{\gt\varepsilon/a}}{\mathrm{Var}}\to0\ (\textbf{一致}) }$$

**⇒ 第三条 `[U]$` 的最终形式：**plaquette 谱权集中在 `E\ll1/a$`（软算符）**。**
**⇒ 这是**唯一**剩下的 UV 动力学陈述（另加 Borel 与非平凡性）。**

$$\boxed{\ \text{Clay 未证。}\ }$$
