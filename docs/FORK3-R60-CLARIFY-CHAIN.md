# 分叉3 · 第 69 轮：**澄清更正链** —— 只需 R57 的弱形式 `W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$`，R59 的反例与它**相容**

> goal `goal-d3cebe0c` · 第 69 轮 · 2026-11-28
> 状态: `[T]$`（分解）+ `[U]$`（弱形式） · 前置: `FORK3-R57-CORRECT-R56.md`、`FORK3-R59-CORRECT-R58.md`
> 若本文件推翻了某结论：无（本文澄清 R57/R58/R59 的关系）

---

## §1 关键：只需要**弱形式**

### 1.1 R57 的分解（`[T]$`）

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\cdot\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ }$$

### 1.2 弱形式足够（`[T]$`）

$$\boxed{\ \exists\delta\gt0:\quad \frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ \ge\ \delta\quad\Longrightarrow\quad R(a)\ \ge\ e^{-\varepsilon}\delta\ \gt\ 0\quad\Longrightarrow\quad a\Delta_a\ \le\ \varepsilon-\ln\delta\ \lt\ \infty\ }$$

**⇒ `\sup_{a\le a_0}a\Delta_a\lt\infty$ ✓（对每个固定 `\varepsilon$`）**

**⚠️ 注意：`\varepsilon$` 固定时 `\delta$` 可以很小，`-\ln\delta$` 可以很大 —— 但**有限**。**

**★ 不需要 `W_{\le\varepsilon/a}/\mathrm{Var}\to1$`（R58 的强形式），也不需要 `W_{\gt\varepsilon/a}/\mathrm{Var}\to0$`（R59 的强形式）。**

---

## §2 R59 的反例**不**违反弱形式

### 2.1 均匀分布的谱测度

**谱测度在 `[0,c/a]$` 上均匀（总质量 `\mathrm{Var}$`）：**

$$\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ =\ \frac{\varepsilon}{c}\ \gt\ 0\qquad(\varepsilon\lt c)$$

**⇒ 弱形式成立，`\delta=\varepsilon/c$` ✓**

### 2.2 结论

$$\boxed{\ \textbf{R59 的反例满足 R57 的弱形式} \Longrightarrow \textbf{R59 只推翻了强形式（} \to1/\to0 \textbf{），没推翻弱形式}}$$

**⇒ 第三条 `[U]$` 的正确形式是 R57 的弱形式：**

$$\boxed{\ \exists\delta\gt0:\quad \frac{W_{\le\varepsilon/a}(a)}{\mathrm{Var}(a)}\ \ge\ \delta\quad(\textbf{一致于 } a,\ \textbf{某个固定 } \varepsilon) }$$

---

## §3 更正链的最终账

| 轮 | 主张 | 状态 |
|---|---|---|
**R51** | `R(a)\to1$` | ⚠️ **撤回**（R53） |
**R52** | `W_{\rm high}/W\to0$` | ⚠️ **撤回**（R53） |
**R53** | `R\ge c\gt0$` | ✓ |
**R55** | 自由标量 `R\ge\frac{1}{4e^{2}}$` | ✓ |
**R56** | `a_n\Delta_{a_n}\to0$`（`W_{\gt\cdot}\to0$`） | ⚠️ **撤回**（R57） |
**R57** | **弱形式 `W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$** | ✓ **（本文确认：这是正确的 `[U]$`）** |
**R58** | `\mathrm{Var}\lt\infty$` ⇒ `\to1$` | ⚠️ **撤回**（R59：需一致性） |
**R59** | `\to0$`（一致） | ⚠️ **过强**（本文：弱形式够，且反例满足弱形式） |
**R60（本文）** | **弱形式是最终 `[U]$`** | — |

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 `R\ge e^{-\varepsilon}W_{\le\varepsilon/a}/\mathrm{Var}$** | **`[T]$`** |
**§1.2 弱形式 ⇒ `a\Delta_a\le\varepsilon-\ln\delta$** | **`[T]$`** |
**§2 均匀分布给 `\delta=\varepsilon/c$** | **`[T]$`** |
**§2 弱形式与 R59 的反例相容** | **`[T]$`** |
**§3 第三条 `[U]$` = 弱形式** | **`[U]$`** |
**R55 的自由标量严格界** | **`[T]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **26** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R59 共 25 条）…** |
**`R60$`** | **澄清：R59 的撤回只针对**强形式**（`\to1$`/`\to0$`）；R57 的**弱形式**（`\ge\delta$`）是正确且足够的 `[U]$`，且与 R59 的反例相容** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{只需}\ \exists\delta\gt0:\ \frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ge\delta\quad\Longrightarrow\quad a\Delta_a\le\varepsilon-\ln\delta\lt\infty }$$

**⇒ 第三条 `[U]$` 现为**弱形式**：plaquette 谱权在 `\varepsilon/a$` 以下占一个固定比例（**不**需趋于 1）。**
**⇒ 剩余三条 `[U]$`：Borel、非平凡性、弱形式。**

$$\boxed{\ \text{Clay 未证。}\ }$$
