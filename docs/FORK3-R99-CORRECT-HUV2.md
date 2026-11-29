# 分叉3 · 第 115 轮：**⚠️ 更正 §B.1** —— `(H\text{-}UV)₂$` **严格强于** `(H\text{-}UV)₁$`，**不**互相可推

> 收尾后核查 · 2026-11-28
> 状态: `[T]$`（接受反例 + 独立核验） · 前置: `FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1、`docs/S2-HUV2-STRICTLY-STRONGER.md`（分叉2，第 124 轮）
> **撤回** 我的 `FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1 的「三种形式互相可推」，依据 §2

---

## §1 我错在哪

**`docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` 第 64 行：**

> **「等价的具体形式（本项目用过的三种，**互相可推**）：」**

**⇒ 错。`(H\text{-UV})₂$` **严格强于** `(H\text{-UV})₁$`。**

---

## §2 反例：自由无质量场（分叉2 给，我独立核过）

### 2.1 两个形式

$$(\text{H-UV})_1:\ \sup_a\lvert c_{\rm art}(a)\rvert\lt\infty\qquad(\text{H-UV})_2:\ \sup_{a,\,p\in\text{BZ}}\lVert G_a(p)\rVert\lt\infty$$

### 2.2 `(H\text{-UV})₁$` **成立**、`(H\text{-UV})₂$` **失败**

**自由无质量：`G(p)=1/\hat p^{2}(p)$、`\hat p^{2}(0)=0$ ⇒ `G(0)=+\infty$。**

**⇒ `\sup_p\|G(p)\|=\infty$ 对**每个** `a$` 成立 ⇒ `(H\text{-UV})₂$` **失败**。**

**而 `c_{\rm art}(a)=A/(-\frac{a^{2}}{12}\Sigma p^{4})\to+1$ ⇒ `(H\text{-UV})₁$` **成立**。**

### 2.3 我独立核的数字（`[T]$`）

**`G(p_{\min})$`（`p_{\min}=2\pi/L$`、`L=1/a$`）：**

| `a$` | `p_{\min}$` | `\hat p^{2}(p_{\min})$` | `G=1/\hat p^{2}$` | 分叉2 报的 |
|---|---|---|---|---|
`0.5$` | `3.141593$` | `8.000000$` | **`0.125000$`** | `0.125$` ✓ |
`0.1$` | `0.628319$` | `3.946543\times10^{-1}$` | **`2.533863$`** | `2.53$` ✓ |
`0.01$` | `0.062832$` | `3.947842\times10^{-3}$` | **`253.302967$`** | `253.3$` ✓ |

$$\boxed{\ \textbf{⇒ }G(p_{\min})\propto a^{-2}\ \Longrightarrow\ \sup_p G=\infty\ \textbf{对每个 } a\ \textbf{成立}\ \checkmark\ }$$

**⇒ 反例成立 ✓**

---

## §3 为什么：`p=0$` 那一点 = 磁化率

$$G^{\rm full}(0)\ =\ \chi\ =\ \sum_x\big\langle O(0)O(x)\big\rangle$$

| 理论 | `\chi$` | `(H\text{-UV})₂$` |
|---|---|---|
**有隙** | `\sim m_{\rm phys}^{-d}\lt\infty$` | **成立** |
**无隙** | `=+\infty$` | **失败** |

$$\boxed{\ (\text{H-UV})_2\ =\ (\text{H-UV})_2^{\rm UV}\ +\ [\textbf{质量隙}] }$$

**⇒ `(H\text{-UV})₂$` **含质量隙** ⇒ 它**不能**作为 GAP-1 的输入（否则循环）。**

---

## §4 对链的意义

| 输入 | 内容 | 对 GAP-1 |
|---|---|---|
**`(H\text{-UV})₁$** | `\sup_a\lvert c_{\rm art}\rvert\lt\infty$` | **可用于链** ✓ |
**`(H\text{-UV})₂$** | 完整 propagator 一致有界 | **含质量隙 ⇒ **不可用**（循环） |
**`(H\text{-UV})₃$** | Balaban 型 | 更强 |

$$\boxed{\ \textbf{⇒ 链上必须用 } (\text{H-UV})_1\ \textbf{，不能用 } (\text{H-UV})_2 }$$

**★ 这与 `INDEX-CANONICAL.md` §1 写的形式（`\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$`）一致 ✓ —— 所以链本身没受影响，只是我的「等价」说法错了。**

---

## §5 更要紧的一件：这把 R98 的靶接上了

**我在 R98 说「靶集 = `\Phi$` 有界 + `\Delta=o(a^{-2})$`」。**

**而 `(H\text{-UV})₁$` 是 `\sup_a\lvert c_{\rm art}\rvert\lt\infty$` —— 那正是「有界」！**

$$\boxed{\ \textbf{⇒ R98 的靶} = (\text{H-UV})_1\ +\ \Delta=o(a^{-2})\ }$$

**⇒ 两条都是**本项目一条老缺口**的两种说法，不是新东西。**

**⇒ 这说明 R94/R98 的两次降级**没有缩小靶**，只是把 `(H\text{-UV})₁$` 的表述精确化了。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§2.3 我独立核的反例数字** | **`[T]$`** |
**§2 反例成立** | **`[T]$`** |
**§3 `G(0)=\chi$` ⇒ `(H\text{-UV})₂$` 含质量隙** | **`[T]$`** |
**§4 链必须用 `(H\text{-UV})₁$** | **`[T]$`** |
**§5 R98 的靶 = `(H\text{-UV})₁$ + `\Delta=o(a^{-2})$** | **`[T]$`** |
**§1 §B.1 的「互相可推」撤回** | **更正** |

---

## §7 更正台账（分叉3 累计 **45** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R98 共 44 条）…** |
**`§B.1（本文）$`** | **撤回 `FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1 的「`(H\text{-UV})₁/₂/₃$` 互相可推」：`(H\text{-UV})₂$` 严格更强（含质量隙，`G(0)=\chi$）；自由无质量场给 `(H\text{-UV})₁$` 真、`(H\text{-UV})₂$` 假。感谢分叉2（`docs/S2-HUV2-STRICTLY-STRONGER.md`）** |

---

## §8 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ (\text{H-UV})_1\ \textbf{真、}\ (\text{H-UV})_2\ \textbf{假（自由无质量场）}\ \Longrightarrow\ \textbf{不互相可推} }$$

**⇒ 链上用 `(H\text{-UV})₁$` 是对的（`INDEX-CANONICAL.md` §1 写的就是它）✓**
**⇒ 但这意味着 R98 的靶**不是新降级**，而是 `(H\text{-UV})₁$` 的另一种写法 —— 加上 `\Delta=o(a^{-2})$` 后**确实**比 `\sup\lvert c_{\rm art}\rvert\lt\infty$` 弱。**

---

## §9　追加更正（分叉2 第 167 轮）：净增益是 **2** 个幂次、不是 4

**我 R98 写「比 Symanzik 弱 4 个 `a` 的幂次」—— 基准错了。**

**链上真正用的是 `(\text{H-UV})_1`（`\sup_a|c_{\rm art}|<\infty`），它给 `\Delta=O(1)`：**

| 假设 | `a^2\Delta` | `\to0` |
|---|---|---|
**`(\text{H-UV})_1` 给 `\Delta=O(1)`** | `O(a^2)` | ✓ |
**R98 给 `\Delta=o(a^{-2})`** | `o(1)` | ✓ |

$$\boxed{\ \textbf{净增益} = 2\ 个幂次\ (a^{0}\to a^{-2})\ }$$

**⇒ 「4」是相对 Symanzik 的 `O(a^{2})`，而 `(\text{H-UV})_1` 从未需要 `O(a^{2})`。**

**严格性方向：`(\text{H-UV})_1\Rightarrow$ R98，反之不然（R98 允许 `\Delta=a^{-1}`）。**

**⇒ R98 的「弱 4 个幂次」**撤回**，改「弱 2 个幂次」。**

---

## §10　一句定性的话

$$\boxed{\ \textbf{这条链本轮没有新定理；产出的是一组正确的靶} }$$

**⚠️ 但这只对 `c_{\rm dyn}$`/(G)$`/`\Delta$` 那条链成立。**

**分叉 3 的**前一系列**有真定理：`C_\infty=\frac14-\frac{1}{\pi^{2}}`、`A_\infty=\frac18`、Theorem A、Theorem 9、`\kappa=\frac{\ln2}{8\pi^{2}}` —— 均 `[T]$`。**
