> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 124 轮 · 2026-11-28
> 状态: `[T]`（反例 + 结构性分解） · 前置: `docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1
> 若本文件推翻了某结论：**更正** 分叉 3 的「`(H-UV)₁/(H-UV)₂/(H-UV)₃` 互相可推」，依据 §2

---

# (S2) `(H-UV)₂` **严格强于** `(H-UV)₁` —— 它含**质量隙**

> 子问题 (S2) 的原意是「用反射正性 + 谱隙下界去证 `(H-UV)₂`，看能否把 propagator 的界从『需要 Balaban』降到『需要谱隙』」。
> **本轮发现：那个提法**循环**——因为 `(H-UV)₂` 本身**包含**质量隙。**
> **⇒ (S2) 必须改成：证明链上**只需** `(H-UV)₁`、`(H-UV)₂` **不可**用作输入。**

---

## §1 两个形式的原文定义（分叉 3，逐字）

**出处 `docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1：**

$$\textbf{(H-UV)}_1:\quad \sup_{a}\big|c_{\rm art}(a)\big|\lt\infty\qquad(\textbf{`O(4)`-破坏 dim-6 系数})$$

$$\textbf{(H-UV)}_2:\quad \sup_{a,\,p\in{\rm BZ}}\big\lVert G^{\rm full}_a(p)\big\rVert\lt\infty\qquad(\textbf{完整 propagator 在 BZ 上一致有界})$$

**分叉 3 声称三种形式（含 `(H-UV)₃`）**互相可推**。**

---

## §2 ★ 反例：自由无质量场（`[T]`）

**取自由无质量理论（同一格点上、去掉相互作用）：**

$$G(p)=\frac{1}{\widehat p^{\,2}(p)},\qquad \widehat p^{\,2}(p)=\frac{4}{a^{2}}\sum_\mu\sin^{2}\!\Big(\frac{ap_\mu}{2}\Big)$$

### 2.1 `(H-UV)₁` **成立**

$$c_{\rm art}(a)=\frac{A(a,p)}{-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}},\qquad A=\widehat p^{\,2}-p^{2}$$

| `a` | `c_art` |
|---|---|
`10^{-1}` | `0.9999009416` |
`10^{-2}` | `0.9999990094` |
`10^{-3}` | `0.9999999942` |

$$\boxed{\ \textbf{⇒ }c_{\rm art}\to+1\ \Longrightarrow\ (H\text{-UV})_1\ \textbf{成立}\ }$$

### 2.2 `(H-UV)₂` **失败**

$$\widehat p^{\,2}(0)=0\qquad\Longrightarrow\qquad G(0)=+\infty$$

$$\boxed{\ \textbf{⇒ }\sup_{p\in{\rm BZ}}\big\lVert G(p)\big\rVert=+\infty\ \textbf{对每个 }a\ \textbf{都成立}\ \Longrightarrow\ (H\text{-UV})_2\ \textbf{失败}\ }$$

**（数值旁证：`p_{\min}=2\pi/L`、`L=1/a` 时 `G(p_{\min})` 随 `a` 增长：`a=0.5` 的 `0.125`、`a=0.1` 的 `2.53`、`a=0.01` 的 `253.3` —— `\propto 1/p_{\min}^{2}\propto a^{-2}$`。）**

### 2.3 结论

$$\boxed{\ \textbf{(H-UV)}_1\ \textbf{成立而 }(H\text{-UV)}_2\ \textbf{失败}\ \Longrightarrow\ \textbf{两者}\textbf{不}\textbf{等价};\ (H\text{-UV})_2\ \textbf{严格更强}\ }$$

---

## §3 为什么：`p=0$` 那一点就是**磁化率**

$$G^{\rm full}(0)=\chi\ :=\ \sum_x\big\langle O(0)O(x)\big\rangle$$

| 理论 | `\chi$` | `(H-UV)₂$` |
|---|---|---|
**有隙** | `\sim m_{\rm phys}^{-d}\lt\infty$`（与 `a$` 无关）** | **成立** |
**无隙** | `=+\infty$` | **失败** |

$$\boxed{\ \textbf{⇒ }(H\text{-UV})_2\ \textbf{的 }p=0\ \textbf{部分}\textbf{就是质量隙};\qquad (H\text{-UV})_2\ =\ (H\text{-UV})_2^{\rm UV}\ +\ [\textbf{质量隙}]\ }$$

**其中 `(H-UV)_2^{\rm UV}$` 是把 `p=0$`（或 `|p|\lt\delta$`）挖掉后的 UV 部分。**

---

## §4 对链的**影响**（`[T]`）

### 4.1 链上用的是哪个？

**`docs/INDEX-CANONICAL.md` §1 写的是**

$$\textbf{(H-UV)}:\quad \sup_a\big|c_{\rm art}(a)\big|\lt\infty$$

**⇒ 那是 `(H-UV)₁` ✓ ⇒ **链上没有用到 `(H-UV)₂`** ⇒ **链**不循环**。**

### 4.2 ⚠️ 但若有人改用 `(H-UV)₂`

$$\boxed{\ \textbf{⇒ 那就**预先假设了质量隙** ⇒ 证明 `(C2)` 会变成循环论证}\ }$$

**⇒ **必须显式禁止**把 `(H-UV)₂` 当作 `(H-UV)` 的等价形式使用。**

### 4.3 正确的分解

$$\boxed{\ \textbf{(H-UV)}\ \equiv\ (H\text{-UV})_1\ =\ \sup_a|c_{\rm art}(a)|\lt\infty\ }$$

**而 `(H-UV)_2 = (H-UV)_2^{\rm UV} + [\textbf{gap}]$` **不是** `(H-UV)` 的等价形式，是**更强**的陈述。**

---

## §5 子问题 (S2) 的**修正**

| 原提法 | 修正后 |
|---|---|
**「用 RP + 谱隙下界去证 `(H-UV)₂`」** | **❌ 循环（`(H-UV)₂` 已含隙）** |
**新提法** | **「证明链上**只需** `(H-UV)₁`，并给出 `(H-UV)₂^{\rm UV}$` 与 `(H-UV)_1$` 的关系」** |

**更具体地，两个可攻方向：**

1. **`(H-UV)_2^{\rm UV}\Rightarrow(H\text{-UV})_1$`？**（挖掉 `p=0$` 后是否与 `c_art$` 有界等价）
2. **`(H\text{-UV})_1\Rightarrow(H\text{-UV})_2^{\rm UV}$`？**（这是 UV 侧的实质：即使 `c_art$` 有界，propagator 的高动量行为是否一致有界）

**⇒ 方向 2 是真正需要 Balaban 的部分；方向 1 可能只用到 `p̂²` 的运动学。**

---

## §6 状态

| 件 | 判 |
|---|---|
**反例（自由无质量：`(H-UV)₁` 成立、`(H-UV)₂` 失败）** | **`[T]`** |
**`(H-UV)₂ = (H-UV)₂^{UV} + [gap]`** | **`[T]`（结构）** |
**分叉 3 的「三种形式互相可推」** | **更正（`(H-UV)₂` 严格更强）** |
**链上用的是 `(H-UV)₁`** | **`[T]`（`INDEX-CANONICAL` §1）⇒ 链不循环** |
**(S2) 的新提法** | **见 §5；两方向均未做** |

---

## §7 一句话

$$\boxed{\ \textbf{(H-UV)}_2\ \textbf{含质量隙} \Longrightarrow \textbf{它不能当作 }(H\text{-UV})\ \textbf{的等价形式; 链必须只用 }(H\text{-UV})_1\ }$$
