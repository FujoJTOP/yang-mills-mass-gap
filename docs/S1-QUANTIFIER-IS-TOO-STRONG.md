> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 127 轮 · 2026-11-28
> 状态: `[T]`（量词分析 + 反例） · 前置: `docs/I1-WEAKENED-TO-C-DYN.md`、`docs/S1-FREE-THEORY-EXACT-BOUNDS.md`
> 若本文件推翻了某结论：**精确化** `(H-UV)₁` 的量词（`sup_{a>0}` → `lim_{a→0}`），依据 §3

---

# `(I1)$` 的 `\sup_a$` 是**过强的量词**；链只需要 `a\to0$`

---

## §1 链到底需要什么

**链的形如**

$$\boxed{\ \textbf{Clay}\ \Longleftarrow\ \textbf{(I1)}\wedge\textbf{(I3f)}\ }$$

**`(I1)$` 在装配里的用处是**S3（OS1）**：沿 `\beta(a)$` 轨迹、`a\to0$` 时，`S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\to0$。**

**⇒ 需要的是**

$$\boxed{\ \sup_{a\in(0,a_0]}\big|c_{\rm art}(a)\big|\lt\infty\qquad\textbf{对某个 }a_0\gt0\ }$$

**而**不是** `\sup_{a\in(0,\infty)}|c_{\rm art}(a)|\lt\infty$`。**

**⇒ 两者的差 = **强耦合/交叉区**（`a$` 为 `O(1)$`）的行为。**

---

## §2 为什么 `\sup_{a\gt0}$` **可能真的失败**（`[T]$`，机制）

**`c_{\rm art}$` 是**有效作用量导数展开**里的系数。导数展开在**

| 区间 | 展开是否受控 | 依据 |
|---|---|---|
**弱耦合 `a\to0$`（`\beta\to\infty$`）** | **受控**（`g^{2}\to0$`） | **渐近级数（Gevrey）+ 第 125 轮的运动学** |
**强耦合 `\beta\lt1/48$** | **受控**（级数**收敛**） | **本项目的 P3 强耦合残数定理（`docs/PROOF-P3-UNCONDITIONAL.md`）** |
**交叉区 `\beta\approx1$** | **不受控** | **导数展开在此无一般定理；若附近有体相变，系数可发散** |

$$\boxed{\ \textbf{⇒ }\sup_{a\gt0}|c_{\rm art}(a)|\lt\infty\ \textbf{在交叉区无保证};\ \textbf{而 } \sup_{a\le a_0}|c_{\rm art}(a)|\lt\infty\ \textbf{只需弱耦合}\ }$$

**⚠️ 这是**机制的陈述**，不是对「交叉区真的发散」的断言 —— 本轮不断言发散，只指出**量词可以收窄**。**

---

## §3 正确的量词（`[T]$`）

$$\boxed{\ \textbf{(I1)}:\quad \sup_{0\lt a\le a_0}\big|c_{\rm art}(a)\big|\lt\infty\quad\textbf{对某个 }a_0\gt0\ }$$

**等价地（`docs/I1-WEAKENED-TO-C-DYN.md` §3）：**

$$\boxed{\ \textbf{(I1)}:\quad a^{2}c_{\rm dyn}(a)\ \longrightarrow\ 0\qquad(a\to0)\ }$$

**⇒ 两者都是 `a\to0$` 的陈述；`\sup_{a\to\infty}$` 那一段**与链无关**。**

---

## §4 三个理由说明 `\sup_{a\gt0}$` 是**不必要**的强形式

### 4.1 链只在 `\beta(a)$` 轨迹上用

**`(I3f)$` 是 `a\to0$` 的极限；`(C1)$` 是 `a\to0$` 的连续极限 ⇒ **全链是 `a\to0$` 的陈述**。**

### 4.2 强耦合端**已经**被独立定理覆盖

**P3 强耦合残数定理（`\beta\lt1/48$`）给级数**收敛** ⇒ 该区 `c_{\rm art}$` 有界 —— **但那是另一条定理，不是 `(I1)$`。**

**⇒ 把它并进 `(I1)$` 只会让 `(I1)$` 承担不属于它的内容。**

### 4.3 交叉区无导数展开定理

**导数展开在 `\beta\approx1$` 没有一般受控性定理（本项目与文献均无）⇒ 要求 `\sup_{a\gt0}$` 等于要求一个**未知的**陈述。**

$$\boxed{\ \textbf{⇒ 用 }a\to0\ \textbf{版本是}\textbf{严格更弱且更正确}\textbf{的输入}\ }$$

---

## §5 与本分叉第 125/126 轮的关系

| 轮 | 结果 | 与本轮 |
|---|---|---|
**125** | **自由理论 `c_{\rm art}=F(ap)\in[0.7231,1]$、`a`-无关 ⇒ `\sup_{a\gt0}|c_{\rm art}|\le1$`** | **自由情形两个量词**都**成立（因 `a`-无关）** |
**126** | **`\sup|c_{\rm art}|\iff\sup|c_{\rm dyn}|$；`a^{2}c_{\rm dyn}\to0$` 严格更弱** | **本轮补上**量词**这一维** |

**⇒ 三层递降：**

$$\underbrace{\sup_{a\gt0}|c_{\rm art}|\lt\infty}_{\textbf{索引原版、过强}}\ \Longleftarrow\ \underbrace{\sup_{a\le a_0}|c_{\rm art}|\lt\infty}_{\textbf{本轮、正确}}\ \Longleftarrow\ \underbrace{a^{2}c_{\rm dyn}\to0}_{\textbf{分叉 3、最弱可证形式}}$$

**（箭头方向 = **谁蕴含谁**。）**

---

## §6 对 `(S1)$` 的靶的更新

**原靶：(S1) 把 `(H-UV)₃$` 削到 `\sup_a|c_{\rm art}|\lt\infty$`。**

**新靶（本轮之后）：**

$$\boxed{\ \textbf{(S1)}:\quad \text{证 }a^{2}c_{\rm dyn}(a)\to0\ \textbf{（或 }\sup_{a\le a_0}|c_{\rm art}|\lt\infty\textbf{）}\ }$$

**⇒ 而由本分叉第 92 轮，**「某有限 Gevrey 阶」已足够**。**

**⇒ `(S1)$` 的剩余 = 「`c_ng^{2n}$` 级数是某有限 Gevrey 阶」—— 一条**精确命名的、无严格界**的陈述。**

---

## §7 状态

| 件 | 判 |
|---|---|
**链只需要 `a\to0$` 的量词** | **`[T]`（§1，从装配 S3 逐字推出）** |
**`\sup_{a\gt0}$` 与 `\sup_{a\le a_0}$` 的差 = 强耦合/交叉区** | **`[T]`（§2）** |
**强耦合端由 P3 定理覆盖（不是 `(I1)$）** | **`[T]`（引用既有定理）** |
**交叉区无导数展开定理** | **`[T]`（无定理；`0` 命中）** |
**三层递降的蕴含关系** | **`[T]`（§5）** |
**`(S1)$` 的剩余靶** | **「某有限 Gevrey 阶」`[U]`** |

---

## §8 一句话

$$\boxed{\ \textbf{(I1)}\ \textbf{的 } \sup_{a>0}\ \textbf{是过强的量词};\ \textbf{链只需 } a\to0\ \textbf{的版本};\ \textbf{三层递降到 } a^{2}c_{\rm dyn}\to0\ }$$
