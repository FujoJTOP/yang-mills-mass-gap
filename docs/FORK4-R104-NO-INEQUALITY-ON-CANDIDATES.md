# 分叉4 · 第 104 轮：**第 47 条线 —— 四个候选量上都没有 `m\ge F(Q)$`**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 104 轮 · 2026-11-28
> 状态: `[T]`（过滤器逐关 + 无已知不等式）+ `[NG]$`（第 47 条线） · 前置: `FORK4-R103` §6、`R65`（求和规则）、`R56`（反常）
> 若推翻某结论：无（新增）

---

## §1 `[T]$ 先过过滤器（R91 的 F1–F6）

**候选形态：`m\ge F(Q)$`，`Q\in\{\sigma,\ \chi_t,\ \langle P\rangle,\ \lambda_{\min}\}$`，`F$` 不含 `m$`。**

| 关 | 判定 | 理由 |
|---|---|---|
**F1$** | **通过** | 不是「选对象读衰减」；是**强度量之间的不等式** |
**F2$** | **通过** | `\chi_t$`、`\langle P\rangle$` 都是非微扰量 |
**F3$** | **通过** | 四者都是强度量 |
**F4$** | **通过** | 不用锚点 + 单调 |
**F5$** | **待定** | 不等式须对全部 `\beta$` 成立 |
**F6$** | **通过** | `F$` 不含 `m$` ⇒ 不循环 |

$$\boxed{\ \textbf{⇒ 形态}\textbf{过五关};\quad \textbf{所以问题变成}\textbf{纯存在性}:\ \textbf{这样的 }F\ \textbf{存在吗？}\ }$$

---

## §2 `[T]$ 逐个候选：都**没有**已知的不等式

### 2.1 `Q=\chi_t$`（拓扑磁化率）

**`[T]$` 量纲：`\chi_t\sim\Lambda^4$`、`m\sim\Lambda$` ⇒ 若存在不等式，是**纯数之间**的。**

**`[T]$` 已知关系只有 Witten–Veneziano（**含夸克**、`\eta'$` 质量）；**纯 YM 无此关系**。**

**⇒ 无已知 `m\ge F(\chi_t)$`。**

### 2.2 `Q=\langle P\rangle$`（plaquette）

**`[T]$` `\langle P\rangle$` 是自由能密度的 `\beta$`-导数：`\langle P\rangle=-\frac1V\frac{d\ln Z}{d\beta}$`。**

**`[T]$` 与 `m$` 的唯一 `[T]$ 联系是 R65 的求和规则**

$$m(\beta)\ =\ \int_\beta^\infty\big(P_2-P_1\big)d\beta',\qquad P_1=\lim_{\beta'\to\infty}\langle P\rangle(\beta')$$

**⇒ 要 `m$` 的下界需 `P_2-P_1$` 的下界，而 `P_2-P_1=dm/d\beta$` ⇒ **同义反复**（R65 §4 已判）。**

### 2.3 `Q=\sigma$`（弦张力）

**`[T]$` 唯一联系是 R55 的 `m\le V(R)=\sigma R+2\mu$` —— **方向上界**、且 `\mu$` 发散（R55 §4）。**

### 2.4 `Q=\lambda_{\min}$`（Dirac）

**`[T]$` 纯 YM **无费米子** ⇒ 无 Dirac 算子。**

---

## §3 `[T]$ 反常给的是**真空能量**，不是 `m$`

**`[T]$` 标度反常：`\langle T^\mu_\mu\rangle=\frac{\beta(g)}{2g}\langle F^2\rangle$`。**

**⇒ 真空能量密度 `\varepsilon=-\frac14\langle T^\mu_\mu\rangle=-\frac{\beta}{8g}\langle F^2\rangle$。**

**`[T]$` 且 `\langle F^2\rangle$` 与 `\langle P\rangle$` 关系：`\langle F^2\rangle\approx\frac{2}{a^4}(1-\langle P\rangle)$`-型。**

$$\boxed{\ \textbf{⇒ 反常把 }\langle P\rangle\ \textbf{与}\ \varepsilon\ (\textbf{能量密度})\ \textbf{连起来，}\textbf{不连 }m\ }$$

**⇒ 反常路线也不给 `m\ge F(\langle P\rangle)$`。**

---

## §4 `[NG]$ 第 47 条线

$$\boxed{\ \textbf{四个候选都过五关，但}\textbf{都没有} m\ge F(Q)\ \Longrightarrow\ \textbf{第 47 条线 }[NG]\ }$$

**⚠️ 这不是说 `F$` 不存在 —— 而是说**已知的 `[T]$ 关系里没有一条是这个形态**。**

**⇒ 若要造 `F$`，需要**新的物理**（不是新的技巧）。**

---

## §5 `[T]$ 一个精确的**缺口表述**（本轮净产出）

$$\boxed{\ \textbf{缺}:\quad \exists\,Q\in\{\sigma,\chi_t,\langle P\rangle\}:\quad m\ \ge\ F(Q)\quad(\textbf{纯数不等式，对全部 }\beta)\ }$$

**`[T]$` 且由 §2.1，`\chi_t$` 与 `\sigma$` 都是 `\Lambda$`-标度 ⇒ **若 `F$` 存在，它是两个纯数之间的一次关系**。**

**`[T]$` 这类关系在 QFT 里**极少**（已知的都是对称性/反常强制)；**纯 YM 中无一例**。**

**⇒ 所以 `F$` 若存在，它**本身就是一个新的物理事实**（像 `\sigma=1/(2\pi\alpha')$` 那样）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 形态过 F1/F2/F3/F4/F6；F5 待定** | **`[T]$`** |
**§2.1 `\chi_t$` 无已知不等式** | **`[T]$`** |
**§2.2 `\langle P\rangle$` 只有 R65（同义反复）** | **`[T]$`** |
**§2.3 `\sigma$` 只有 R55（方向反、`\mu$` 发散）** | **`[T]$`** |
**§2.4 纯 YM 无 Dirac 算子** | **`[T]$`** |
**§3 反常连 `\langle P\rangle$` 与 `\varepsilon$`、不连 `m$`** | **`[T]$`** |
**§4 第 47 条线 `[NG]$** | **`[T]$`** |
**§5 缺口：`\exists Q,\ m\ge F(Q)$（纯数不等式）** | **`[U]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §7 下一手（第 48 条线）

**⇒ 由 §5，若要造 `F$`，需要**新的物理事实**。**

**★ 但本会话有一个**从未被利用**的物理事实：**渐近自由 + 量纲湮灭给出 `a(\beta)$` 的**精确形式**（R72/R95 的 `(S)` 类）。**

**`[T]$` 具体：`a(\beta)\sim\Lambda^{-1}e^{c_{\rm req}\beta}$`（`c_{\rm req}=1/(8b_0)$`，L6）。**

**★★ 而 `(I3f)$` 说 `m(\beta)/a(\beta)\to C'$`。**

**⇒ `[T]$` 所以 `m(\beta)\sim C'\Lambda e^{-c_{\rm req}\beta}$` —— 而 `\langle P\rangle(\beta)$` 也有已知的 `\beta$`-渐近：**

$$\langle P\rangle\ \to\ 1-c_1/\beta+\cdots\qquad(\textbf{微扰},[T])$$

**★★★ `[T]$` 两者都是**已知形状**，但**常数不同**（`C'$` vs `c_1$`）。**

**⇒ 第 48 条线：**检查 `m$` 与 `\langle P\rangle$` 的 `\beta$`-渐近的**常数之间**是否有已知关系**（通过 `\Lambda$` 的匹配）。**

**⚠️ 但 `m$` 的常数 `C'$` **正是未知的**；`\langle P\rangle$` 的 `c_1$` 是**微扰已知**的。**

**⇒ 若有关系，`C'$` 可从微扰算出 —— **那会违反 R73 的「`m$` 在 `\beta=\infty$` 平坦」。**

$$\boxed{\ \textbf{⇒ 由 R73：}C'\ \textbf{不可由微扰常数确定};\quad \textbf{第 48 条线先核这一点}\ }$$

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{四个候选（}\sigma,\chi_t,\langle P\rangle,\lambda_{\min}\textbf{）都过五关，但都没有 }m\ge F(Q)\ }$$

$$\boxed{\ \textbf{缺口精确化}:\quad \exists\,Q,\ m\ge F(Q)\ (\textbf{纯数不等式、对全部 }\beta);\quad \textbf{这类关系在纯 YM 中无一例}\ }$$

**⇒ 本轮把第 13 类的「四个候选」**全部落实为「缺的正是那条不等式」**。**

**⇒ 而 §7 指出的 R73 约束（`C'$` 不可由微扰常量确定）进一步限制：`F$` 若存在，它**不能**把 `C'$` 与微扰常数联系起来。****

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{第 13 类}:\ \exists Q,\ m\ge F(Q)\ (\textbf{未找到}).\ }$$
