> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 136 轮 · 2026-11-28
> 状态: `[T]`（三个子问题的归约终态） · 前置: 本分叉 124–135 轮的十份文档
> 若本文件推翻了某结论：无（汇总；逐条的判以各自文档为准）

---

# 三个子问题的**归约终态**

---

## §0 一句话

$$\boxed{\ \begin{aligned}\textbf{(S1)}&\ \textbf{归约到}\ \textbf{自能局部性}\ (= (H\text{-UV})_3\ \textbf{的另一面})\\ \textbf{(S2)}&\ \textbf{已闭合为「链上只用 }(H\text{-UV})_1\textbf{」（}+ \textbf{一个禁止项})\\ \textbf{(S3)}&\ \textbf{归约到}\ \textbf{非平凡性}\ (\text{面积律是充分条件，不是必要条件})\end{aligned}\ }$$

---

## §1 (S1) 的归约链（`[T]`）

$$\underbrace{\sup_{a}\big|c_{\rm art}(a)\big|\lt\infty}_{\textbf{索引原版（过强）}}\ \Longrightarrow\ \underbrace{\sup_{a\le a_0}\big|c_{\rm art}\big|\lt\infty}_{\textbf{只需 }a\to0}\ \Longrightarrow\ \underbrace{a^{2}c_{\rm dyn}(a)\to0}_{\textbf{分叉 3 的形式}}\ \Longrightarrow\ \underbrace{|\Phi|\le3}_{\textbf{任意 Gevrey 阶}}$$

**逐步依据：**

| 步 | 依据 | 判 |
|---|---|---|
**`c_{\rm art}=c_{\rm kin}c_{\rm dyn}$、`c_{\rm kin}=F(ap)\in[0.7230870555,1]$**` | **第 125 轮（`F` 的两条一元不等式）** | **`[T]`** |
**`a\to0` 版足够；`a\to\infty` 段与链无关** | **第 127 轮（从装配 S3 逐字推出）** | **`[T]`** |
**`\sup|c_{\rm art}|\iff\sup|c_{\rm dyn}|`**` | **第 126 轮** | **`[T]`** |
**`a^{2}c_{\rm dyn}\to0$` 严格弱于 `\sup|c_{\rm art}|\lt\infty$**` | **第 126 轮（反例 `c_{\rm dyn}=a^{-1}$`）** | **`[T]`** |
**`|\Phi|\le3$` 对**任意** `\sigma\gt0$`（`|c_n|\le K^{n}(n!)^{\sigma}$）** | **第 131/132 轮** | **`[T]`** |
**增长条件近乎空洞** | **第 132 轮** | **`[T]`** |
**`(A)_{\rm unif}$` 只需**局部性**、不需体积估计** | **第 135 轮** | **`[T]`** |
**局部性 ⟸ UV 稳定性 `m_{\rm lat}\ge c$`** | **第 135 轮** | **`[U]`** |

$$\boxed{\ \textbf{⇒ (S1)}\ \textbf{的全部剩余} = \textbf{「格点理论在尺度 }1/a\ \textbf{有正的质量隙」}= (H\text{-UV})_3\ }$$

---

## §2 (S2) 的终态（`[T]`）

### 2.1 已闭合的部分

| 件 | 判 |
|---|---|
**`(H-UV)_2$` 含质量隙（`G^{\rm full}(0)=\chi$`）** | **`[T]`（第 124 轮；反例：自由无质量场 `(H-UV)_1$` 真、`(H-UV)_2$` 假）** |
**⇒ 链上**必须**只用 `(H-UV)_1$**` | **`[T]`（`INDEX-CANONICAL` §1 正是它）** |
**⇒ 禁止把 `(H-UV)_2$` 当作等价形式** | **`[T]`（否则 `(C2)$` 的证明变循环）** |

### 2.2 未做的两个方向

1. **`(H-UV)_2^{\rm UV}\Rightarrow(H\text{-UV})_1$`？**
2. **`(H\text{-UV})_1\Rightarrow(H\text{-UV})_2^{\rm UV}$`？（真正需要 Balaban）**

**⚠️ 由 §1，方向 2 与 (S1) 的剩余**同一面墙** ⇒ 不必单独攻。**

---

## §3 (S3) 的终态（`[T]`）

$$\underbrace{\sigma\gt0}_{\textbf{面积律（充分）}}\ \Longrightarrow\ \underbrace{\langle W(C)\rangle\ \textbf{按面积律衰减}}_{\textbf{远强于「非平凡」}}\ \Longrightarrow\ \underbrace{\langle W(C)\rangle\ \textbf{非常函数}}_{\textbf{非平凡的充分条件}}\ \Longrightarrow\ \underbrace{m_0\lt\infty}_{\textbf{链所需}}$$

| 件 | 判 |
|---|---|
**面积律是**充分非必要**** | **`[T]`（第 133 轮）** |
**链真正需要的是 `m_0\lt\infty$`（非平凡性）** | **`[T]`（`(C2)$` 允许 `m_0=\infty$`）** |
**「有隙 + 幅值 `A\gt0$` ⇒ 非平凡」是**恒等式**、不是论证** | **`[T]`（`A\gt0\iff m_0\lt\infty$`）** |
**`\lim_a\langle W(C)\rangle$` 非常函数** | **`[U]`（新靶；仍需非微扰控制）** |

$$\boxed{\ \textbf{⇒ (S3)}\ \textbf{的靶从「面积律」改成「非平凡性」；}\textbf{但两者都需要非微扰控制}\ }$$

---

## §4 三个子问题**收敛到同一面墙**（`[T]`）

$$\boxed{\ \begin{aligned}\textbf{(S1)}\ &\Longrightarrow\ (H\text{-UV})_3\ \textbf{（自能局部性} \Leftarrow \textbf{UV 稳定性）}\\ \textbf{(S2)}\ &\Longrightarrow\ \textbf{只需 }(H\text{-UV})_1\textbf{，方向 2 = (S1) 的剩余}\\ \textbf{(S3)}\ &\Longrightarrow\ \textbf{非平凡性（IR 侧；与 }(H\text{-UV})_3\ \textbf{不同源，但同样需非微扰控制）}\end{aligned}\ }$$

**⚠️ 这是**诚实的结构结论**：三个子问题**没有**把墙变矮 —— 它们把墙**精确定位**了。**

**⇒ 但每一层归约都是**真的**（`[T]` 的蕴含），而且**排除了若干错误印象**：**

| 被排除的错误印象 | 依据 |
|---|---|
**「`(H-UV)_2$` 是 `(H-UV)_1$` 的等价形式」** | **第 124 轮反例** |
**「`\sup_{a\gt0}$` 是必需的」** | **第 127 轮** |
**「`(G)$` 需要 Gevrey-1」** | **第 131/132 轮** |
**「`(A)_{\rm unif}$` 需要 `e^{o(L)}` 多尺度估计」** | **第 135 轮** |
**「面积律是链的必需品」** | **第 133 轮** |
**「有隙就能出非平凡」** | **第 133 轮（恒等式，不是论证）** |

---

## §5 状态总表

| 子问题 | 归约到 | 判 |
|---|---|---|
**(S1)** | **格点质量隙 `m_{\rm lat}\ge c$`（`= (H\text{-UV})_3$`）** | **`[U]`** |
**(S2)** | **只需 `(H-UV)_1$`；方向 2 并入 (S1)** | **`[T]`（已闭合为纪律）** |
**(S3)** | **`\lim_a\langle W(C)\rangle$` 非常函数** | **`[U]`** |

---

## §6 下一手（按可下手程度）

1. **(S3)**：`\lim_a\langle W(C)\rangle$` 非常函数 —— **比面积律弱一个量级**；可试 **`\beta`-单调性 + 强耦合起点**（分叉 4 的第 24 条线在强耦合端已闭合，弱耦合端仍开）。
2. **(S1)/(S2)**：`m_{\rm lat}\ge c$` —— **同一面墙**；只能等 `(H\text{-UV})_3$`。
3. **交叉**：**(S3) 的非平凡性若能从某个**已有的** `[T]` 结果（如分叉 4 的 14 条引理）导出，则 (S3) 可闭合** —— 这是最有希望的一步。

---

## §7 一句话

$$\boxed{\ \textbf{三层归约都是真的};\ \textbf{(S1)(S2) 收敛到 UV 稳定性};\ \textbf{(S3) 是最有希望的一条（靶已降到「非平凡」）}\ }$$
