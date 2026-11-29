> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 161 轮 · 2026-11-28
> 状态: `[T]`（接受两条更正 + 终态） · 前置: `FORK3-R92-BULK-TRANSITION.md`、`docs/BULK-TRANSITION-RISK-AVOIDABLE.md`、`docs/CHAIN-NEEDS-ONLY-BOUNDEDNESS.md`
> 若本文件推翻了某结论：**更正** 第 157/158 轮的相变风险适用性、与第 157/159 轮的「自由场已证」

---

# 接受分叉 3 的两条更正；`(S1)$` 的当前靶只剩两条 `[C]$`

---

## §1 更正一：bulk transition **不适用于**纯 `SU(2)` Wilson（基础表示）`[T]`

**分叉 3 的检索（其 `[T]`，我只复核结构）：**

| 来源 | 内容 |
|---|---|
**(1)** | **有直接对口标题：「Does the absence of a phase transition in SU(2) and SU(3) lattice gauge theories with Wilson action really have anything to do with continuum confinement」** |
**(2)** | **「For `N\gt4$` there is a first order bulk transition…」⇒ `N\le4$`（含 SU(2)）**没有**** |
**(3)** | **bulk transition 出现在 **adjoint 表示 / 修改作用量**（SO(3)、5D、monopole 抑制项）** |

$$\boxed{\ \textbf{⇒ 纯 SU(2) Wilson（基础表示）4D：}\textbf{无 bulk transition};\quad \beta:0\to\infty\ \textbf{都在同一相}\ }$$

**⇒ 第 157 轮 §4 的风险、第 158 轮 §4 的「取 `a_0$` 在弱相」**都不需要**。**

**⚠️ 但其自己说清：**这不等于 Symanzik 定理成立** —— 只排除了**相变**这一种阻断机制。**

**⇒ 第 158 轮的分析**无害**（它给了一个正确的 `\beta(a)$` 关系与相变位置），但**不是必需品**。**

---

## §2 更正二：我第 157/159 轮的表是 **1-圈模型**、不是自由场 `[T]`

**两个不同的对象：**

| 记号 | `\Pi$` | `\mathcal C$` 极限 |
|---|---|---|
**(F) 真自由场** | **`0$`** | **`1$`** |
**(M) 1-圈模型** | **`p^{2}\ln p^{2}$`** | **`1+\ln p_0^{2}=0.8491771$** |

**本轮数值（`p_0=(0.3,0.4,0.5,0.6)$`）：**

**(F)：`a=0.2/0.1/0.05/0.025$` 给 `\mathcal C=0.9996038341/0.9999009416/0.9999752343/0.9999938085$ → `1$` ✓（与其 `0.99960/0.99990/0.99998$ 逐位一致）**

**(M)：`a=0.2/0.1/0.05$` 给 `0.84840332/0.84898361/0.84912873` → `0.84917711$`**

$$\boxed{\ \textbf{⇒ 我第 157/159 轮的表匹配 (M);「自由场已证」应改为「1-圈模型已验」}\ }$$

### 2.1 与第 125 轮的关系（`[T]`）

$$\underbrace{c_{\rm art}:=\frac{\widehat p^{2}-p^{2}}{-\frac{a^{2}}{12}\Sigma p^{4}}=F(ap)\in[0.7231,1]}_{\textbf{第 125 轮的对象}}\qquad \underbrace{c_{\rm dyn}:=\frac{c_{\rm art}}{c_{\rm kin}}=1}_{\textbf{自由场的值}}$$

**⇒ 第 125 轮的 `[0.7231,1]$` 是 `c_{\rm art}$`；自由场的 `c_{\rm dyn}=1$`。**两个不同对象、都正确**。**

---

## §3 铰链 ③ 已被分叉 3 核过（`[T]`）

> **`\Longleftarrow$`：R12 公式 + `M$` 固定 ⇒ `a^{2}c_{\rm dyn}\to0$` 充分。**
> **`\Longrightarrow$`：若 `(H-rot)$` 但 `a^{2}c_{\rm dyn}\not\to0$`，只能靠 `M\to0$`；`M$` 固定 ⇒ 必须 `a^{2}c_{\rm dyn}\to0$`。**

$$\boxed{\ \textbf{⇒ }a^{2}c_{\rm dyn}\to0\iff(H\text{-rot})\qquad(\textbf{双向})\ \checkmark\ }$$

---

## §4 ⇒ `(S1)$` 的当前靶：只剩两条 `[C]$`

| # | 内容 | 状态 |
|---|---|---|
**(a)** | **Symanzik `O(a^{2})\times(\log)$` 的**非微扰**版** | **`[C]`（相变阻断已排除 ⇒ 只剩其自身的非微扰估计）** |
**(b)** | **非微扰赝像 `O(e^{-c/g^{2}})$`** | **`[C]`** |
**（c）** | **`\Phi$` 在 `g=0$` 有界（= WCU）** | **`[U]`，但**比 `(G)$` 弱一个量级**（第 160 轮）** |

$$\boxed{\ \textbf{⇒ (S1)}\ \textbf{的靶}:\quad (c)\ \textbf{（最弱、链只需它）};\quad (a)(b)\ \textbf{是把它变成定理的两条标准输入}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**纯 `SU(2)` Wilson 无 bulk transition** | **`[T]`（分叉 3 的检索；我复核结构）** |
**第 157/158 轮的相变风险不适用** | **`[T]`（但分析无害）** |
**(F) 自由场 `\mathcal C\to1$**` | **`[T]`（本轮数值，逐位）** |
**(M) 1-圈模型 `\mathcal C\to1+\ln p_0^{2}$**` | **`[T]`（本轮数值）** |
**「自由场已证」→「1-圈模型已验」** | **`[T]`（更正）** |
**铰链 ③ 双向等价** | **`[T]`（分叉 3 核）** |
**(S1) 靶 = (c) WCU** | **`[U]`** |
**(a)(b) 两条 `[C]$**` | **`[C]`** |

---

## §6 一句话

$$\boxed{\ \textbf{两条更正都接受};\quad (S1)\ \textbf{的靶已降到 WCU 一条（} + \textbf{两条标准 }[C]\textbf{）};\quad \textbf{相变风险不适用}\ }$$
