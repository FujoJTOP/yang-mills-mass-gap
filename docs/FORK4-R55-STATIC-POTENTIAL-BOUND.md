# 分叉4 · 第 55 轮：**新路线 —— `m\le V(R)$`（静势界）**，`[T]$` 成立但被 perimeter 发散破坏

> **⚠️ 第 56 轮补注（第二个独立缺陷）**：中心对称精确时 `\langle W_{\rm fund}\rangle=0$`（`SU(2)$` 的 `Z_2$` 中心）。⇒ 本文 §2 的谱分解写法 `\langle W(R,T)\rangle=\sum|\langle\Omega|\widehat W_R|n\rangle|^2e^{-E_nT}$` 隐含 `\langle W\rangle\ne0$`，**在有限体积不成立**。
> **⇒ `V(R)$` 必须在中心对称破缺的设定（或先取 `R\to\infty$`）下定义。本文结论 `m\le V(R)$` 仍在该设定下成立，但**多了一条前提**。详见 `FORK4-R56` §4。


> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 55 轮 · 2026-11-28
> 状态: `[T]`（新不等式）+ `[NG]$`（该路线的连续极限） · 前置: `FORK4-R14`（L1/L12/L14）、`FORK4-R12` §1（扇区）
> 若推翻某结论：无（新结果）；**不涉及**已撤回的任何命题

---

## §1 本轮试的**新**路线：用**静势** `V(R)$` 界 `m$

**此前未试过**：`FORK4-R12` §1 只用「`m$` 与 `\sigma$` 不同扇区」切断了 `\sigma\to m$` 的通道；**但没试 `V(R)$`（整条势曲线）**。

---

## §2 `[T]$ 定理 35：`m\le V(R)$` 对一切 `R$

### 2.1 陈述

**设 `V(R)$` 为静态源势（`V(R)=-\lim_{T\to\infty}\frac1T\ln\langle W(R\times T)\rangle$`、`R$` 为格点距离）。则**

$$\boxed{\ m_{\rm lattice}\ \le\ V(R)\qquad\forall R\ge1\ }$$

### 2.2 证明（三行，谱分解）

**`\langle W(R,T)\rangle=\sum_{n\ge0}\big|\langle\Omega|\widehat W_R|n\rangle\big|^2e^{-E_nT}$`（`T$`-转移矩阵谱分解，`E_0=0$`）。**

**取 `T\to\infty$`：`-\frac1T\ln\langle W\rangle\to\min\{E_n:\ n\ge1,\ \langle\Omega|\widehat W_R|n\rangle\ne0\}\ =:\ V(R)$`。**

$$\boxed{\ \textbf{⇒ }V(R)\ \textbf{是一个}\textbf{非真空能级};\quad m=\min_{n\ge1}E_n\ \le\ V(R)\ }$$

**⇒ 因为 `m$` 是**全体**非真空态的最小值，而 `V(R)$` 只是**子族**（与 `\widehat W_R$` 有重叠的那些）的最小值。** `\blacksquare$`

**⚠️ 弱不等式：若 `\widehat W_R$` 与最轻态无重叠，则 `V(R)\gt m$`（界变松，但仍真）。**

---

## §3 `[T]$ 与面积律结合：`m\le\sigma_{\rm lattice}R+2\mu_{\rm lattice}$

**面积律的标准形式：`\langle W(R\times T)\rangle\sim\exp\{-\sigma_{\rm lat}RT-2\mu_{\rm lat}T\}$`（`\mu_{\rm lat}$` = perimeter 系数 / 自能）。**

**⇒ `V(R)=\sigma_{\rm lat}R+2\mu_{\rm lat}+o(1)$。代入 §2（`R=1$` 取最小，因 `V$` 递增）：**

$$\boxed{\ m_{\rm lattice}\ \le\ \sigma_{\rm lattice}+2\mu_{\rm lattice}\qquad\Longrightarrow\qquad \frac{m}{\sqrt\sigma}\ \le\ \sqrt{\sigma_{\rm lattice}}+\frac{2\mu_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ }$$

---

## §4 `[NG]$ 为什么这条路线**走不通**（诚实）

$$\boxed{\ \textbf{连续极限里 }\mu_{\rm lat}\ \textbf{发散（perimeter 的 UV 自能）}\ \Longrightarrow\ m\le\sigma+2\mu\ \textbf{在 }a\to0\ \textbf{时变为空洞}\ }$$

**⇒ `[T]$` 的 `m\le V(R)$` 本身没错，但 `V(R)$` 带一个**加性 UV 发散**，故不能给 `(I3f)$` 的**上界**（limsup 侧）。**

**⚠️ 注意：这**不是**说 `m\le V(R)$` 无用 —— 它在**格点尺度**上是真命题（`m_{\rm lat}\le V_{\rm lat}(R)$`），可用于**数值交叉检查**；只是**不能**在 `a\to0$` 下存活。**

---

## §5 本轮的**净**结论 + 它指向的下一手

| 件 | 判 |
|---|---|
**§2 `m\le V(R)$`（谱分解，对一切 `R$`）** | **`[T]$`** |
**§3 `m\le\sigma_{\rm lat}+2\mu_{\rm lat}$** | **`[T]$`** |
**§4 `\mu_{\rm lat}$` 的 perimeter 发散使该界在 `a\to0$` 空洞** | **`[NG]$`** |

**★★ 但 §4 的失败**指出了唯一可能的修补方向**：**

$$\boxed{\ \textbf{要 } \mu\ \textbf{抵消};\quad \text{能抵消 } \mu\ \text{的自然对象}=\textbf{另一个 perimeter 发散量}\ }$$

**⇒ 下一轮试：用**两个不同的 `R$` 的差**、或用**类 Wilson 环与 Wilson 环的比值**，看 `\mu$` 是否相消。**

**具体候选**：
- `V(R)-V(R')=\sigma(R-R')$`（`\mu$` 抵消）—— 但这不是能级，无法与 `m$` 直接比较；
- **两个不同**表示**的 Wilson 环**的势差 `V_{\rm fund}(R)-V_{\rm adj}(R)$`（`\mu$` 抵消、`\sigma$` 的 ratio 是 Casimir 比）；
- **Wilson 环与它的"双绕"版本的比值**。

---

## §5bis `[T]$ `\mu$的相消候选全部失败（`research/fork4/_mu_cancellation_check.py`）

**`V_{\rm repr}(R)=\sigma_{\rm repr}R+2\mu_{\rm repr}$`；`{\rm SU}(2)$`：`C_2({\rm fund})=3/4$`、`C_2({\rm adj})=2$` ⇒ `\sigma_{\rm adj}/\sigma_{\rm fund}=8/3$`。**

| 候选 | 形式 | `\mu$` 相消？ | 结果 |
|---|---|---|---|
**A** | `V_f(R)-V_a(R)$` | **✗** | `(\sigma_f-\sigma_a)R+2(\mu_f-\mu_a)$`：`\mu$` 变成常数差 |
**B** | `V_f(R)-\tfrac{C_f}{C_a}V_a(R)$` | **✗** | `\sigma$` 项完美相消，**但剩 `2(\mu_f-\tfrac38\mu_a)$` 常数** |
**C** | `V_f(R+1)-V_f(R)$` | **✓** | **`=\sigma_f$` —— 给 `\sigma$`，**不**给 `m$` |
**D** | `V_f(R)-V_f(R')$` | **✓** | **`=\sigma_f(R-R')$` —— 同上** |

$$\boxed{\ \textbf{⇒ }\mu\ \textbf{只在}差分\textbf{里相消，而差分只给 }\sigma\textbf{；任何含**绝对** }V\textbf{ 的组合都带 }\mu\ }$$

**⇒ 「`\mu$` 相消」这条修补**不成立**。**

**⚠️ 关键对比**：**`m$` 本身（`=-\ln\lambda_2(T)$`）是谱量、**无** perimeter 项；`V(R)$` **带** `2\mu$`。**⇒ 用 `V(R)$` 去界 `m$` 在结构上就被 `\mu$` 阻断。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§2 定理 35（`m\le V(R)$）** | **`[T]$`（新）** |
**§3 `m\le\sigma+2\mu$** | **`[T]$`** |
**§4 `\mu$` 发散 ⇒ 该界在连续极限空洞** | **`[NG]$`** |
**§5 修补方向（`\mu$` 相消）** | **`[U]$`（下一轮）** |
**`(I3f)$** | **`[U]$`** |

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**新不等式**）：**

$$\boxed{\ m_{\rm lattice}\ \le\ V(R)\quad\forall R\qquad(\textbf{谱分解：}m=\min_{\rm all}E_n,\ V(R)=\min_{\text{subfamily}}E_n)\ }$$

$$\boxed{\ \Longrightarrow\ m\le\sigma_{\rm lat}+2\mu_{\rm lat};\qquad \textbf{但 }\mu_{\rm lat}\ \textbf{的 perimeter 发散使其在 }a\to0\ \textbf{空洞}\ }$$

**⇒ 本轮**试了一条此前未试的路线**（静势界），得到一个**新 `[T]$ 不等式** `m\le V(R)$`，并查明它被 perimeter 发散破坏。**

**⇒ 失败模式很具体，且指向唯一的修补方向：**构造一个 `\mu$` 相消的量**。这是下一轮的靶。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U].\quad \textbf{下一手}:\ \mu\text{-相消的 Wilson 环组合}.\ }$$
