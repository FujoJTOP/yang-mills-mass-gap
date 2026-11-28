# 分叉4 · 第 68 轮：**第 13 条线（紧性）判 `[NG]$`** + `[T]$` 有限体积的隙严格为正（Perron–Frobenius）

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 68 轮 · 2026-11-28
> 状态: `[T]`（紧性 + FV 正隙）+ `[NG]$`（第 13 条线） · 前置: `FORK4-R67`（(N3′)）
> 若推翻某结论：无（新增）

---

## §1 本轮试的**新**路线（第 13 条线）：`T$` 的**紧性 / 离散谱**作为第 5 条结构性质

### 1.1 `[T]$ `T$` 是 Hilbert–Schmidt ⇒ **紧**

**核 `T(g,g')=M_f(g)K(g,g')M_f(g')$`：`M_f$` 与 `K$` 在紧群流形上有界 ⇒**

$$\iint|T(g,g')|^2\,dg\,dg'\ \lt\ \infty\ \Longrightarrow\ T\ \textbf{是 HS 算子}\ \Longrightarrow\ T\ \textbf{紧}$$

**⇒ `{\rm spec}(T)$` 离散、`\lambda_k\to0$`、重数有限。**

### 1.2 `[T]$ 推论：有限体积的隙严格为正

**`T$` 紧 + 核严格正（`K\gt0$`）⇒ **Perron–Frobenius** ⇒ 单重主特征值 `\lambda_1=1$` 且 `|\lambda_2|\lt1$`。**

$$\boxed{\ \textbf{对任意有限 }L,\ \beta:\quad \lambda_2(L,\beta)\ \lt\ 1\quad\Longrightarrow\quad m(L,\beta)\ \gt\ 0\ }$$

**⇒ **有限体积的隙是 `[T]$`**（不需要任何假设）。**

---

## §2 `[NG]$ 紧性不是第 5 条性质（不鉴别）

$$\boxed{\ \textbf{自由理论的 }T\ \textbf{也紧（有限格点上甚至有限维）}\ \Longrightarrow\ \textbf{紧性对自由场与相互作用理论同等成立}\ }$$

**⇒ 无鉴别力 ⇒ **不是第 5 条**。**

### 2.1 `[T]$ 关键区分是 `1/L$` vs `e^{-mL}$`，而它就是隙本身

**`[T]$`（R62）：自由场 `m_{\rm free}(L)=2\sin(\pi/L)\to0$`（**`1/L$` 型**）。**

**`[T]$`（标准）：有隙理论 `m(L)=m+O(e^{-mL})$`（**指数收敛**）。**

$$\boxed{\ \textbf{⇒ 「}1/L\ \textbf{vs }e^{-mL}\textbf{」的区分}\textbf{就是}\textbf{隙本身}\ \Longrightarrow\ \textbf{循环}\ }$$

**⇒ 第 13 条线判 `[NG]$`。**

---

## §3 `[T]$ 由此得到 `(I3f)$` 困难的**精确位置**

**由 §1.2，**有限体积的隙恒 `\gt0$`**；由 §2.1，**无限体积的均匀性是全部困难**。**

$$\boxed{\ (I3f)\ \textbf{的全部内容} = \textbf{极限次序}\ \lim_{a\to0}\lim_{L\to\infty}\ \textbf{的均匀性}\qquad(\textbf{与 }FORK4-R40\ \textbf{一致})\ }$$

**⇒ 具体：需要 `\lambda_2(L,\beta)\le1-\gamma(\beta)\,a$` 且 `\gamma$` 与 `L$` **无关**。**

**⇒ 而 `[T]$` 的 Perron–Frobenius 只给 `\lambda_2\lt1$`（**无速率**）。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 `T$` HS ⇒ 紧** | **`[T]$`（标准）** |
**§1.2 有限体积 `m(L,\beta)\gt0$`（Perron–Frobenius）** | **`[T]$`** |
**§2 紧性不鉴别（自由场也紧）** | **`[T]$`** |
**§2.1 `1/L$` vs `e^{-mL}$` = 隙本身（循环）** | **`[T]$`** |
**§2 第 13 条线 `[NG]$** | **`[T]$`** |
**§3 `(I3f)$` 的全部困难 = `L\to\infty$` 均匀性** | **`[T]$`（与 R40 一致）** |
**§3 `L$`-一致的速率 `\gamma(\beta)$** | **`[U]$`（唯一缺口）** |
**`(I3f)$** | **`[U]$`** |

---

## §5 下一手（第 14 条线）

**由 §3，唯一缺口是**`L$`-一致的速率**。**

**`[T]$` 已有的：`\lambda_2\lt1$`（无速率）；`Z_n$` 的四条结构性质（R67）；`\lambda_2$` 的 `L$`-依赖**未知**。**

**⇒ 第 14 条线：**`\lambda_2(L)$` 的 `L$`-单调性**。**

**`[T]$` 候选：**`\lambda_2(L)$` 是否关于 `L$` **单调**？**

**`[T]$` 物理预期：`m(L)$` 从上方趋 `m(\infty)$`（有限体积有额外约束 ⇒ 隙更大）⇒ `m(L)\ge m(\infty)$`，且 `\lambda_2(L)\le\lambda_2(\infty)$`。**

**⇒ 若**可证**（例如通过「把 `L$` 的盒子嵌入 `L+1$` 的盒子」的单调嵌入），则：**

$$\lambda_2(L)\le\lambda_2(\infty)\ \Longrightarrow\ m(L)\ge m(\infty)\qquad(\textbf{有限体积给}\textbf{下界}\ \textbf{方向正确!})$$

**⚠️ 但我们要的是 `m(\infty)$` 的**下界**，而 `m(L)\ge m(\infty)$` 给的是**上界** `m(\infty)\le m(L)$`。**

**⇒ 方向又错。**

**⚠️ 反方向 `m(L)\le m(\infty)` 才是我们要的（`m(\infty)\ge m(L)`）—— 但那需要 `\lambda_2(L)\ge\lambda_2(\infty)$`，与物理预期相反。**

**⇒ 下一轮先核这个方向问题：**有限体积的隙究竟比无限体积大还是小？****

**`[T]$` 对自由场（R62）：`m_{\rm free}(L)=2\sin(\pi/L)$` **增大**趋 `m_{\rm free}(\infty)=0$`。**

**⇒ 自由场：`m(L)\gt m(\infty)$` ✓ 物理预期对。**

**⇒ 那么 `m(\infty)\le m(L)$` ⇒ **有限体积给的是上界**，**不能**用来证 `m(\infty)\gt0$。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ T\ \textbf{HS}\Rightarrow\textbf{紧};\qquad \textbf{有限体积 }m(L,\beta)\gt0\ \textbf{恒成立（Perron–Frobenius）}\ }$$

$$\boxed{\ \textbf{紧性不鉴别（自由场也紧）};\quad \frac1L\ \textbf{vs }e^{-mL}\ \textbf{的区分}\textbf{就是}\textbf{隙}\ \Longrightarrow\ \textbf{第 13 条线 }[NG]\ }$$

**⇒ 本轮定位了 `(I3f)$` 全部困难的**精确位置**：**有限体积恒正，困难全在 `L\to\infty$` 的均匀速率**（与 R40 的极限次序一致）。**

**⇒ 并核出一个**方向陷阱**：有限体积的隙**更大**（自由场已验），所以 `m(L)$` 只能给 `m(\infty)$` 的**上界**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U].\quad \textbf{下一手}:\ \textbf{绕过「有限体积给上界」的方向陷阱}.\ }$$
