# 分叉3 · 第 41 轮：**★ 各向异性常数也有闭形式** —— `A_\infty=\frac18$`（`O(4)$`-破坏的直接度量）

> 分叉3（goal `goal-d3cebe0c`）。R40 给了**逐点**界 `C_\infty=\frac14-\frac1{\pi^{2}}$`。
> **本轮算**各向异性**（同 `\lvert p\rvert$`、不同格点方向的 `G_a$` 差）的精确常数 —— `A_\infty=\frac18$`。**

---

## §1 归约（`[T]$`）

### 1.1 设定

**`x_\mu=ap_\mu/2\in[-\pi/2,\pi/2]^{4}$`、`S(x)=\sum_\mu\sin^{2}x_\mu$`、`G_a=\dfrac{a^{2}}{4S+a^{2}m^{2}}$`。**

**同 `\lvert p\rvert$` 的两点 `p,p'$` 对应 `\lvert x\rvert=\lvert x'\rvert=:r$`：**

$$\frac{\big\lvert G_a(p)-G_a(p')\big\rvert}{a^{2}}\ \xrightarrow[a\to0]{}\ \frac{\lvert S(x)-S(x')\rvert}{4S(x)S(x')}$$

$$\boxed{\ A_\infty\ =\ \max_{0\lt r\le\pi}\ \frac{\big\lvert S_{\max}(r)-S_{\min}(r)\big\rvert}{4\,S_{\max}(r)S_{\min}(r)} }$$

### 1.2 两个端点（`[T]$`）

**`\sin^{2}$` 在 `[0,\pi/2]$` 上**凹** ⇒ `S=\sum\sin^{2}x_\mu$` 是 `x$` 的 **Schur-凹** 函数。**

$$\boxed{\ S_{\max}(r)=4\sin^{2}\!\Big(\frac r2\Big)\qquad(\textbf{等分量})}$$

$$\boxed{\ S_{\min}(r)=\textbf{贪心填充（先把一个分量顶到 } \pi/2\textbf{）}}$$

**⚠️ 约束 `\lvert x_\mu\rvert\le\pi/2$` 关键：`r\gt\pi/2$` 时不能由**单个**分量承担全部（否则 `x_1\gt\pi/2$`）。**
**（R41 初版曾忽略此约束、在 `r=\pi$` 得发散；那是伪影。）**

**`S_{\min}$` 的显式式：`r\in(0,\pi/2]$` 时 `S_{\min}=\sin^{2}r$`；`r\in(\pi/2,2\pi/2]$` 时 `S_{\min}=1+\sin^{2}\sqrt{r^{2}-\pi^{2}/4}$`。**

---

## §2 结果（`[T]$` 数值 + 解析验证）

| `r$` | `S_{\max}$` | `S_{\min}$` | `f$` |
|---|---|---|---|
`0.3$` | `0.08933133$` | `0.08733631$` | `0.0639276864$` |
`0.8$` | `0.60659708$` | `0.51460707$` | `0.0736723595$` |
`1.2$` | `1.27527473$` | `0.86869332$` | `0.0917523696$` |
**`\pi/2=1.5708$`** | **`2.00000100$`** | **`1.00000157$`** | **`0.1249996698$`** |
`1.8$` | `2.45441851$` | `1.59304734$` | `0.0550748140$` |
`2.4$` | `3.47479315$` | `2.62177967$` | `0.0234083475$` |

$$\boxed{\ A_\infty=\frac18\quad\textbf{（在 } r=\pi/2\ \textbf{处达到）}}$$

### 2.1 解析验证（`[T]$`）

**`r=\pi/2$`：**

- **`S_{\max}=4\sin^{2}(\pi/4)=4\cdot\frac12=2$** ✓
- **`S_{\min}=\sin^{2}(\pi/2)=1$** ✓

$$f=\frac{\lvert2-1\rvert}{4\cdot2\cdot1}=\frac18=0.125\qquad\checkmark$$

**达到的两点：`x=(\pi/2,0,0,0)$`（`S=1$`）与 `x=(\pi/4,\pi/4,\pi/4,\pi/4)$`（`S=2$`），`\lvert x\rvert=\pi/2$` 相同 ✓**

### 2.2 小 `r$` 极限（`[T]$`）

**`S_{\max}-S_{\min}\approx\frac{r^{4}}{4}$`、`S\approx r^{2}$` ⇒ `f\to\frac{1}{16}=0.0625$`；实测 `r=0.02$` 给 `0.06250625$` ✓**

---

## §3 状态

| 件 | 判 |
|---|---|
**§1 归约 `A_\infty=\max_r\frac{\lvert S_{\max}-S_{\min}\rvert}{4S_{\max}S_{\min}}$** | **`[T]$`** |
**§1.2 `S_{\max}=4\sin^{2}(r/2)$`（Schur-凹）** | **`[T]$`** |
**§1.2 `S_{\min}$` 的贪心式 + 约束 `\lvert x_\mu\rvert\le\pi/2$`** | **`[T]$`** |
**§2.1 `A_\infty\ge\frac18$`（在 `r=\pi/2$` 达到）** | **`[T]$`** |
**§2.1 `A_\infty\le\frac18$`（全局极大）** | **`[C]$`**（数值） |
**§2.2 小 `r$` 极限 `\frac1{16}$`** | **`[T]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §4 更正台账（分叉3 累计 **19** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R37 共 18 条）…** |
**`41$`** | **本节初版的 `r=\pi$` 发散是**违反约束 `\lvert x_\mu\rvert\le\pi/2$** 的伪影（`S_{\min}=\sin^{2}\pi=0$`）；加约束后 `A_\infty=\frac18$** |

---

## §5 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ A_\infty:=\lim_{a\to0}\max_{\lvert p\rvert=\lvert p'\rvert}\frac{\big\lvert G_a(p)-G_a(p')\big\rvert}{a^{2}}=\frac18\quad(\textbf{在 } \lvert p\rvert=\frac{\pi}{a}\cdot\frac12\ \textbf{即 } r=\pi/2\ \textbf{处达到})}$$

$$\boxed{\ \textbf{小 }r\textbf{ 极限 } \frac1{16};\qquad \textbf{达到的两点：} x=(\pi/2,0,0,0)\ \textbf{与}\ x=(\pi/4,\pi/4,\pi/4,\pi/4) }$$

**⇒ `O(4)$`-破坏的**直接度量**（各向异性）有闭形式 `\frac18$`，与 R40 的逐点常数 `\frac14-\frac1{\pi^{2}}$` 互补。**
**⇒ 两者都是 `\varphi^{4}$`/自由情形的，与 `SU(2)$` 无关。**

$$\boxed{\ \text{Clay 未证。}\ }$$
