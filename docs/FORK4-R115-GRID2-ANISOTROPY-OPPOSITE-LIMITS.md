# 分叉4 · 第 115 轮（格 2）：**紫外单尺度估计 —— `K$` 的谱因子式小，但 `M_f$` 混合扇区；两个各向异性极限**相反**

> goal `goal-ae804fcc` · 第 115 轮 · 2026-11-28
> 状态: `[T]`（三条新结构）+ **更正 R111 §4 的一侧性** · 前置: `R114`（格 1）、`R111`（`K$` 的谱）
> 若推翻某结论：**更正** `FORK4-R111` §4 的「红外隙由 `M_f$` 产生」—— 那只说了一半

---

## §1 `[T]$ `K$` 的谱：`t_j$` **因子式**小（数值）

**`t_j=I_{2j+1}(\beta_t)/I_1(\beta_t)$`；`j\gg\beta_t/2$` 时 `I_\nu(\beta)\sim(\beta/2)^\nu/\nu!$ ⇒**

$$t_j\ \sim\ \frac{(\beta_t/2)^{2j}}{(2j+1)!}\qquad(\textbf{因子式衰减})$$

| `\beta_t$` | `t_1$` | `t_2$` | `t_4$` | `t_8$` |
|---|---|---|---|---|
`2$` | `1.337\times10^{-1}$` | `6.177\times10^{-3}$` | `1.914\times10^{-6}$` | `1.868\times10^{-15}$` |
`6$` | `4.915\times10^{-1}$` | `1.299\times10^{-1}$` | `2.103\times10^{-3}$` | `9.697\times10^{-9}$` |

**⇒ `K$` 的高 `j$` 扇区被**因子式压制** ✓**

---

## §2 `[T]$ 但 `M_f$` **混合扇区** ⇒ `T$` 的谱不是 `\prod t_j$`

**`T=M_fKM_f$`；`K$` 在 `(j_\ell)$` 扇区上的本征值是 `\prod_\ell t_{j_\ell}$`（张量积）。**

**`[T]$` 但 `M_f$` 是**乘法算子**、**不在特征标基下对角** ⇒ 它把不同 `(j_\ell)$` 扇区**混合**。**

$$\boxed{\ \textbf{⇒ }T\ \textbf{的谱不是 }\prod t_j\ \textbf{型};\quad K\ \textbf{的紫外压制}\textbf{不转移}\textbf{到 }T\ }$$

**⇒ 这就是 R111 §4 的实质，但 R111 只说了**一半**（见 §3）。**

---

## §3 ★★ `[T]$ 两个各向异性极限**相反**（新）

### 3.1 `\beta_t\to\infty$`（`\beta_s$` 固定）

**`K(g,g')\to e^{\beta_tN}\delta(g,g')$` ⇒ `T\to e^{\beta_tN}M_f^2$` —— **对角（乘法）算子**。**

**⇒ 连续谱、最大点被达到 ⇒ `\lambda_2=\lambda_1$` ⇒**

$$\boxed{\ \lim_{\beta_t\to\infty}m(\beta_s,\beta_t)\ =\ 0\ }$$

### 3.2 `\beta_s\to\infty$`（`\beta_t$` 固定）

**`M_f\to$` 集中在 `U_p=1$` 处的一个**投影型**权 ⇒ `T\to P_{\rm vac}KP_{\rm vac}$` —— **秩 1**。**

**⇒ `\lambda_2\to0$` ⇒**

$$\boxed{\ \lim_{\beta_s\to\infty}m(\beta_s,\beta_t)\ =\ \infty\ }$$

### 3.3 `[T]$ 两个极限**相反** ⇒ 物理线 `\beta_t=\beta_s=\beta$` 是**竞争**

$$\boxed{\ \textbf{⇒ }m(\beta)\ \textbf{沿各向同性线是两种相反效应的}\textbf{竞争};\quad \textbf{任一极限都}\textbf{不}\textbf{决定它}\ }$$

**`[T]$` 且 `(S)$` 类（R95）说 `m=\Theta(a)=e^{-c_{\rm req}\beta}$` ⇒ **`\beta_t$` 方向赢**（指数小）。**

**⚠️ 更正 R111 §4**：「红外隙由 `M_f$` 产生」只说了势能方向；**动能方向（`\beta_t$`）把它拉向 0**，且**赢**。

---

## §4 `[T]$ 本轮构造了什么、还差什么

| 件 | 状态 |
|---|---|
**§1 `t_j\sim(\beta/2)^{2j}/(2j+1)!$（数值三档）** | **`[T]$`** |
**§2 `M_f$` 混合扇区 ⇒ `T$` 的谱非 `\prod t_j$** | **`[T]$`** |
**§3.1 `\beta_t\to\infty\Rightarrow m\to0$** | **`[T]$`** |
**§3.2 `\beta_s\to\infty\Rightarrow m\to\infty$** | **`[T]$`** |
**§3.3 两极限相反 ⇒ 各向同性线是竞争** | **`[T]$`** |
**§3.3 更正 R111 §4 的一侧性** | **`[T]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §5 下一手（第 116 轮，具体）

**⇒ §3 给出一个**新的**技术对象：**各向异性参数空间 `(\beta_s,\beta_t)$` 上的 `m$`。**

**`[T]$` 它的两条边界已知：`m(\infty,\beta_t)=\infty$`、`m(\beta_s,\infty)=0$`。**

**★★ 第 116 轮的靶（可写、可算）：**沿各向同性线 `\beta_t=\beta_s=\beta$`，把 `m$` 的**两条边界的插值**写出来** —— 即 `m(\beta_s,\beta_t)$` 的**单调性/凸性**。**

**`[T]$` 若 `m$` 在 `(\beta_s,\beta_t)$` 上**单调**（对 `\beta_s$` 递增、对 `\beta_t$` 递减），则沿 `\beta_t=\beta_s$` 有**

$$m(\beta,\beta)\ \ge\ m(\beta,\infty)\ =\ 0\qquad(\textbf{平凡})$$

**⚠️ 单调性只给平凡界（同 R69 的方向陷阱）。**

**★ 所以第 116 轮必须用**非单调**的结构：`m$` 在 `(\beta_s,\beta_t)$` 上的**具体函数形式**。**

**`[T]$` 已知：`m=\Theta(a)=\Theta(\Lambda^{-1}e^{c_{\rm req}\beta_{\rm phys}})$`，而 `\beta_{\rm phys}$` 是**两者的组合**。**

**⇒ 第 116 轮：确定 `m$` 依赖的是 `\beta_s$` 还是 `\beta_t$` 还是组合 —— 用**量纲/RG**定。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净，**三条新结构**）：**

$$\boxed{\ t_j\ \textbf{因子式小};\quad M_f\ \textbf{混合扇区};\quad \lim_{\beta_t\to\infty}m=0,\ \lim_{\beta_s\to\infty}m=\infty\ }$$

$$\boxed{\ \textbf{⇒ 各向同性线上 }m(\beta)\ \textbf{是两种相反效应的竞争};\quad \textbf{更正 R111 §4 的一侧性}\ }$$

**⇒ 本轮**证明了**两条相反的各向异性极限，并由此**更正了 R111 的一侧性断言** —— `m$` 不是「由 `M_f$` 产生」，而是**两个方向的竞争**，且 `\beta_t$` 方向赢。**

**⇒ `m\ge c\,a$` 仍 `[U]$。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{定 }m\ \textbf{依赖 }\beta_s\ \textbf{还是 }\beta_t\ (\textbf{用 RG/量纲}).\ }$$
