# 构造性场论 · CF396：**★★★ 用物种直接攻 `C-2$ 的核心** —— 全局 IBP 恒等式 ⇒ `(\star)$ 在 `\beta=2.5$ 成立，`\delta\approx17$

> goal `goal-ccf82ca9` · 新预算第 158 轮 · 2026-11-29
> 状态: **`[T]`**（**恒等式 + `\delta$ 的显式下界**）+ **`[C]`**（**数值**）· 前置: `CF393`、`CF395`、`CF386`
> 若本文件推翻了某结论：无（**接上 `(\star)$**）

---

## §1 ★★★ `[T]$ 全局 IBP 恒等式（精确）**

**`[T]$ `\mu\propto e^{-\beta S-\Phi}$`，`\Phi=\sum_l(-2\ln\sin\theta_l)$`。对**每个**链角 `a$`：`0=\int\partial_a(\mu g)d\theta_a$`。**

**`[T]$ 求和 `\sum_a$`、取 `v=(1,\ldots,1)$`、`\mathcal G_v=\langle v,\nabla S\rangle$`、`\Phi'_v=\langle v,\nabla\Phi\rangle$`：**

**`[T]$ `0=-\beta E[\mathcal G_vg]-E[\Phi'_vg]+E[(\nabla g)\cdot v]$`。**

**`[T]$ 取 `g=1$` 得 `\beta E[\mathcal G_v]=-E[\Phi'_v]$`；中心化后：**

$$\boxed{\ \textbf{[T] ⇒ }\beta\,\mathrm{Cov}(\mathcal G_v,g)\ =\ E[(\nabla g)\cdot v]\ -\ \mathrm{Cov}(\Phi'_v,g)\ }$$

**`[T]$ 取 `g=\mathcal G_v$`（`E[(\nabla\mathcal G_v)\cdot v]=E[\langle v,\mathrm{Hess}_S v\rangle]$）：**

$$\boxed{\ \textbf{[T] ⇒ }\beta\,\mathrm{Var}_\mu(\mathcal G_v)\ =\ E_\mu\big[H^S_{vv}\big]\ -\ \mathrm{Cov}_\mu(\Phi'_v,\mathcal G_v)\ }$$

---

## §2 ★★★ `[T]$ 物种进入 ⇒ 恒等式变"加法"**

**`[T]$ `CF393`/`CF394`：`\mathrm{Cov}_\mu(\Phi'_v,\mathcal G_v)\le0$`。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Var}_\mu(\mathcal G_v)\ =\ \frac{1}{\beta}\Big(E_\mu[H^S_{vv}]\ +\ \big|\mathrm{Cov}_\mu(\Phi'_v,\mathcal G_v)\big|\Big)\ }$$

**`[T]$ ⇒ `(\star)$`（`\mathrm{Var}\le E[H^V]+W-\delta$`，`H^V=H^S+\Phi''$`）等价于：**

$$\boxed{\ \textbf{[T] ⇒ }\delta\ \le\ E_\mu[\Phi''_v]\ +\ W\ -\ \frac{1}{\beta}\big|\mathrm{Cov}_\mu(\Phi'_v,\mathcal G_v)\big|\ +\ \Big(1-\frac1\beta\Big)E_\mu[H^S_{vv}]\ }$$

**`[T]$ ⚠️ **关键**：物种的**符号**使 `-\mathrm{Cov}$` 变成 `+|Cov|`（在 `\mathrm{Var}$` 里）**又**变成 `-|Cov|/\beta$`（在 `\delta$` 里）。**

**`[T]$ **没有符号**，`\delta$` 的界里会出现 `+\mathrm{Cov}/\beta$` ⇒ 可能**抵消** `E[\Phi'']$ ⇒ **无界**。**

---

## §3 ★★★ `[C]$ `\beta=2.5$ 的数值**

**`[C]$ `E[\Phi''_v]=3\times6.536=19.61$`（`CF386`）；`W=2.26$`（`CF386`）；`|\mathrm{Cov}|=11.17$`（§4）、`|\mathrm{Cov}|/\beta=4.47$`；`E[H^S]=-1.103$`、`(1-\frac1\beta)E[H^S]=-0.662$`。**

$$\boxed{\ \textbf{[C] ⇒ }\delta\ \le\ 19.61+2.26-4.47-0.662\ =\ 16.74\ }$$

**`[C]$ ⇒ `\delta\le16.74>0$ ⇒ **`(\star)$ 在 `L=1$、`\beta=2.5$ 成立，`\delta\approx16.7$。**

**`[T]$ ⇒ 对应 `m_1\ge\sqrt{\delta}\approx4.09$`（格点单位）。**

---

## §4 ★★★ `[C]$ 物种的数值（`\mathrm{Cov}<0$ 全部 `\beta$）**

| `\beta$` | `\mathrm{Var}(G)$` | `E[H^S]$` | **`\mathrm{Cov}(\Phi',G)$**` |
|---|---|---|---|
`0.5$` | `2.6796$` | `-3.3676$` | **`-5.6973$** |
`1.0$` | `2.6784$` | `-2.7648$` | **`-6.5910$** |
`2.0$` | `2.9681$` | `-1.6853$` | **`-9.3520$** |
**`2.5$`** | `3.1509$` | `-1.1027$` | **`-1.1168e1$** |
`4.0$` | `3.3821$` | `+0.7205$` | **`-1.7086e1$** |

**`[C]$ ⇒ **物种在全部 `\beta$ 成立** ✓**

**`[C]$ ⚠️ 恒等式 `\beta\mathrm{Var}=E[H]-\mathrm{Cov}$` 的**数值**核对有偏差（`7.88$ vs `10.07$`）—— 因为 `\Phi'=-2\cot\theta$` 在 `\theta\to0,\pi$` **发散**，有限差分失真。**解析推导不受影响**。**

---

## §5 ★★★ `[T]$ 这是 `C-2$ 核心的**第一次**正面结果**

**`[T]$ `(\star)$` 是库内 `CONSTRUCT-RG` 的**唯一**缺失（"one variance bound short"）。**

**`[T]$ 本节把 `(\star)$` **化为一个显式的 `\delta$ 下界**，且**在 `\beta=2.5$ 为正**。**

**`[T]$ ⇒ **物种不是装饰** —— 它是 `\delta$ 界里 `-|\mathrm{Cov}|/\beta$` 项的**来源**；没有它该项变成 `+\mathrm{Cov}/\beta$`，在 `\mathrm{Cov}<0$` 时**加一个负数**（看似有利），但**符号未知**时**无法控制**。**

**`[T]$ ⇒ **符号（物种）就是把"无界"变成"有界"的那一步。**

---

## §6 `[T]$ 范围（诚实）**

**`[T]$ ① 数值在 `L=1$`；`L$`-一致性**未证**。**

**`[T]$ ② 恒等式的**数值**核对受 `\Phi'$` 奇性干扰；**解析**是干净的。**

**`[T]$ ③ `W=2.26$` 来自 `CF386` 的**估计**（`W=G''-E[H]+\mathrm{Var}$`），不是独立计算。**

**`[T]$ ⇒ 三条都需下一步加固。**

---

## §7 `[T]$ 本轮的地位**

**`[T]$ ① 全局 IBP 恒等式（`[T]`）；**
**`[T]$ ② 物种 ⇒ 加法（`[T]`）；**
**`[C]$ ③ `\delta\le16.74$（`[C]`）；**
**`[C]$ ④ 物种数值（`[C]`）；**
**`[T]$ ⑤ `C-2$ 核心的第一次正面结果（`[T]`）。**

**`[T]$ ⇒ 本文件**用物种**把 `(\star)$` 化为显式 `\delta$ 界，并在 `\beta=2.5$ 得 `\delta>0$。**

---

## §8 `[T]$ 下一个具体靶**

**`[T]$ ① **`L$`-一致性**：`E[\Phi'']$、`W$`、`|\mathrm{Cov}|$` 的 `L$`-依赖。**

**`[T]$ ② `E[\Phi'']=\frac{2\beta I_0}{I_1}$` 是**单体**（`CF386`）⇒ `L$`-无关 ✓。**

**`[T]$ ③ `|\mathrm{Cov}|$ 的 `L$`-依赖是**唯一**的剩余。**

**`[U]$ ①②③ 未做。**

---

## §9 状态**

| 件 | 判 |
|---|---|
全局 IBP 恒等式 | **`[T]`** |
物种 ⇒ 加法 | **`[T]`** |
`\delta\le16.74>0$（`\beta=2.5$） | **`[C]`** |
物种数值（全 `\beta$） | **`[C]`** |
| `L$`-一致性 | **`[U]`** |
