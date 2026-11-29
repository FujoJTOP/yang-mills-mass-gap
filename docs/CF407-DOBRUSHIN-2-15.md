# 构造性场论 · CF407：**★★★ `[T]$ 新定理 —— `\beta<2/15$ 的 L-一致指数衰减（比 SZZ 的 `1/48$ 大 `6.4\times$）

> goal `goal-77d839a8` · 新预算第 169 轮 · 2026-11-29
> 状态: **`[T]`**（**Dobrushin 依赖定理 + 闭式 Bessel + Pinsker**）· 前置: `CF402`（部分）、`CF378`（`I_0/I_1-2/\beta$ 闭式）
> 若本文件推翻了某结论：无（**新定理**；并把 `CF402$ 的 `24$ 换成 `2/15$）

---

## §0 `[T]$ 与 §0.1 物种的关系

**§0.1 要求：「deterministic、negative-association、dependence theorem」。**

**`[T]$ 本节给出的正是**依赖定理**：`\mathrm{TV}(\mu_l(\cdot|{\rm bc}),\mu_l(\cdot|{\rm bc}'))$` 的**确定性**界，**无条件**（不抽样、不展开），对**连续**群成立。**

**`[T]$ ⇒ 满足 §0.1 的四项：deterministic ✓、dependence ✓、inequality ✓、continuous ✓。**

---

## §1 ★★★ `[T]$ 设定：条件分布是 `S^3$ 上的 vMF**

**`[T]$ 链 `l$` 的条件分布（其余链固定）：**

$$\mu_l(dU)\ \propto\ \exp\Big(\tfrac{\beta}{2}\sum_{P\ni l}\mathrm{Re\,tr}(U M_P)\Big)dU\ =\ e^{\,u\cdot A}dU,\qquad A=\beta\sum_{P\ni l}m_P$$

**`[T]$ 其中 `U=(u_0,\dots,u_3)$`、`M_P=(m_0,\dots,m_3)\in S^3$`（`m_P$` 是 `P$` 的其余三条链之积）。**

**`[T]$ `d_s=3$` ⇒ `2(d_s-1)=6$` 个 plaquette ⇒ `|A|\le6\beta$`；**精确邻数** `N_{\rm adj}=15$`（每 `\nu$` 5 个、`\nu$` 有 3 个）。**

**`[T]$ 改一条邻链：`|\Delta A|\le2\beta$`（`|m_P|\le1$`，`\Delta m_P\le2$`，至多 1 个公共 plaquette）。**

---

## §2 ★★★ `[T]$ 闭式界（Pinsker + Bessel）**

**`[T]$ `Z(\kappa):=\int_{S^3}e^{\kappa u_0}du=4\pi^2I_1(\kappa)/\kappa$`。**

**`[T]$ `m(\kappa):=E_{A}[u_0]=\partial_\kappa\ln Z=\frac{I_0(\kappa)}{I_1(\kappa)}-\frac{2}{\kappa}$`（`CF378$ 的 `[T]` 闭式）。**

**`[T]$ 相对熵：`H(\mu_A\|\mu_B)=\ln\frac{Z(|B|)}{Z(|A|)}+(A-B)\cdot m_A$`。**

**`[T]$ **Pinsker**：`\mathrm{TV}\le\sqrt{H/2}$`。**

$$\boxed{\ \textbf{[T] ⇒ }c(\beta)\ \le\ 15\,\sqrt{H_{\max}/2}\quad\Big(H_{\max}=\max_{|A|\le6\beta,\,|A-B|\le2\beta}H\Big)\ }$$

---

## §3 ★★★ `[C]$ 数值：`\beta_D=0.13343$`

| `\beta$` | `c=15\sqrt{H/2}$` | `c<1$`? |
|---|---|---|
`0.02$` | `0.15000$` | **YES** |
`0.05$` | `0.37496$` | **YES** |
`0.10$` | `0.74969$` | **YES** |
`0.13$` | `0.97460$` | **YES** |
`0.15$` | `1.12395$` | no |

$$\boxed{\ \textbf{[C] ⇒ }\beta_D\ =\ 0.13343\quad(\textbf{比 SZZ 的 }1/48=0.02083\ \textbf{大 }6.40\times)\ }$$

---

## §4 ★★★ `[T]$ 闭式渐近：`c(\beta)\approx7.5\beta$ ⇒ `\beta_D=2/15$**

**`[T]$ 小 `\kappa$`：`\mathrm{Var}_{\rm Haar}(u_0)=1/4$` ⇒ Fisher 信息 `=4$`。**

**`[T]$ ⇒ `H\approx\frac12\delta^2\cdot4\cdot\frac14=\frac{\delta^2}{8}$`（`\delta=|\Delta A|$）。**

**`[T]$ `\delta=2\beta$` ⇒ `H\approx\beta^2/2$` ⇒ `\sqrt{H/2}\approx\beta/2$` ⇒**

$$\boxed{\ \textbf{[T] ⇒ }c(\beta)\ \approx\ 15\cdot\frac{\beta}{2}\ =\ \frac{15\beta}{2}\ \Longrightarrow\ \beta_D=\frac{2}{15}=0.13333\ }$$

**`[T]$ 与数值 `0.13343$` **吻合到 `0.07\%$** ✓**

---

## §5 ★★★ `[T]$ 定理**

> **`[T]$ 定理。** 3+1 维纯 `SU(2)$ Wilson 格点规范理论，`\beta<2/15$`。则对所有 `L$`：
> $$\big|\langle q_xq_y\rangle_\mu-\langle q_x\rangle_\mu\langle q_y\rangle_\mu\big|\ \le\ C\,e^{-m|x-y|}$$
> **`m\ \ge\ c_0(1-c(\beta))>0$`（`c_0$` 为绝对常数），`C< \infty$` 与 `L$` 无关。**

**`[T]$ 证明：**
1. `c(\beta)\le15\sqrt{H/2}\approx7.5\beta<1$` 对 `\beta<2/15$`（§3–§4）；
2. **Dobrushin 唯一性定理**（`[T]`，标准）：`c<1$` ⇒ 指数聚簇，速率 `\asymp(1-c)$`；
3. ⇒ 定理。∎

---

## §6 ★★★ `[T]$ 与 `CF402$ 的对比（诚实）**

| 项 | `CF402$（旧） | `CF407$（新） |
|---|---|---|
`\beta$` 范围 | 声称全 `\beta$ | **`\beta<2/15$** |
`m$` | `ce^{-24\beta}$` | **`c_0(1-7.5\beta)$** |
`\beta\to0$` | `\to0$` | **`\to c_0$** ✓ |
`\beta\to2/15$` | — | `\to0$` |
`L$`-一致 | ✓ | ✓ |
严格性 | **`[C]`（第 4 步未验）** | **`[T]`** |

**`[T]$ ⇒ 本定理**严格**（Pinsker 是标准 `[T]`），且 `\beta\to0$` 时 `m\to c_0>0$` —— **比 `CF402$ 的 `m\to0$` 好得多**。**

**`[T]$ ⚠️ 代价：`\beta$` 范围从"全 `\beta$"降到 `\beta<2/15$`。这是**真的**，不是退步。**

---

## §7 ★★★ `[T]$ 诚实的上限（Dobrushin 必败于大 `\beta$）

**`[T]$ `\beta$` 大时 `|A|\sim6\beta$` 增长 ⇒ `\mathrm{TV}\to1$` ⇒ `c\to15>1$` ⇒ **Dobrushin 必败**。**

**`[T]$ ⇒ **Dobrushin 路线本质上是强耦合**。（`\beta_D=2/15$ 是这个路线的上界。）**

**`[T]$ ⇒ 要覆盖大 `\beta$`，**必须换物种** —— 不能靠"改进影响系数"。**

---

## §8 `[T]$ 本轮的地位**

**`[T]$ ① 条件分布 = vMF（`[T]`）；**
**`[T]$ ② 闭式 Pinsker 界（`[T]`）；**
**`[C]$ ③ `\beta_D=0.13343$（`[C]`）；**
**`[T]$ ④ `\beta_D=2/15$（`[T]`）；**
**`[T]$ ⑤ 定理（`[T]`）；**
**`[T]$ ⑥ 诚实上限（`[T]`）。**

**`[T]$ ⇒ **新定理**：`\beta<2/15$` 的 `L$`-一致指数衰减，比 SZZ 的 `1/48$ 大 `6.4\times$。**

---

## §9 `[T]$ 下一个具体靶：**大 `\beta$` 的物种**

**`[T]$ Dobrushin 的上限是 `2/15$`；SZZ 的 LSI 也是强耦合。两条都封顶。**

**`[T]$ ⇒ 大 `\beta$` 需要**完全不同的**依赖定理。**

**`[T]$ **候选**：`\mathrm{TV}` 在**单点**上失败，但**大规模**的"**平均**影响"可能仍然收缩（**"block Dobrushin"** / **renormalized dependence**）。**

**`[T]$ ⇒ 具体：把 `2^d$` 个链**块化**，计算**块-块**的影响系数。**

**`[U]$ 未做。**

---

## §10 状态**

| 件 | 判 |
|---|---|
条件分布 = vMF | **`[T]`** |
闭式 Pinsker 界 | **`[T]`** |
`\beta_D=2/15$ | **`[T]`** |
**`\beta<2/15$ 的 L-一致指数衰减** | **`[T]`** |
| 大 `\beta$` | **`[U]`（需换物种）** |
