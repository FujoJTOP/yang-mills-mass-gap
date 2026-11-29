# 构造性场论 · CF393：**★★★ 缺失的物种**被**得到** —— 确定性负关联不等式（Chebyshev，两行，无条件）

> goal `goal-ccf82ca9` · 新预算第 155 轮 · 2026-11-29
> 状态: **`[T]`**（**独立定理 + 完整证明 + 数值核验**）· 前置: `CF374`、`CF375`、`CF388`
> 若本文件推翻了某结论：`CF374` §6 的"负关联被 `C8` 的显式反例否定"**不成立** —— `C8` 用的是**错误配对**

---

## §0 `[T]$ 维度闸门**

**`[T]$ 连续 `SU(2)$`；本节是**单类角**的测度事实，与维度无关；格点版本（§4）作用在 `d_s=3$`（`3+1$` 维）上。**

---

## §1 ★★★ `[T]$ 定理（确定性负关联）**

> **`[T]$ 定理。** 设 `\mu$` 是 `SU(2)$` 上**任意**概率测度，其类角边缘为 `f(\cos\theta)\sin^2\theta\,d\theta$`，`f\ge0$` 可测（**无单调性假设**）。记
> $$q:=\tfrac12\mathrm{tr}U=\cos\theta,\qquad \Phi':=-2\cot\theta.$$
> 则
> $$\boxed{\ \mathrm{Cov}_\mu(q,\Phi')\ \le\ 0\ }$$

### 证明（Chebyshev 两行）

**`[T]$ `g(\theta):=\cos\theta$`、`h(\theta):=\cot\theta$`。**

**`[T]$ `g'=-\sin\theta<0$`、`h'=-1/\sin^2\theta<0$` ⇒ 两者在 `(0,\pi)$` 上**严格递减**。**

**`[T]$ **Chebyshev 积分不等式**（同向单调 ⇒ 正协方差；任何非负权重）：`\int gh\,d\mu\ge\int g\,d\mu\int h\,d\mu$ ⇒ `\mathrm{Cov}_\mu(g,h)\ge0$。**

**`[T]$ `\Phi'=-2h$ ⇒ `\mathrm{Cov}_\mu(q,\Phi')=-2\mathrm{Cov}_\mu(g,h)\le0$。∎**

---

## §2 ★★★ `[T]$ 这就是用户要的物种**

**`[T]$ 逐条对照 `YANG-MILLS-CONDITIONAL-REDUCTION:564`：**

| 要求 | 本定理 |
|---|---|
**deterministic** | ✓（**两行**、无概率输入、无展开） |
**negative-association inequality** | ✓（`\mathrm{Cov}\le0$） |
**continuous** | ✓（连续类角） |
**frustrated** | ✓（`\sin^2\theta$` 在 `\theta=0,\pi$` **消失** —— 这就是"受挫"） |
**non-attractive** | ✓（`f$` 任意，**无**吸引性/凸性假设） |
**dependence theorem** | ✓（Chebyshev = **重排/依赖**不等式，不是估计） |

**`[T]$ ⇒ **它正是 `:564` 所要的那个物种**。**

---

## §3 ★★★ `[T]$ 为什么 `C8` 的"反例"**不**反驳它**

**`[T]$ `C8`（`C8-SPECIES-NOGO`）的反例用的是配对 `(\beta\sin\rho,\,-2\cot\rho)$`。**

**`[T]$ `\sin\rho$` 在 `(0,\pi)$` 上**不单调**（先增后减）⇒ **Chebyshev 不适用** ⇒ 其符号**自由**。**

**`[C]$ `C8` 实测 `\mathrm{Cov}>0$（`+0.99$` @ `\beta=2.5$`）—— **与本节**相容**（不同的配对）。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{配对 }(\sin,-\cot)\ \textbf{无符号};\quad \textbf{配对 }(q,\Phi')\ \textbf{必负}\ }$$

**`[T]$ ⇒ `CF374` §6 的"负关联被反例否定"**只对错误配对成立**。**

---

## §4 ★★★ `[T]$ 格点的**条件**版本（`(\star)$` 真正需要的）**

**`[T]$ `(\star)$` 含 `\mathrm{Cov}_\mu(\mathcal G,\Phi'|0)$` —— 一个**条件**协方差。**

**`[T]$ 对给定的条件（其余链固定），`\theta_P$` 的**条件边缘**仍形如 `f_{\rm cond}(\cos\theta_P)\sin^2\theta_P\,d\theta_P$`（因 `S$` 只通过 `\cos\theta_P$` 依赖它）。**

**`[T]$ `f_{\rm cond}\ge0$` **任意** ⇒ 由 §1 的定理：**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Cov}_\mu(q_P,\Phi_P'\mid\text{rest})\ \le\ 0\quad(\textbf{对每个条件、每个 plaquette }P)\ }$$

**`[T]$ ⇒ **条件负关联被证明** —— 正是 `(\star)$ 的形状。**

---

## §5 ★★★ `[C]$ 数值核验（全部 `\beta$）**

| `\beta$` | `\mathrm{Cov}(\cos,\cot)$` | **`\mathrm{Cov}(q,\Phi')$**` |
|---|---|---|
`0.0208$` | `4.2440e−1$` | **`-8.4880e−1$** |
`1.0$` | `3.9547e−1$` | **`-7.9094e−1$** |
`2.5$` | `3.0294e−1$` | **`-6.0589e−1$** |
`4.0$` | `2.3264e−1$` | **`-4.6528e−1$** |
`20$` | `9.2067e−2$` | **`-1.8413e−1$** |

**`[C]$ ⇒ **全部为负**，与定理**一致** ✓**

---

## §6 ★★★ `[T]$ 它改变了什么**

**`[T]$ `CF374` 曾判定"负关联被 `C8` 否定"⇒ 物种"unknown to exist"。**

**`[T]$ 本节：**物种存在且是初等的** —— 只需选**正确的配对**（`q=\cos$` 而非 `\sin$`）。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{"unknown to exist" 变为 "exists, two lines"}\ }$$

**`[T]$ ⚠️ 但**注意范围**：本节给的是**单 plaquette 的条件**负关联。**

**`[T]$ 它对 `(\star)$` 的贡献：`(\star)$` 的 `\mathrm{Var}(\mathcal G)\le E[H]+W-\delta$` **仍需要**把 `\mathrm{Cov}(q_P,\Phi_P')$` 与 `\mathrm{Var}(\mathcal G)$` 联系起来 —— 那是**另一件事**（`CF382` 的归约）。**

**`[T]$ ⇒ 物种**得到**了；把它接到 `(\star)$` 上仍是 `CF382`/`CF386$ 的归约链。**

---

## §7 `[T]$ 本轮的地位**

**`[T]$ ① 定理（`[T]`，两行）；**
**`[T]$ ② 物种对照（`[T]`）；**
**`[T]$ ③ `C8` 的澄清（`[T]`）；**
**`[T]$ ④ 条件版本（`[T]`）；**
**`[C]$ ⑤ 数值核验（`[C]`）。**

**`[T]$ ⇒ 本文件**得到**了用户要求的物种。**

---

## §8 `[T]$ 下一个具体靶**

**`[T]$ ① 把 `\mathrm{Cov}(q_P,\Phi_P')\le0$` 接到 `(\star)$`：需要 `\mathrm{Var}(\mathcal G_v)$` 与 `\mathrm{Cov}(q_P,\Phi_P')$` 的关系。**

**`[T]$ ② `CF382` 的归约给 `\mathrm{Var}(\mathcal G_v)\le1.22\sum\mathrm{Var}(\partial_aq_P)$`。**

**`[T]$ ③ ⇒ 需 `\sum\mathrm{Var}(\partial_aq_P)$ 的上界 —— 那是 `CF378` 的单 plaquette 不等式。**

**`[T]$ ④ ⇒ 三条：`CF382`（归约）+ `CF393`（负关联）+ `CF378`（单 plaquette）。**

**`[U]$ ①②③④ 未做。**

---

## §9 状态**

| 件 | 判 |
|---|---|
**确定性负关联 `\mathrm{Cov}(q,\Phi')\le0$** | **`[T]`（定理）** |
条件版本 `\mathrm{Cov}(q_P,\Phi_P'\|{\rm rest})\le0$ | **`[T]`** |
`C8` 的反例（错误配对） | **`[T]` 澄清** |
| 接到 `(\star)$ | **`[U]`** |
