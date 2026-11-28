# 分叉4 · 第 36 轮：**`{\rm Var}(q)$` 路线** —— `[T]$` 恒等式 + `[C]$` 启发式被**数值否证**（`m\ge2{\rm Var}(q)$` 不成立）

> 分叉4（goal `goal-433d8102`）。本轮试一条**新**的下界路线：用 plaquette 方差 `{\rm Var}(q)=\Gamma(0)$` 直接控制 `m$`。
> **结果：拿到一组 `[T]$` 恒等式；但由此推 `m$` 下界的启发式被**自己**的数值否证。**

---

## §1 `[T]$` 恒等式（`{\rm Var}(q)$` 与 `\chi_L$` 的精确关系）

**由 L1（`\Gamma(k)=\int e^{-ks}d\nu$`、`\nu\ge0$`）与 L2′（`\Gamma(k)=\Gamma(0)e^{-a_k$`、`a_k=\sum_{j\le k}m_{\rm eff}(j)$`）：**

$$\boxed{\ \chi_L\ =\ \sum_{k\in\mathbb Z}\Gamma(k)\ =\ \Gamma(0)\Big(1+2\sum_{k\ge1}e^{-a_k}\Big),\qquad \Gamma(0)={\rm Var}(q)=\langle q^2\rangle-\langle q\rangle^2\ }$$

**⇒ 三条 `[T]$` 推论：**

$$\textbf{(i)}\ \chi_L\ \ge\ \Gamma(0);\qquad \textbf{(ii)}\ \chi_L-\Gamma(0)\ =\ 2\sum_{k\ge1}\Gamma(k)\ \ge\ 2\Gamma(1)\ =\ 2\Gamma(0)e^{-m_{\rm eff}(1)};\qquad \textbf{(iii)}\ \Gamma(0)\ \le\ \chi_L\ \le\ 1$$

**（(iii) 右端用 `\chi_L\le1$`，即第 312 轮求和规则 `\int_0^\infty\chi_Ld\beta=1$` 的配套结论 `[T]$`。）**

---

## §2 `[C]$` 启发式：**被数值否证**

### 2.1 想法

**若 `\Gamma(k)$` 近似**单指数**（`e^{-a_k}\approx\rho^k$`、`\rho=e^{-m}$`），则**

$$\chi_L-\Gamma(0)\ \approx\ 2\Gamma(0)\frac{\rho}{1-\rho}\quad\Longrightarrow\quad 1-\rho\ \approx\ \frac{2{\rm Var}(q)}{\chi_L-{\rm Var}(q)}$$

**⇒ 若再假设 `\chi_L-{\rm Var}(q)\le1$`，得**

$$\boxed{\ m\ =\ -\ln\rho\ \approx\ 1-\rho\ \ge\ 2\,{\rm Var}(q)\qquad(\textbf{启发式下界})}$$

### 2.2 **数值否证**（`[T]$`，`research/fork4/_var_vs_m.py`）

$$\boxed{\ m\ \ge\ 2{\rm Var}(q)\ \textbf{是错的}}$$

**反例（单点测度 `\delta_{1.5}$`）**：`m=1.5$`、`{\rm Var}(q)=\Gamma(0)=1$` ⇒ `2{\rm Var}=2\gt m=1.5$` ✗

| 测度 | `m$` | `{\rm Var}(q)$` | `\chi_L$` | `2{\rm Var}/(\chi_L-{\rm Var})$` | 比值 |
|---|---|---|---|---|---|
`\delta_{1.5}$` | `1.500$` | `1.000$` | **`1.5744$`** | `3.4817$` | `2.32$` |
`\{0.2,2.0\}$` | `0.200$` | `1.000$` | `5.6732$` | `0.42797$` | `2.14$` |
`\{1.0,1.001\}$` | `1.000$` | `1.000$` | `2.1630$` | `1.7196$` | `1.72$` |
`\{0.5,0.9\}$` | `0.500$` | `1.000$` | `3.2266$` | `0.89823$` | `1.80$` |
`\{0.3,1.1,2.5\}$` | `0.300$` | `1.000$` | `4.1934$` | `0.62628$` | `2.09$` |
`{\rm Unif}[0.8,2.4]$` | `0.800$` | `1.000$` | `1.6269$` | `3.1902$` | `3.99$` |

**⇒ 启发式量 `2{\rm Var}/(\chi_L-{\rm Var})$` 在**所有** 6 个测度上**大于** `m$`（比值 `1.72$`–`3.99$`）。**

**⇒ 它至多是一个**上界**的候选（`m\lesssim \text{启发式}$`），**不是下界**。**

**⚠️ 且 `\delta_{1.5}$` 的 `\chi_L=1.5744\gt1$` —— 这提醒：`\chi_L\le1$` 是**格点规范理论**的结论（第 312 轮），**不是任意谱测度**的结论。§1(iii) 的右端只在 YM 上成立。**

---

## §3 结论（`[T]$` 结构 + `[C]$ 撤回）

| 件 | 判 |
|---|---|
**§1 恒等式 `\chi_L=\Gamma(0)(1+2\sum_{k\ge1}e^{-a_k})$** | **`[T]$`** |
**§1(i)(ii)（`\chi_L\ge\Gamma(0)$`、`\chi_L-\Gamma(0)\ge2\Gamma(1)$）** | **`[T]$`** |
**§1(iii) 左端 `\Gamma(0)\le\chi_L$** | **`[T]$`** |
**§1(iii) 右端 `\chi_L\le1$`（仅 YM）** | **`[T]$`（第 312 轮）** |
**§2.1 启发式 `m\approx2{\rm Var}/(\chi_L-{\rm Var})$** | **`[C]$` → **撤回**（§2.2 否证）** |
**§2.2 `m\ge2{\rm Var}(q)$** | **`[NG]$`（反例 `\delta_{1.5}$`）** |
**`{\rm Var}(q)$` 路线给下界** | **`[NG]$`（本条路线的出口）** |

$$\boxed{\ \textbf{⇒ }{\rm Var}(q)\ \textbf{路线加入「只给上界」的清单（与 L3、R3 的 } \chi_{\rm static}\ \textbf{界、R20 的修正界同类）}\ }$$

---

## §4 与 `{\rm Var}(q)$` 标度的关系（`[C]$`，留给格点数值）

**两条候选标度：**

| 来源 | `{\rm Var}(q)$` | 与 GAP-2 的关系 |
|---|---|---|
**RG（`q\sim a^4F^2$` ⇒ `{\rm Var}(q)\sim a^8\Lambda^8$`）** | `a^8$` | `2{\rm Var}\sim a^8\ll a$` ⇒ 若它是下界则太弱、不冲突 |
**朴素 Gaussian（`\beta^{-2}$`）** | `\beta^{-2}$` | `2{\rm Var}\gg a$` ⇒ 若是**下界**会与 GAP-2 冲突 |

**⇒ 因为 §2.2 已证它**不是下界**，这个冲突**不存在** —— 两条候选标度都与 GAP-2 相容。**

**⚠️ `{\rm Var}(q)$` 的实际标度属**格点数值**（主对话/分叉1 地盘），本轮**不碰**。**

---

## §5 下一手

**由 §3，`{\rm Var}(q)$` 路线判 `[NG]$`（只给上界）。**

**⇒ 这是**第 7 类**被定量排除的路线（前六类见 R12 §3：幂律界、变分、有限 `k$`、`\chi_L $` 求和规则、Cheeger、弦张力）。**

**⇒ 六类 + `{\rm Var}(q)$ 类，共七类。** 需要的仍是 `c_{\rm req}=1/(8b_0)$ 的非半经典机制。**

**⇒ 下一轮：把第 7 类同步进 R12 §3 的表与 R14 的 §3。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \chi_L=\Gamma(0)\Big(1+2\sum_{k\ge1}e^{-a_k}\Big),\quad \Gamma(0)={\rm Var}(q);\qquad \Gamma(0)\le\chi_L,\quad \chi_L-\Gamma(0)\ge2\Gamma(1)\ }$$

$$\boxed{\ \textbf{但 } m\ge2{\rm Var}(q)\ \textbf{是错的}（\delta_{1.5}: m=1.5\lt2=2{\rm Var}）\qquad\Longrightarrow\ {\rm Var}(q)\ \textbf{路线判 }[NG]\ }$$

**⇒ 本轮试了一条新下界路线（`{\rm Var}(q)$`），拿到 `[T]$` 恒等式，但**启发式下界被自己的数值否证** —— 该路线只给上界，加入第 7 类。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
