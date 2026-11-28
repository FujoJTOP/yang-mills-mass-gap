# 分叉3 · 第 12 轮：**★ 更正 R10 + 大幅强化** —— `(H-rot)$` 的真条件是 `a^{2}c_{\rm art}(a)\to0$`，不是 `\sup\lvert c_{\rm art}\rvert\lt\infty$

> 分叉3（goal `goal-d3cebe0c`）。
> **本轮撤回 R10 定理 17 的界**（它的求和**对数发散**，界 vacuous），
> **并给出**正确且更强**的结论：`(H-rot)$` 只需要 `a^{2}c_{\rm art}(a)\to0$`，而这对**任何**对数型 running 都成立。**

---

## §1 **撤回**：R10 的 `S=\sum_k g(a_k)^{2}$` **发散**

### 1.1 我的错误

**R10 写：「`S=\sum_{k\ge1}g(a_0/2^{k})^{2}=8.5102718007$（收敛）」。**

**错了。**用单圈 `\beta$`-函数 `g(a_k)^{2}=\dfrac{1}{1+8b_0k\ln2}$`（`a_0=1/\Lambda$`、`g_0^2=1$`、`8b_0\ln2=0.257512$`）：**

$$\sum_{k=1}^{K}g(a_k)^{2}\ \sim\ \frac{\ln K}{8b_0\ln2}\ \xrightarrow[K\to\infty]{}\ \infty .$$

| `K$` | `\sum_{k\le K}g^2$` | `\ln K/(8b_0\ln2)$` | 比 |
|---|---|---|---|
`10$` | `4.606838$` | `8.941668$` | `0.515$` |
`10^{3}$` | `21.094854$` | `26.825004$` | `0.786$` |
`10^{6}$` | `47.902890$` | `53.650008$` | `0.893$` |
`10^{8}$` | `65.786209$` | `71.533344$` | `0.920$` |

**（R10 的 `8.51$` 只是把 `a$` 从 `1$` 折半到 `10^{-8}$` —— 约 27 项 —— 的和，不是极限。）**

$$\boxed{\ \textbf{⇒ R10 的界 } \lvert c_{\rm art}(a_0)\rvert e^{\lvert\kappa\rvert S}\ \textbf{是 vacuous}（S=\infty）\ }$$

**⇒ **定理 17 的界作废。**（定理 17 的**不等式结构**对，但界不可用。）

---

## §2 **正确的条件**：只需要 `a^{2}c_{\rm art}(a)\to0$`

### 2.1 关键观察（`[T]$`）

**回到 `(H-rot)$` 的原始形式（R8 §2.1）：**

$$\big\lvert S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\big\rvert\ =\ a^{2}\cdot c_{\rm art}(a)\cdot\big\lvert\langle\mathcal A,\text{matrix element}\rangle\big\rvert\ +\ O(a^{4})$$

**⇒ 需要的是**乘积** `a^{2}c_{\rm art}(a)\to0$`，**不是** `\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$。**

$$\boxed{\ \textbf{(H-rot)}\ \Longleftarrow\ a^{2}\,c_{\rm art}(a)\ \xrightarrow[a\to0]{}\ 0\ }$$

### 2.2 这比 R7/R10 的条件**弱得多**

| 条件 | 强度 |
|---|---|
`\sup_a\lvert c_{\rm art}\rvert\lt\infty$`（R7/R10） | **强**（要求有界） |
**`a^{2}c_{\rm art}(a)\to0$`（本轮）** | **弱**（允许 `c_{\rm art}$` 按幂增长，只要慢于 `a^{-2}$`） |

**⇒ `c_{\rm art}$` 即使**对数发散**也不影响 `(H-rot)$`。**

---

## §3 定理 19（`[T]$`）：对数型 running 下 `(H-rot)$` 成立

### 3.1 陈述

**设 `c_{\rm art}$` 的 `a$`-依赖由一步递推给出（R9）：**

$$c_{\rm art}(a_{k+1})=c_{\rm art}(a_k)\big(1+\kappa g(a_k)^{2}\big),\qquad a_k=a_0/2^{k}.$$

**则（用 `g(a_k)^2=\frac{1}{1+8b_0k\ln2}$）：**

$$\prod_{j=0}^{k-1}\big(1+\kappa g(a_j)^{2}\big)\ \sim\ k^{\,\kappa/(8b_0\ln2)} .$$

$$\boxed{\ c_{\rm art}(a_k)\ \sim\ c_{\rm art}(a_0)\,k^{\,\kappa/(8b_0\ln2)}\qquad(\textbf{只按 } \ln \textbf{ 的幂跑，不按幂律跑})}$$

**而 `a_k^{2}=a_0^{2}4^{-k}$，故**

$$\boxed{\ a_k^{2}c_{\rm art}(a_k)\ =\ a_0^{2}c_{\rm art}(a_0)\,4^{-k}\,k^{\,\kappa/(8b_0\ln2)}\ \xrightarrow[k\to\infty]{}\ 0\qquad(\forall\,\kappa\in\mathbb R) }$$

**⇒ `(H-rot)$` 对**任何**有限的 `\kappa$`（正、负、大、小）都成立。`\blacksquare$`**

### 3.2 数值核验（`[T]$`）

**`\kappa=\frac{\ln2}{8\pi^{2}}=0.0087788$`（R11），指数 `\kappa/(8b_0\ln2)=0.034091$`：**

| `k$` | `a_k^{2}=4^{-k}$` | `k^{0.034091}$` | `a_k^{2}c_{\rm art}/c_{\rm art}(a_0)$` |
|---|---|---|---|
`1$` | `2.500\times10^{-1}$` | `1.000000$` | `2.500\times10^{-1}$` |
`8$` | `1.526\times10^{-5}$` | `1.073463$` | `1.638\times10^{-5}$` |
`32$` | `5.421\times10^{-20}$` | `1.125413$` | `6.101\times10^{-20}$` |
`128$` | `8.636\times10^{-78}$` | `1.179877$` | `1.019\times10^{-77}$` |

**⇒ `a^{2}c_{\rm art}$` 以 `4^{-k}$` 下降，`k^{\rm 小指数}$` 完全追不上。**

### 3.3 **最坏情形**（`\kappa$` 负且大 100 倍）

| `\kappa$` | 指数 | `a^{2}c_{\rm art}$` @ `k=16/64/256$` |
|---|---|---|
`-0.0088$` | `-0.0342$` | `2.12\times10^{-10}$`、`2.55\times10^{-39}$`、`6.17\times10^{-155}$` |
`-0.0880$` | `-0.3417$` | `9.03\times10^{-11}$`、`7.09\times10^{-40}$`、`1.12\times10^{-155}$` |
`-0.8800$` | `-3.4173$` | `1.79\times10^{-14}$`、`1.98\times10^{-45}$`、`4.39\times10^{-163}$` |

$$\boxed{\ \textbf{即使 } \kappa=-0.88\ \textbf{（比实际大 }100\textbf{ 倍）},\ a^{2}c_{\rm art}\to0\ \textbf{仍成立}\ }$$

---

## §4 剩余缺口的**新（更弱）形式**

$$\boxed{\ \textbf{(H-rot)}\ \Longleftarrow\ c_{\rm art}(a)\ =\ O\big(a^{-2+\varepsilon}\big)\quad(\exists\varepsilon\gt0)\ }$$

**即：`c_{\rm art}$` 至多按**慢于 `a^{-2}$`** 的幂增长。**

**而我们知道：**

| 层次 | `c_{\rm art}$` | 判 |
|---|---|---|
**树级** | `-\frac1{12}$`（常数） | **`[T]$`** |
**单圈** | `-\frac1{12}+O(g^2)$` | `[C]$`（R11 的 `\kappa$` 符号未定，但**只进对数幂**） |
**对数 running** | `\sim k^{\kappa/(8b_0\ln2)}$`（`=\ln$` 的幂） | **`[T]$`（定理 19）** |
**非微扰** | 需 `e^{-c/g^2}$` 型（指数小） | **`[U]$`** |

**⇒ 要证的是：`c_{\rm art}$` 没有**幂律型**的非微扰增强。**
**⚠️ 这比 R7/R10 的 `\sup\lvert c_{\rm art}\rvert\lt\infty$` **弱一个数量级**。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 撤回 R10 定理 17 的界（`S$` 对数发散）** | **撤回** |
**§2.1 `(H-rot)\Longleftarrow a^2c_{\rm art}\to0$`** | **`[T]$`** |
**§3 定理 19（对数 running ⇒ `a^2c_{\rm art}\to0$`，对任何 `\kappa$`）** | **`[T]$`** |
**§3.2/3.3 数值（含最坏情形 `\kappa=-0.88$`）** | **`[T]$`** |
**§4 新缺口：`c_{\rm art}(a)=O(a^{-2+\varepsilon})$** | **`[U]$`** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §6 更正台账（分叉3 累计 8 条）

| 轮 | 更正 |
|---|---|
**R1** | 分叉2 的 OS1 `[T]$` → `[U]$` |
**R2** | 反例的 `\widehat C(p)=1/(p^{2}+\cdots)$` 反射正性不显然 → 换广义自由场 |
**R5** | 数值脚本漏 `a^{-2}$` 归一化 |
**R7** | 澄清 `c_{\rm art}$` 只在 `\beta\to\infty$` 端有定义 |
**R8** | 分母压成 `m^{4}$` 得 `O(a^{-2})$` → 改用 `\widehat p^{2}\ge p^{2}/\pi^{2}$` |
**R10** | 澄清 R9 的「RG 不变」实为维数论证 |
**R11** | 澄清 `\kappa=\ln2/(8\pi^{2})$` 是 sharp-cutoff 版 |
**R12（本轮）** | **撤回 R10 定理 17 的界**（`\sum_k g^2$` **对数发散**，`e^{\kappa S}$` vacuous）⇒ 换成 `a^2c_{\rm art}\to0$`（更弱、且成立） |

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{定理 19}:\ c_{\rm art}\ \textbf{只按 } \ln\ \textbf{的幂跑} \Longrightarrow a^{2}c_{\rm art}(a)\to0\ \textbf{对任何 } \kappa\in\mathbb R }$$

$$\boxed{\ \textbf{(H-rot)}\ \Longleftarrow\ c_{\rm art}(a)=O\big(a^{-2+\varepsilon}\big)\quad(\textbf{比 } \sup\lvert c_{\rm art}\rvert\lt\infty\ \textbf{弱一个数量级})}$$

**⇒ GAP-1 的剩余缺口**被本轮**大幅削弱**：从「`c_{\rm art}$` 有界」降到「`c_{\rm art}$` 至多慢于 `a^{-2}$` 的幂增长」。**
**⇒ 而对数型 running 的时代已证（定理 19）⇒ 缺的只是**幂律型非微扰增强不存在**。**

$$\boxed{\ \text{Clay 未证。下一手 = 排除 } c_{\rm art}\ \text{的幂律型非微扰增强。}\ }$$
