# 分叉4 · 第 40 轮：**`(I3f)` 的**极限次序**必须写死** —— `L\to\infty$` 先、`a\to0$` 后；两序**不可交换**

> 分叉4（goal `goal-433d8102`）。R38 §3.1 说「`(I3f)$` 体积无关」——本轮把这句话变成**精确的极限次序**，并给出不可交换的 `[T]$` 证据。

---

## §1 定理 34（`[T]$）：`(I3f)$` 的正确次序

### 1.1 精确陈述

**记 `m_{\rm lattice}(a,L)$` 为环面 `(a\mathbb Z/L)^4$` 上的格点质量隙。**

$$\boxed{\ \textbf{(I3f)}:\quad \lim_{a\to0}\ \frac{1}{a}\ \Big[\lim_{L\to\infty}m_{\rm lattice}(a,L)\Big]\ =\ C\in(0,\infty)\ }$$

**等价（R17 的形式 (f)）：**

$$\lim_{a\to0}\ \frac{\lim_{L\to\infty}m_{\rm lattice}(a,L)}{\lim_{L\to\infty}\sqrt{\sigma_{\rm lattice}(a,L)}}\ =\ C'\in(0,\infty)$$

**⚠️ 注意：内层是 `L\to\infty$`（热力学极限），外层是 `a\to0$`（连续极限）。**

### 1.2 **两序不可交换**（`[T]$`）

**玩具模型 `m(a,L)=a+1/L$`（质量隙 = `a$` + 有限尺寸修正）：**

| 次序 | 结果 |
|---|---|
**`\lim_{a\to0}\lim_{L\to\infty}$** | `\lim_{a\to0}a/a=\mathbf{1}$` ✓ |
**`\lim_{L\to\infty}\lim_{a\to0}$** | `\lim_{L\to\infty}(1/L)=\mathbf{0}$` ✗ |

**`[T]$` 数值（`research/fork4/_limit_order.py`）：正确序给 `1.000000$`（`a=10^{-1},10^{-2},10^{-3}$` 全部）；错序给 `1/L$` 并 `\to0$`。**

$$\boxed{\ \lim_{a\to0}\lim_{L\to\infty}\ \ne\ \lim_{L\to\infty}\lim_{a\to0}\ }$$

**⇒ 错序**永远得不到连续极限**（`a\to0$` 在固定 `L$` 上做完，剩下的是 `1/L$`，`L\to\infty$` 时归零 —— 那是「先连续后热力学」的错误顺序，物理上无意义）。**

### 1.3 比值形式在**正确**次序下是安全的（`[T]$`）

**若 `m(a,L)\to m(a)$`、`\sigma_{\rm lattice}(a,L)\to\sigma_{\rm lattice}(a)\gt0$`（`L\to\infty$`），则**

$$\frac{m(a,L)}{\sqrt{\sigma_{\rm lattice}(a,L)}}\ \longrightarrow\ \frac{m(a)}{\sqrt{\sigma_{\rm lattice}(a)}}\qquad(L\to\infty)$$

**⇒ 「先取比的极限」与「先取各自的极限再取比」相同（分母非零时）。**

**⇒ 所以 `m/\sqrt\sigma$` 的写法**不引入**新的次序歧义；歧义只在**外层** `a\to0$` 那一步。**

---

## §2 为什么这条重要（`[T]$`）

**若把 `(I3f)$` 写成 `\lim_{a\to0}m/a$` 而**不写** `L\to\infty$`，则：**

1. **有限 `L$` 时 `m(a,L)$` 有体积修正 `\sim1/L$`（甚至 `\sim e^{-mL}$`）⇒ `m/a$` 可能 `\to\infty$` 或 `\to0$`，取决于修正的符号与标度；**
2. **分叉2 的 `(C2)$` 里「沿 `a\downarrow0$` 一致」**已经隐含**了 `L\to\infty$` 先（因为 `\lambda_{\min}(O)$` 是无穷体积量）；**
3. **⇒ 我的 `(I3f)$` 与分叉2 的 `(C2)$` 在次序上**一致**，本轮只是把它写显。**

---

## §3 全局**零模式**的提醒（`[T]$` 结构）

**在有限体积 `L^4$` 上，转移矩阵的最低激发可能是**平移零模式**（`E\sim1/L^2$`，`\sim2\pi/L$` 的动量），**不是** `m$`。**

**⇒ 有限体积的 `m_{\rm lattice}(a,L)$` 实际是 `\min(m(a),\,c/L)$`-型。**

**⇒ `L\to\infty$` 后才是真正的 `m(a)$` ✓**

**⇒ 这**加强**了 §1.1 的次序要求：**不在 `L\to\infty$` 之后取值，测到的可能只是 `1/L$` 的动量模式，与质量隙无关。**

**⚠️ 这也是 R4 的 L2/L3 在**有限体积**上的一个隐含前提：`\Gamma(k)$` 必须是**无穷体积**的关联函数。若用有限体积数据，`m_{\rm eff}(k)$` 在 `k\gtrsim L$` 时会被动量模式污染。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 `(I3f)$` 的精确次序（`L\to\infty$` 先）** | **`[T]$`** |
**§1.2 两序不可交换（玩具例 `1$` vs `0$`）** | **`[T]$`** |
**§1.3 比值形式在正确次序下安全** | **`[T]$`** |
**§2 与分叉2 `(C2)$` 的次序一致** | **`[T]$`（结构）** |
**§3 有限体积的平移零模式（`\sim1/L$`）** | **`[T]$`（结构）** |
**§3 L2/L3 需无穷体积关联函数** | **`[T]$`（前提澄清）** |
**(I1)、(I3f)** | **`[U]$`** |

---

## §5 下一手

**由 §3，L2/L3 的前提（无穷体积关联函数）现在写明。**

**⇒ 下一轮：把 §3 的提醒补进 `FORK4-R14` 的 L2 条目（「`\Gamma(k)$` 须为 `L\to\infty$` 后的量」），并把 §1.1 的精确次序补进 L4/L10。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{(I3f)}:\quad \lim_{a\to0}\frac1a\Big[\lim_{L\to\infty}m_{\rm lattice}(a,L)\Big]\in(0,\infty);\qquad \lim_{a\to0}\lim_{L\to\infty}\ \ne\ \lim_{L\to\infty}\lim_{a\to0}\ }$$

$$\boxed{\ \textbf{有限体积的最低激发可能是平移零模式 }(\sim1/L)\ \Longrightarrow\ \textbf{必须 }L\to\infty\ \textbf{先}\ }$$

**⇒ 本轮把 `(I3f)$` 的**极限次序**写死，并给出不可交换的 `[T]$` 证据；同时提醒 L2/L3 的 `\Gamma(k)$` 必须是无穷体积量。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
