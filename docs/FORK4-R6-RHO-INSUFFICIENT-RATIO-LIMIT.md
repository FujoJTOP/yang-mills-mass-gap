# 分叉4 · 第 6 轮：**`\rho(T)\lt1$` 是必要**不**充分** —— GAP-2 的真形式是 `(1-\rho(T_a))/a$` 的**有限非零极限**

> 分叉4（goal `goal-433d8102`）。第 5 轮给出 GAP-2 ⟺ `\rho(T)\lt1$`。
> **本轮对照分叉2 的最终交付（`THEOREM-MODEL-CLASS-CLOSURE.md`）做精确对齐，发现第 5 轮的表述需要一个**必要精化**：`\rho\lt1$` 不够，必须是**极限值**对。**

---

## §1 对齐：分叉2 的二分 vs 我的三分法（`[T]$`，双向核对）

### 1.1 分叉2 的定理 1（`[T]$`，`THEOREM-MODEL-CLASS-CLOSURE.md` §1）

$$\begin{aligned}
\textbf{(A)}\ v_1\gt v_2\ \text{简单}:\quad & m_{\rm lattice}=\beta(v_1-v_2)+O(1)\ \to\ \infty\\
\textbf{(B)}\ v_1\ \text{重数}\ d\ge2:\quad & m_{\rm lattice}=\frac{\sigma_{(2)}-\sigma_{(1)}}{2\beta}+O(\beta^{-2})\ \to\ 0
\end{aligned}$$

### 1.2 用我的三分法（`FORK4-R1` 定理 6）翻译这两支

$$\boxed{\ \begin{aligned}
\textbf{(A)}:\quad & m_{\rm lattice}/a\ \to\ \infty\quad(\textbf{平凡 / 紫外主导})\\
\textbf{(B)}:\quad & m_{\rm lattice}/a\ \propto\ \frac{1}{\beta a}\ \to\ \infty\quad(\textbf{也平凡};\ \textbf{因 }1/a\sim e^{\beta/(8b_0)}\ \textbf{指数发散})
\end{aligned}\ }$$

**⇒ **分叉2 的二分两支**都**落在我的三分法的**第三支**（`m_{\rm lattice}/a\to\infty$`、平凡）—— 没有一支落在 Clay 的中间支。**
**⇒ 这与分叉2 §4 的独立结论一致（四条机制全给错数量级），且与分叉2 §5 对我窗口的引用一致（`c_d\ne c_{\rm req}$`）。**

$$\boxed{\ \textbf{两条独立路线（分叉2 的机制枚举 \& 分叉4 的窗口）结论一致：}M_fKM_f\ \textbf{类给不出 GAP-2}\ }$$

**⚠️ 注意 (B) 支的忠实描述：`m_{\rm lattice}\to0$` 看起来「有隙」，但由**定理 7**（`FORK4-R1`）幂律下界是致命的 —— `m\sim c/\beta$` 使 `m_{\rm phys}=m/a\to\infty$`，**平凡**。这正是分叉2 §4 表里 (B) 型机制标「平凡」的原因。**

---

## §2 **第 5 轮表述的必要精化**（`[T]$，本轮实质）

### 2.1 问题

**第 5 轮定理 14 写「GAP-2 ⟺ `\rho(T)\lt1$`」。**
**但由 §1.2，(A) 支**也有** `\rho(T)\lt1$`（因 `m\to\infty$` ⇒ `\rho=e^{-m}\to0$`）—— 而 (A) 支是**平凡**的，不是 Clay。**

**⇒ `\rho(T)\lt1$` **必要但不充分**。**

### 2.2 定理 15（精化形式，`[T]$`）

**设 `T_a$` 是格距 `a$` 处的转移矩阵（归一化 `t_1=1$`），`\rho(T_a)=\|(1-P)T_a(1-P)\|$、`m_{\rm lattice}(a)=-\ln\rho(T_a)$。则**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \exists\,C\in(0,\infty):\quad \lim_{a\to0}\frac{1-\rho(T_a)}{a}\ =\ C\ }$$

**证明：`1-\rho=-\ln\rho+O((-\ln\rho)^2)=m_{\rm lattice}+O(m^2)$；`m_{\rm lattice}/a\to C$ ⇒ `(1-\rho)/a\to C$ ✓**
**反之 `(1-\rho)/a\to C$ ⇒ `m_{\rm lattice}/a\to C$ ✓（因 `m=-\ln\rho\sim1-\rho$ 当 `\rho\to1$`）。**`\blacksquare$`

### 2.3 三分法在 `\rho$` 语言里的精确形式

$$\boxed{\ \begin{cases}
\dfrac{1-\rho(T_a)}{a}\ \to\ 0 & \textbf{无质量隙}\quad(\rho\to1\ \text{太快})\\[6pt]
\dfrac{1-\rho(T_a)}{a}\ \to\ C\in(0,\infty) & \textbf{Clay}\\[6pt]
\dfrac{1-\rho(T_a)}{a}\ \to\ \infty & \textbf{平凡}\quad(\rho\to0\ \text{或过快})
\end{cases}\ }$$

**⇒ **GAP-2 的最终形式是一条**比值极限**，不是一条不等式。**`

---

## §3 为什么这条精化**不是**文字游戏（`[T]$`）

**第 5 轮如果只要求 `\rho\lt1$`，那么：**

| 模型/支 | `\rho(T_a)` | `(1-\rho)/a$` | `\rho\lt1$? | GAP-2? |
|---|---|---|---|---|
**分叉2 (A) 支** | `e^{-\beta(v_1-v_2)}\to0$` | `\to\infty$` | **✓** | **✗** |
**分叉2 (B) 支** | `e^{-c/\beta}\to1$` | `\to\infty$` | **✓（`\to1$` 但 `\lt1$）** | **✗** |
**无质量自由场** | `=1$`（谱连续到 0） | `\to0$` | **✗** | **✗** |
**Clay 目标** | `1-Ca+o(a)$` | `\to C$` | **✓** | **✓** |

**⇒ 三行都是 `\rho\le1$` 附近的**不同行为**，只有「`(1-\rho)/a$` 有限非零」是 Clay。**
**⇒ 第 5 轮的表述会把 (A) 支误判为「满足 GAP-2」—— 这是必须修掉的。**

---

## §4 与分叉2 §5 的**双向自洽**（`[T]$`，确认无冲突）

**分叉2 §5 引用我的窗口：`c_{\rm req}=1/(8b_0)$` 精确；`c\lt c_{\rm req}$` 时与非平凡性矛盾。**
**我在本节 §1.2 用分叉2 的二分反推：两支都给 `m_{\rm lattice}/a\to\infty$`（平凡）。**

**⇒ 两条路线**互相印证**，且都指向同一结论：**

$$\boxed{\ c_d\ \textbf{必须精确等于}\ c_{\rm req}=\frac{6\pi^2}{11N}=\frac{1}{8b_0}\ }$$

**⇒ 这不是巧合：`c_{\rm req}=1/(8b_0)$ 与 `a(\beta)$` 的指数率**同源**（都来自一圈 β-函数）。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 分叉2 二分 ↔ 分叉4 三分翻译（两支都平凡）** | **`[T]$`** |
**§1 两条独立路线一致** | **`[T]$`** |
**§2.2 定理 15（GAP-2 ⟺ `(1-\rho(T_a))/a\to C\in(0,\infty)$`）** | **`[T]$`** |
**§2 第 5 轮表述「`\rho\lt1$`」**必要不充分**，已精化** | **`[T]$`（自我更正） |
**§3 精化的必要性（四行对照表）** | **`[T]$`** |
**§4 与分叉2 §5 双向自洽** | **`[T]$`** |
**`(1-\rho)/a\to C$ 本身** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §6 下一手

**由 §2.3，GAP-2 是**一个比值极限**。要证它，需要：**

1. **`\rho(T_a)$` 的上界**（`1-\rho\gtrsim Ca$`，给 `\liminf\ge C$`）；
2. **`\rho(T_a)$` 的下界**（`1-\rho\lesssim C'a$`，给 `\limsup\le C'`）。

**⇒ 第 5 轮 §6 的「`\rho(T^2)$` 路线」仍然适用（`\rho(T^2)=\rho(T)^2$ ⇒ 两步给两倍隙），但它只解决**归一化**，不解决**界**。**

**⇒ 下一轮：把 `\rho(T_a)^2=\rho(T_a^2)$` 与**局域核**结合 —— `T^2$` 的核是两步传播子，在格点上**显式可写**（plaquette 权重的卷积）。检查能否从核的正性/衰减直接读出 `1-\rho\gtrsim Ca$`。**

**⚠️ 这是弱耦合端的问题；本项目的有限轮次内**不声称**能做完。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \lim_{a\to0}\frac{1-\rho(T_a)}{a}\ \in\ (0,\infty)\qquad(\textbf{比值极限，不是不等式})}$$

$$\boxed{\ \textbf{分叉2 的二分两支都给 } m_{\rm lattice}/a\to\infty\ (\textbf{平凡});\quad \textbf{两路线一致：}c_d=c_{\rm req}=\frac{6\pi^2}{11N}=\frac{1}{8b_0}}$$

**⇒ 本轮做了两件事：**
1. **把第 5 轮的 `\rho\lt1$` 精化为**比值极限**（否则分叉2 的 (A) 支会被误判为满足 GAP-2）—— 一条**自我更正**；
2. **与分叉2 的最终交付做双向对齐**，确认两条独立路线给出同一个 `c_{\rm req}=1/(8b_0)$`，且 `M_fKM_f$` 类两支都平凡。

$$\boxed{\ \text{Clay 未证。下一手 = } \rho(T_a^2)\ \text{的局域核显式形式，看能否读出 } 1-\rho\gtrsim Ca\ \text{的下界。}\ }$$
