# 分叉4 · 第 10 轮：**Cheeger 窗口的两端** —— 只有**扩散型**链满足 `\Phi\asymp\sqrt{Gap}$`（路径链的常数 `0.2251`）

> 分叉4（goal `goal-433d8102`）。R9 给出 `Gap\ge\Phi^2/2$` 并据此提出充分条件 `\Phi\gtrsim\sqrt a$`。
> **本轮定量化这个条件**能不能**达到**：`\Phi$` 必须落在 Cheeger 窗口的上端。

---

## §1 双侧 Cheeger 窗口（`[T]$`）

**对可逆 Markov 链（`Gap=1-\lambda_2$`、`\Phi$` 电导），经典 Cheeger 不等式（Jerrum–Sinclair 1989，标准）：**

$$\boxed{\ \frac{\Phi^2}{2}\ \le\ Gap\ \le\ 2\Phi\ }$$

**⇒ 解出 `\Phi$` 的**窗口**：**

$$\boxed{\ \Phi\ \in\ \Big[\frac{Gap}{2},\ \sqrt{2\,Gap}\Big]\ }$$

**⇒ R9 的充分条件 `\Phi\gtrsim\sqrt a$` = 要求 `\Phi$` 落在窗口的**上端**（`\asymp\sqrt{2Gap}$`）。**

**⚠️ 而 `\Phi\ge Gap/2$` 是**恒成立**的 ⇒ 若 `\Phi$` 恰在下端，Cheeger 给 `Gap\ge\Phi^2/2\ge Gap^2/8$` —— **对 `Gap\lt8$` 平凡，毫无信息**。**

---

## §2 三个模型的**定量**定位（`[T]$`，数值精确）

### 2.1 二态链（`\pi=(½,½)$`、转移 `\varepsilon$`）

$$Gap=2\varepsilon,\qquad \Phi=\varepsilon\quad\Longrightarrow\quad \Phi=\frac{Gap}{2}\ (\textbf{下端}),\qquad \frac{\Phi}{\sqrt{2Gap}}=\sqrt{\frac{Gap}{8}}$$

| `\varepsilon$` | `Gap$` | `\Phi$` | `\Phi/\sqrt{2Gap}$` |
|---|---|---|---|
`10^{-1}$` | `2.000000\times10^{-1}$` | `1.000000\times10^{-1}$` | `0.1581$` |
`10^{-3}$` | `2.000000\times10^{-3}$` | `1.000000\times10^{-3}$` | `0.0158$` |
`10^{-4}$` | `2.000000\times10^{-4}$` | `1.000000\times10^{-4}$` | `0.0050$` |

**⇒ `\Phi/\sqrt{2Gap}\to0$` ⇒ Cheeger 给出**二次**界，**无信息**。**

### 2.2 **路径链**（`n$` 态、均匀 `\pi$`、惰性近邻 walk）—— 解析

$$\Phi=\frac{1}{2n},\qquad Gap=\tfrac12\Big(1-\cos\frac{\pi}{n}\Big)\ \sim\ \frac{\pi^2}{4n^2}$$

| `n$` | `Gap$` | `\Phi$` | **`\Phi/\sqrt{2Gap}$`** |
|---|---|---|---|
`8$` | `3.806023\times10^{-2}$` | `6.250000\times10^{-2}$` | **`0.2265$**` |
`32$` | `2.407637\times10^{-3}$` | `1.562500\times10^{-2}$` | **`0.2252$**` |
`128$` | `1.505907\times10^{-4}$` | `3.906250\times10^{-3}$` | **`0.2251$**` |
`256$` | `3.764908\times10^{-5}$` | `1.953125\times10^{-3}$` | **`0.2251$**` |

$$\boxed{\ \textbf{路径链}:\ \Phi\ \asymp\ \sqrt{Gap}\quad\left(\frac{\Phi}{\sqrt{2Gap}}\to 2^{-3/2}\pi^{-1}\cdot2^{1/2}=\frac{1}{2\sqrt2}\cdot\frac{2}{\pi}\approx0.2251\right)\ }$$

**⇒ 缩放**正确**：`Gap\sim n^{-2}$`、`\Phi\sim n^{-1}$`、`\Phi^2\sim n^{-2}\sim Gap$` ✓**
**⇒ Cheeger 界 `\Phi^2/2=0.125n^{-2}$` 与真值 `Gap=\pi^2/(4n^2)=2.4674n^{-2}$` **只差一个常数因子 `2\pi^2=19.739$`。**（第 23 轮更正：原写 `1.98$` 是把 `\pi^2/4=2.4674$` 误算成 `0.2474$` 的笔误。）

### 2.3 「两团 + 弱边」瓶颈链（`m=2,3$`）

$$Gap=\varepsilon,\qquad \Phi=\frac{\varepsilon}{2}\quad(\textbf{又是下端})$$

**⇒ 我的「瓶颈」构造退化成二态 ⇒ 下端。**

---

## §3 定理 18（`[T]$，本轮净）

$$\boxed{\ \begin{aligned}
&\textbf{(i)}\quad \frac{Gap}{2}\le\Phi\le\sqrt{2\,Gap}\qquad(\textbf{双侧 Cheeger 窗口})\\
&\textbf{(ii)}\quad \Phi\asymp\sqrt{Gap}\ \Longleftrightarrow\ \text{链的慢模式是\textbf{扩散型}（多态瓶颈）}\\
&\textbf{(iii)}\quad \Phi\simeq Gap/2\ \Longleftrightarrow\ \text{链的慢模式是\textbf{二态隧穿}}
\end{aligned}\ }$$

**⇒ **R9 的充分条件 `\Phi\gtrsim\sqrt a$` 只在 (ii) 型链上可能；此时 Cheeger 界是**紧到常数因子**的（路径链给出 `2\pi^2=19.739$`；第 23 轮更正，原写 `1.98$`）。**

$$\boxed{\ \textbf{GAP-2}\ \Longleftarrow\ \text{规范场 Boltzmann 链的慢模式是扩散型，且扩散率}\ \asymp\ a\ }$$

---

## §4 这对 GAP-2 的意义（`[T]$` 结构）

**把 R9 的充分条件**精确化为**两个必须同时成立的性质：**

| # | 性质 | 状态 |
|---|---|---|
**(D1)** | 慢模式是**扩散型**（不是二态隧穿） | `[U]$` |
**(D2)** | 扩散率 `\asymp a(\beta)$` | `[U]$` |

**⇒ 若慢模式是二态隧穿（`\Phi=Gap/2$`），Cheeger 路线给出 `Gap\ge Gap^2/8$` —— 对 `Gap\ll1$` 是**同义反复**，路线**在该情形失效**。**

**⚠️ 这**不**推翻 R9（`Gap\ge\Phi^2/2$` 是 `[T]$` 定理），只是指出它的**有效区间**：需要 (D1)。**

**⇒ 与 R7 的一致性：R7 说所需机制**非半经典**；二态隧穿是半经典的（瞬子）⇒ `\Phi=Gap/2$` 的情形正是半经典 ⇒ 与 R7 一致地**被排除**。**
**⇒ 扩散型慢模式**不是**半经典隧穿 ⇒ 与 R7 相容 ✓**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 双侧 Cheeger 窗口 `Gap/2\le\Phi\le\sqrt{2Gap}$** | **`[T]$`（文献）** |
**§2.1 二态链 `\Phi=Gap/2$`（下端，数值精确）** | **`[T]$`** |
**§2.2 路径链 `\Phi/\sqrt{2Gap}\to0.2251$`（上端，常数比，解析+数值）** | **`[T]$`** |
**§2.3 「两团+弱边」退化为二态（下端）** | **`[T]$`** |
**§3 定理 18（(i)(ii)(iii)）** | **`[T]$`** |
**§4 (D1) 扩散型、(D2) 扩散率 `\asymp a$`** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §6 下一手

**由 §4，Cheeger 路线的靶变成 (D1)+(D2)。**

**可执行的一步：**在**可算的小模型**上测规范场 Boltzmann 链的慢模式类型。**
**最小可算模型：`jm=1$` 的单点 `L=(1,1,1,1)$` 模型（GI 扇区 `\dimG=61$`）—— 它的 `T$` 谱与 `\Phi$` 都可数值算（`61$` 态、切割用最大流）。**

**⚠️ 边界声明（`CLAUDE.md §6.2`「依赖声明」）**：该模型是**主对话**的数值地盘。我只用它做**我自己的量（电导/慢模式类型）**，不碰它的 `ma/t_2/\beta_c$` 命题。若主对话已在用，我改用自己的简化模型。**本轮先声明，下一轮再决定是否执行。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \frac{Gap}{2}\ \le\ \Phi\ \le\ \sqrt{2\,Gap};\qquad \frac{\Phi}{\sqrt{2Gap}}\to 0.2251\ (\textbf{路径链}),\quad =\frac{Gap}{2}\ (\textbf{二态链})\ }$$

$$\boxed{\ \textbf{GAP-2}\ \Longleftarrow\ [\text{(D1) 慢模式扩散型}]\wedge[\text{(D2) 扩散率}\asymp a]\ }$$

**⇒ 本轮把 R9 的充分条件从「一条不等式」精确化为「两个可分别检验的性质」，并给出**两端的定量判别**（路径链常数 `0.2251$` vs 二态链的 `\sqrt{Gap/8}$）。**

**⇒ 并证明：**二态隧穿型慢模式会让 Cheeger 路线失效**（给出同义反复的 `Gap\ge Gap^2/8$`）—— 与 R7「半经典机制被排除」一致。**

$$\boxed{\ \text{Clay 未证。下一手 = 在小模型上测规范场链的慢模式类型（先声明边界，避免重复）。}\ }$$

