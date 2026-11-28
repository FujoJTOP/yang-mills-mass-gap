# 第 336 轮：**`L`-一致性的障碍与逃逸路线** —— extensivity vs 局部激发

**goal-a3fca033 第 2 轮。**

**目标：`\inf_L\lambda_{\min}(O;L)>0$`（与 `L$` 无关的隙）。本轮把障碍精确定位，并给出唯一看到的逃逸路线。**

---

## A. 障碍：所有朴素界都含 **extensive** 因子

**本轮之前得到的四类界，全部失效于同一个原因——`\|V\|$`（或核的投影直径）随 `N$` 线性增长：**

| 来源 | 界 | 随 `N$` 的行为 |
|---|---|---|
**Birkhoff（我，第 332–333 轮）** | `\Delta(T)=4\beta_tN$`，`m\ge-\ln\tanh(\beta_tN)$` | `\tau\to1$`，**指数差** |
**Congruence（fork-2 第 15 轮）** | `m\ge m(K)-\beta_s\,{\rm range}(V)$` | `{\rm range}(V)=W_{\max}=O(N)$` ⇒ 负 |
**`\tau$` 遍历系数（fork-2 第 3–4 轮）** | `\lambda_2/\lambda_1\le2\tau$` | `\tau\to1$` |
**与 `V$` 不流动的 RG（fork-2 第 13/16 轮）** | `m\sim c/\beta$` | 与 `N$` 无关但 `\to0$` 于 `\beta\to\infty$` |

$$\boxed{\ \text{共同障碍}:\quad \|V\|=O(N)\ \text{（extensive）}\ \Longrightarrow\ \text{任何以 }\|V\|\text{ 为尺度的界都随 }N\to\infty\text{ 失效}\ }$$

**⇒ 这与 fork-2 「四条独立路线都指向非-RG 工具结构性失效」完全一致。**

---

## B. 为什么这个障碍**不应该**是真的（结构直觉）

**`K=\bigotimes^N K_1$`，`K_1={\rm diag}(1,t_1,t_2,\ldots)$`。纯 `K$`（即 `\beta_s=0$`）的谱：**

- **顶：`t_0^N=1$`（全真空）；**
- **次顶：`t_1\cdot t_0^{N-1}=t_1$`——**恰好一条**链被激发（重数 `N$`）。**

$$\boxed{\ m(K)=-\ln t_1\qquad\textbf{与 } N \textbf{ 无关（fork-2 第 17 轮更正，正确）}\ }$$

**⇒ 「一条链激发」是**局部**激发。**

**再看 `V=\sum_{\rm plaq}P_{\rm plaq}$`：**每条链只属于 `2(d-1)=6$` 个 plaquette（`d=4$`）**。⇒ `V$` 作用在「一条链激发」的态上，只触及 `O(1)$` 个 plaquette。**

$$\boxed{\ \textbf{局部激发} + \textbf{局部扰动} \Longrightarrow \text{耦合对第二本征值的修正是 } O(1)\text{，不是 } O(N)\ }$$

**⇒ extensive 界是**浪费的**：它们用了 `\|V\|$`（全局），而实际起作用的是 `V$` 在局部激发上的 `O(1)$` 矩阵元。**

---

## C. 逃逸路线：**Lieb–Robinson / 局部隙稳定性**

**标准工具（Bachmann–Michalakis–Nachtergaele–Sims 型）：**

**设 `H=\sum_x h_x$` 是局部 Hamiltonian，`\psi$` 是唯一基态，`\Delta$` 是其隙。则在局部扰动 `H+g\sum_y\phi_y$` 下，隙变化 `O(\|g\|)$`，**常数与体积无关**。**

**若能把本模型的 `T$` 写成本地 Hamiltonian 的指数、并把 `\beta_sV$` 当作局部扰动，则**

$$\boxed{\ t_2/t_1\ \le\ e^{-m_0+c\beta_s}\qquad\textbf{其中 } m_0=-\ln t_1,\ c \textbf{ 与 } N \textbf{ 无关}\ }$$

**⇒ 小 `\beta_s$` 时 `t_2/t_1\le e^{-m_0/2}$，`L$`-一致。**

### C.1 本模型离这个框架还差什么（诚实）

**需要三条，我一条都还没严格建立：**

| 需 | 内容 | 状态 |
|---|---|---|
**L1** | `-\ln T$` 可写成局部项之和（或其极限） | `[U]$`——`T=M_fKM_f$` 是乘积，不是指数和；但 `{\rm spec}(T)={\rm spec}(M_f^2K)$`，而 `-\ln(M_f^2K)$` 非局部 |
**L2** | `V$` 在局部激发上的矩阵元 `O(1)$` | **`[T]$`（每条链属 6 个 plaquette，`d=4$`）** |
**L3** | 局部隙稳定性定理的适用条件（唯一基态、Lieb–Robinson 速度有限） | `[U]$`——需核对 BG 型定理的前提 |

---

## D. 一条**更直接**的变分路线（本轮新提出）

**不依赖 Lieb–Robinson，直接用 Rayleigh 商：**

**`t_2=\max_{\psi\perp\Omega}\langle\psi|T|\psi\rangle/\|\psi\|^2$`。取 `\psi$` 为「一条链激发」的态 `|l\rangle$`（第 `l$` 条链取 `j=1$`、其余 `j=0$`）：**

$$\frac{\langle l|T|l\rangle}{\langle l|l\rangle}=e^{\beta_s\,V_{ll}}\cdot t_1\qquad(V_{ll}=\langle l|V|l\rangle) .$$

**`V_{ll}$`：只由**含链 `l$` 的 6 个 plaquette** 贡献 ⇒ `O(1)$`，且**与 `N$` 无关**。**

**⇒ `\langle l|T|l\rangle\le e^{\beta_s\,V_{\max,1}}\cdot t_1$`，其中 `V_{\max,1}:=\max_l V_{ll}$` 是**局部**量。**

**再把 `\psi$` 取成 `|l\rangle$` 的任意线性组合（正交于 `\Omega$`）⇒ `t_2\ge` 该子空间的最大 Rayleigh 商。**

$$\boxed{\ t_2\ \ge\ e^{\beta_s\,V_{\max,1}}\,t_1\qquad\Longrightarrow\qquad \lambda_{\min}\ \le\ \beta_sV_{\max,1}\ \ (\textbf{上界，不是下界})\ }$$

**⚠️ 方向：Rayleigh 给的是 `t_2$` 的**下界** ⇒ `\lambda_{\min}$` 的**上界**。**这正是 no-go 的方向。** ⇒ 变分路线只能给质量的**上界**。**

**⇒ 要 `\lambda_{\min}$` 的下界，必须证「**所有** `\psi\perp\Omega$` 的 Rayleigh 商都 `\le e^{-m_0+c\beta_s}t_1$`」——那需要控制整个 `\Omega^\perp$`，变分做不到。**

**⇒ 回到 Lieb–Robinson；变分只能排除「隙太大」，不能保证「隙不小」。**

---

## E. 状态

| 件 | 判 |
|---|---|
**extensivity 障碍（四类界共同失效原因）** | **`[T]$`** |
**`m(K)=-\ln t_1$` 与 `N$` 无关** | **`[T]$`（fork-2 更正，我复核同意）** |
**每条链属 6 个 plaquette ⇒ `V$` 局部** | **`[T]$`（`d=4$`）** |
**局部激发直觉 ⇒ `L$`-一致隙** | `[C]$`** |
**Rayleigh 变分只给质量上界（no-go 方向）** | **`[T]$`** |
**L1（`-\ln T$` 的局部性）** | `[U]$`** |
**L3（Lieb–Robinson 前提）** | `[U]$`** |
**`\inf_L\lambda_{\min}>0$`** | `[U]$** |

---

## F. 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{障碍定位}:\ \|V\|=O(N)\ \text{使一切以 }\|V\|\text{ 为尺度的界随 }N\to\infty\text{ 失效};\quad\textbf{但 } m(K)=-\ln t_1 \text{ 与 } N \text{ 无关}\ }$$

**⇒ 这是一个**可攻击的精确障碍**：extensive 界是浪费的，因为第二本征态是**局部**激发（一条链），而 `V$` 是**局部**的。**

**⇒ 唯一看到的逃逸路线：Lieb–Robinson / 局部隙稳定性，且**必须先解决 L1**（把 `-\ln T$` 写成局部项）。**

**⇒ 变分路线**已被排除**（只给上界，正是 no-go 的方向）。**

---

## G. 下一手

1. **L1**：找 `T$` 的「局部 Hamiltonian」表示。候选：用 `{\rm spec}(T)={\rm spec}(e^{\beta_sV}K)$`，把 `K$` 写成 `e^{-\sum_l h_l}$`（`h_l=-\ln t_{j_l}$ 是单链项，局部 ✓），再处理 `e^{\beta_sV}$` 的非交换性。
2. **L3**：核对 BG 型局部隙稳定性定理的前提（唯一基态 = `\Omega>0$` 已有；Lieb–Robinson 速度 = 需局部性）。
3. **若 L1/L3 过了**，则得到 `\beta_s<\beta_s^*$` 时的 `L$`-一致隙 `[T]$`——**这就是「小 `\beta_s$` 端的一致隙」，是 Clay 链上第一个真正 `L$`-一致的环节。**
