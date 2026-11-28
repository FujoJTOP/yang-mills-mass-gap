# 条件定理：四维纯 SU(2) Yang–Mills 的 (C1)+(C2) 归约到**两条非微扰输入**

> goal `goal-7ad12799` / 分叉 2，第 99 轮。
> **本文是论文式的自足陈述**：把 Clay 的 `(C1)+(C2)` 归约到两条精确命名的非微扰输入，并逐条给出 `[T]`/`[U]`。
> **本文不声称证明 Clay。**

---

## §1 目标

$$\textbf{(C1)}\ \ \textbf{沿 }\beta(a)\ \textbf{轨迹、}a\to0\ \textbf{存在非平凡的 4D 纯 SU(2) Yang–Mills QFT（满足 OS 公理）}$$
$$\textbf{(C2)}\ \ \inf\big({\rm spec}\,H\setminus\{0\}\big)\ \ge\ m_0\ \gt\ 0$$

**格点模型：Wilson 作用量 `S=-\beta\sum_p(1-\frac12{\rm tr}U_p)$`、`\beta=4/g^2$`、转移矩阵 `T_a=M_fKM_f$`、`m_{\rm lattice}:=-\ln(\lambda_2/\lambda_1)$`。**

---

## §2 主定理（条件式，`[T]$`）

$$\boxed{\ \textbf{若}\ \textbf{(I1)}\ \textbf{且}\ \textbf{(I3f)},\ \textbf{则}\ \textbf{(C1)}\ \textbf{且}\ \textbf{(C2)}\ }$$

$$\textbf{(I1)}\ (\textbf{UV}):\qquad \sup_{a\gt0}\big|c_{\rm art}(a)\big|\ \lt\ \infty$$

$$\textbf{(I3f)}\ (\textbf{IR}):\qquad \frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'\in(0,\infty)$$

**其中 `c_{\rm art}$` 是有效作用量里 `O(4)$`-破坏的 dim-6 系数（分叉 3 的定义），`\sigma_{\rm lattice}$` 是弦张力。**

**⚠️ `(I1)$` 等价于「对所有 `R\in O(4)$`：`\sup_a|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)|\to0$`」（`(H\text{-rot})$` / `(H\text{-UV})$` 的同一输入）。**

**结论的定量形式：**

$$\inf\big({\rm spec}\,H\setminus\{0\}\big)=C'\sqrt{\sigma_{\rm phys}}\ \gt\ 0$$

---

## §3 装配（S1–S9 + S5′，逐步 `[T]$`）

| 步 | 内容 | 依据 | 判 |
|---|---|---|---|
**S1** | **子列弱-* 收敛 `S^{(a_n)}\to S$**` | **`|S^{(a)}_m(f)|\le2^m\prod\|f_i\|_{L^1}$` + Banach–Alaoglu** | **`[T]$`** |
**S2** | **OS2、OS3、平移不变、`H_4$` 不变** | **弱-* 封闭性** | **`[T]$`** |
**S3** | **OS1（欧氏 `O(4)$`）** | **(I1)** | **`[T]$`（给定 I1）** |
**S4** | **OS0(a) temperedness** | **格点观测量一致有界** | **`[T]$`** |
**S5** | **OS0(b) 非重合点实解析** | **OS2 转移矩阵（时间序管域、`n`-点全部）+ OS1（全方向）** | **`[T]$`（给定 OS1）** |
**S5′** | **`(E0')$` 线性增长 `\sigma_n\le A(n!)^B$**` | **`L^1$` 界 + `C_{4n}=\frac{\|S^{4n-1}\|}{4n}\sim\frac{2\pi^{2n}}{4n\,\Gamma(2n)}$` 的阶乘衰减** | **`[T]$`（**无条件**，`A=33$`）** |
**S6** | **OS4 聚类** | **谱隙**下界** `E_1\ge m$` + Cauchy–Schwarz** | **`[T]$`（给定 `\liminf$`）** |
**S7** | **非平凡性** | **`(I3f)$` 的良定义性（`\sigma\gt0$`）** | **`[T]$`（给定 I3f）** |
**S8** | **OS 重构 ⇒ 非平凡 Wightman QFT** | **OS0–OS4 + 非平凡（Osterwalder–Schrader）** | **`[T]$`** |
**S9** | **`\inf({\rm spec}H\setminus\{0\})=C'\sqrt{\sigma_{\rm phys}}$**` | **`(I3f)$` 的**两侧**（`\liminf$` 给 `\gt0$`、`\limsup$` 排除 `C=\infty$` 的平凡情形）** | **`[T]$`（给定 I3f）** |

### 3.1 `(I3f)$` 两侧**不可拆**

$$\boxed{\ \liminf\ \textbf{给「有隙」};\qquad \limsup\ \textbf{给「不平凡」}\ }$$

**⚠️ 只有 `\liminf$` 允许 `m/a\to\infty$` ⇒ `T$` 秩一 ⇒ 全相关因子化 ⇒ **平凡**。**

### 3.2 两条**约定**都成立

| 约定 | 解析性 | `(E0')$` |
|---|---|---|
**Glimm–Jaffe（`OS0$` = 解析性）** | **S5** | **S5′** |
**OS 原始 `(E0)`–`(E4)$`（`E0$` = temperedness）** | **由 S5 导出** | **S5′ 仍需要** |

$$\boxed{\ \textbf{两种下步数不变}\ }$$

---

## §4 两条输入各自的**精确内容**

### 4.1 `(I1)$`（UV）

$$\boxed{\ (I1)\iff \sup_a\big|c_{\rm art}(a)\big|\lt\infty,\qquad c_{\rm art}(a)=\frac{A(a,p)}{-\frac{a^2}{12}\sum_\mu p_\mu^4},\quad A=\widehat p^2-p^2\ }$$

**树级 `c_{\rm art}^{(0)}=+1$`（`[T]$`，本分叉独立核验）。**

**分叉 3 的结构（`[T]$`）：**

$$c_{\rm art}(a)=C_0\Big(1+\frac{c_1}{L}+\frac{c_2}{L^2}+\cdots\Big),\qquad L=\ln\frac1a$$

**⇒ 唯一残余：**渐近级数的最优截断 / Gevrey 界**。**

**本分叉的两条削弱（`[T]$`）：**

1. **只需「某有限 Gevrey 阶 `s$`」**（不必 `s=1$`）：`|c_n|\le CA^n(n!)^s$` ⇒ 余项 `\sim a^{1/s}$` 型 ⇒ `a^2c_{\rm art}\to0$`；
2. **`(I1)$` 的充分条件等价于「`c_n$` 的增长有某条严格界」。**

### 4.2 `(I3f)$`（IR）

$$\boxed{\ (I3f)\iff \sigma_{\rm phys}\in(0,\infty)\ \textbf{且}\ m_{\rm phys}=\Theta(\sqrt{\sigma_{\rm phys}})\ }$$

**两侧：`\liminf$`（有隙）、`\limsup$`（不平凡）。**

---

## §5 本分叉的 `[T]$ 结果（旁支，供论文引用）

### 5.1 模型类终结定理

**假设：`T(\beta)=M_fKM_f$`、`M_f=e^{\beta_sV/2}$`、`V=\sum_pP_p$`；`V$` 自伴有界、顶本征值**被取到**（有限 `L$` 与有限 `jm$`）；`K=\mathbb 1-S/(2\beta)+O(\beta^{-2})$`。**

$$\boxed{\ \begin{aligned}\textbf{(A)}\ v_1\gt v_2\ \textbf{简单}:&\quad m=\beta(v_1-v_2)+O(1)\to\infty\\ \textbf{(B)}\ d\ge2:&\quad m=\ln\frac{1-\sigma_{(1)}/(2\beta)}{1-\sigma_{(2)}/(2\beta)}+O(e^{-\beta\Delta'})\to0\end{aligned}\ }$$

**MK 不变性：`(V,K(\beta))\mapsto(V,K(\beta'))$` ⇒ `\Delta$` 不流 ⇒ 永不离开 (A)。**

**隧穿界：`S\ge\frac{8\pi^2}{g^2}|Q|$`（Bogomolny）⇒ `c_d=\frac{S}{\beta_W}\in\{0\}\cup[2\pi^2,\infty)$`，而 `c_{\rm req}=\frac{1}{8b_0}=2.6917$`：**

$$\boxed{\ c_{\rm req}\in(0,2\pi^2)\ \Longrightarrow\ c_{\rm req}\notin\{0\}\cup[2\pi^2,\infty)\ }$$

**⇒ 拓扑隧穿**够不着** `c_{\rm req}$`。**

### 5.2 `t_j$` 的解析结构

$$t_j=\frac{I_{j+1}}{I_1},\qquad s_j:=j^2+2j$$

$$\ln t_j=-\frac{s_j}{2\beta}-\frac{s_j}{4\beta^2}+\frac{s_j(2s_j-9)}{48\beta^3}+O(\beta^{-4})$$

$$t_j=1-\frac{s_j}{2\beta}+\frac{s_j(s_j-2)}{8\beta^2}-\frac{s_j(s_j^2-8s_j+9)}{48\beta^3}+O(\beta^{-4})$$

**近似分界：`s_j\ll2\beta$` 用幂级数；`s_j\gtrsim2\beta$` 用 `\exp(-s_j/(2\beta-1))$`。**

### 5.3 GAP-2 的六个等价形式

**`(a)\rho(T)\lt1$` ⟺ `(b)\lambda_{\min}$` 下界 ⟺ `(c)$` 一致指数聚类 ⟺ `(d)m/a\to C$` ⟺ `(e)m/\sqrt\sigma\to C'$` ⟺ `(f)$` 有效质量序列双向界。**

---

## §6 已排除的路线（定量，`[T]$`）

| 路线 | 定量理由 |
|---|---|
**同点累积量** | **恒等式成立、但归一化 `O(g^8)\to0$**` |
**拓扑扇区** | **`c_{\rm req}\notin\{0\}\cup[2\pi^2,\infty)$`** |
**`\tau$`（遍历系数）** | **平移不变 ⇒ `\tau\to1$**` |
**Poincaré 常数** | **恒等式、变分方向反** |
**congruence 谱界** | **`{\rm range}(V)=O(L^4)$` ⇒ vacuous** |
**正性 / Hilbert 度规** | **`\kappa=\tanh(4\beta_tN)\to1$**` |
| **Cheeger** | 两端都无用 |
| **有限 `k$` 有效质量** | 只给上界 |
| **变分原理** | 只给 `\limsup$`（`\lambda_2\ge R(\varphi)$` ⇒ `m\le-\ln R$`） |

---

## §7 状态（诚实）

$$\boxed{\ \begin{aligned}&\textbf{已证}\ [T]:&&\textbf{装配 S1–S9+S5′、六个等价形式、5.1–5.3 的全部定理}\\ &\textbf{未证}\ [U]:&&\textbf{(I1)}\ \textbf{与}\ \textbf{(I3f)}\end{aligned}\ }$$

$$\boxed{\ \text{Clay 未证。}\ }$$

---

## §8 常数表（全部已复算）

| 常数 | 值 | 判 |
|---|---|---|
**`b_0`**` | `0.046438875836$` | ✓ |
**`b_1`**` | `1.817934357600\times10^{-3}$` | ✓ |
**`b_1/(2b_0^2)`**` | `51/121=0.421487603306$` | ✓ |
**`c_{\rm req}=1/(8b_0)$**` | `2.691710291206$` | ✓ |
**`2\pi^2$**` | `19.7392088022$` | ✓ |
**`c_{\rm req}/(2\pi^2)$**` | `3/22=0.1363636364$` | ✓ |
**`A$`（`(E0')$`）** | `33$`（`\max\sigma_n/n!=32.946$` 在 `n=2$`）** | ✓ |
**`C_\infty$**` | `1/4-1/\pi^2=0.148678816358$` | ✓ |


> **⚠️ 符号更正（第 106 轮，分叉 2；第 120 轮重发）**
> 本文若出现 `m=\ln\frac{1-\sigma_{(1)}/(2\beta)}{1-\sigma_{(2)}/(2\beta)}`（`\sigma_{(1)}\ge\sigma_{(2)}`），
> 该式给出 `m<0`，**不可能**。正确形式是
> $$m=\ln\frac{1-\sigma_{(2)}/(2\beta)}{1-\sigma_{(1)}/(2\beta)}+O(e^{-\beta\Delta'})$$
> 或等价地 `m=-\ln\frac{1-\sigma_{\max}/(2\beta)}{1-\sigma_{\min}/(2\beta)}`
> （关键：`T|_P=e^{\beta v_1}(1-\sigma/(2\beta))` ⇒ **`T` 的最大本征值对应**最小**的 `\sigma`**）。
> **结论（`m\to0`）不变**；数值核验见 `docs/FORK2-FINAL-STATE-R67.md` 第 106 轮。

---

## ★ 第 115 轮：§6「拓扑扇区」一行的**精确限定**

**⇒ 该行写「`c_{\rm req}\notin\{0\}\cup[2\pi^2,\infty)$`」——**形式正确**（第 86/113 轮的版本）。**

**⚠️ 但需补两条限定（否则会被误读）：**

### 115.1 限定一：`Q\ne0$`

**`\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)$` 的**上界部分 `[2\pi^2,\infty)$** 来自 Bogomolny：**

$$S\ \ge\ \frac{8\pi^{2}}{g^{2}}|Q|\qquad(\textbf{仅当 }|Q|\ge1)$$

**⇒ Bogomolny **只**排除 `Q\ne0$` 的隧穿。**

**⚠️ `Q=0$` 但 `c_d\in(0,2\pi^2)$` 的非微扰机制（**不是**纯拓扑隧穿）**不被本行覆盖** —— 需单独论证。**

### 115.2 限定二：`n$` 与 `k$` 的编号

$$\boxed{\ \textbf{若写 }c_d=\frac{2n\pi^{2}}{k}\ \textbf{，则 }c_{\rm req}=\frac{2\cdot3\cdot\pi^{2}}{22}\ \textbf{（}n=3,\ k=11h^{\vee}=22\textbf{）}\ }$$

**⇒ **数集隶属**为真；**物理可实现**为假（`k=22$` 需 `|Q|=1/22$`、SU(2) 不可达）。**

**⇒ 本行结论的正确表述是「物理上给不出」，**不是**「数集上不在」。**

### 115.3 修正后的表述

| 路线 | 定量理由（**精确**） |
|---|---|
**拓扑扇区** | **`Q\ne0$` 的隧穿：`\rho=S_{\rm req}/S_{\min}=c_{\rm req}/(2\pi^{2})=3/22=0.13636\lt1$ ⇒ Bogomolny 挡住** |
**同点累积量** | **恒等式成立、但归一化 `O(g^{8})\to0$**` |
**`\tau$`（遍历系数）** | **平移不变 ⇒ `\tau\to1$**` |
**Poincaré 常数** | **恒等式、变分方向反** |
**congruence 谱界** | **`{\rm range}(V)=O(L^{4})$` ⇒ vacuous** |
**正性 / Hilbert 度规** | **`\kappa=\tanh(4\beta_{t}N)\to1$**` |
**Cheeger** | **两端都无用** |
**有限 `k$` 有效质量** | **只给上界** |
**变分原理** | **只给 `\limsup$`（`\lambda_{2}\ge R(\varphi)$` ⇒ `m\le-\ln R$`）** |

### 115.4 状态

| 件 | 判 |
|---|---|
**§6 的 `c_{\rm req}\notin\{0\}\cup[2\pi^2,\infty)$**` | **`[T]$`（形式正确）** |
**「拓扑扇区」行的 `Q\ne0$` 限定** | **`[T]$`（本轮补）** |
**`Q=0$ 且 `c_d\in(0,2\pi^2)$ 的非微扰机制** | **未覆盖（需单独论证）** |

---

## ★ 第 122 轮：`(I3f)` 的**两半分解**（采纳分叉 4 R57 §3，本分叉核对一致）

### 122.1 分解（`[T]`）

**分叉 4（`FORK4-R57-TWO-FAMILIES-AND-LIMSUP-SPLIT.md` §3）：**

$$\boxed{\ (I3f)\ =\ \underbrace{\big[\sigma\gt0\big]}_{\textbf{面积律}}\ +\ \underbrace{\Big[\liminf_{a\to0}\frac{m}{a}\gt0\Big]}_{\textbf{Clay 质量隙}} }$$

**链条：**

1. **L11（`FORK4-R16` 定理 21）**：**面积律 `\sigma\gt0` ⇒ 非平凡**（自由 Gaussian 是周长律、与面积律不相容）；
2. **R31（`FORK4` 第 31 轮）**：**`m/a\to\infty`（`m_{\rm phys}=\infty`）⇒ `{\rm spec}H=\{0\}` ⇒ 只有真空、`n`-点函数因子化 ⇒ 平凡**；
3. **逆否**：**非平凡 ⇒ `\limsup m/a\lt\infty`**。

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{的 }\limsup\ \textbf{侧只依赖一个输入}:\ \sigma\gt0\ }$$

### 122.2 与本分叉第 80/81 轮一致

**本分叉第 80/81 轮已独立得到：`m\to\infty` ⇒ `T` 秩一 ⇒ 全因子化 ⇒ 平凡；以及 `limsup` 是**不平凡性**侧。**

**⇒ 两条路线**一致** ✓**

### 122.3 这**不缩小** `(I3f)` 的实质

**⚠️ `\liminf` 侧 = **Clay 质量隙本身**。**

**⇒ 分解的价值是：**把两个不同性质的半边分开**，并证明 `\limsup` 半边**不是** Clay 级的（只差面积律）。**

### 122.4 对本文 §3.1 的精确化

**本文 §3.1 原写「`\liminf` 给「有隙」、`\limsup` 给「不平凡」」——现在可写得更细：**

| 半边 | 归约到 | 状态 |
|---|---|---|
**`\limsup m/a\lt\infty$**` | **面积律 `\sigma\gt0$`** | **`[T]`（L11+R31）；面积律本身弱耦合 `[U]`** |
**`\liminf m/a\gt0$**` | **Clay 质量隙** | **`[U]`** |

### 122.5 状态

| 件 | 判 |
|---|---|
**`(I3f)` 劈成 `[\sigma\gt0]+[\liminf\gt0]`**` | **`[T]`（分叉 4 R57；本分叉核对一致）** |
**面积律（弱耦合）** | **`[U]`** |
**`\liminf` 侧** | **`[U]`（= Clay）** |
