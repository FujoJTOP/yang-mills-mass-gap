# 技术笔记：质量隙的**严格归约**到「一致聚类」，以及非-RG 进路的结构性障碍

> goal `goal-7ad12799`（(C1)+(C2) 攻关）第 22 轮。
> 本文把前 21 轮的 `[T]$` 结果整理成一份自洽的笔记。**不重复其他会话的工作**，跨会话结论注明来源。

---

## §0 摘要

**对 4D 纯 SU(2) Wilson 格点规范理论，本文给出：**

1. **（定理 1）质量隙 `\iff` 连通两点函数的指数聚类——**在无穷体积与连续谱下成立**，只需反射正性。**
2. **（定理 2）`(C2)` 的精确等价形式：`\inf_O\lambda_{\min}(O)\ge m_0$`。**
3. **（定理 3）`\lambda_{\min}$` 的 Poincaré 形式。**
4. **（§5）五条**非-RG**进路的**定量**失效原因。**
5. **（§6）精确缺口：两个，同属一个 RG 框架。**

**本文**不**证明 Clay；它把 Clay 的 `(C2)$` 归约到一条**精确陈述的一致性命题**，并说明为什么非-RG 工具到不了那里。**

---

## §1 设定

**`\Lambda_a=(a\mathbb Z)^4$` 环面，Wilson 作用量 `S_W=\sum_p(1-\tfrac12{\rm tr}\,U_p)$`，测度 `d\mu_{\beta,a}=Z^{-1}e^{-\beta S_W}\prod_\ell dU_\ell$`。**

**由 Osterwalder–Seiler（`[T]$`，文献）：**

- **(P1)** **反射正性（OS2）成立；**
- **(P2)** **转移矩阵 `T_\beta$` 自伴、`0\le T_\beta\le\mathbb 1$`（在物理 Hilbert 空间 `\mathcal H$` 上）；**
- **(P3)** **在有限格点上 `T_\beta$` 是**紧**算子（核连续 + `M_f$` 有界；见 §2）。**

**记 `T_\beta$` 的谱：有限格点时 `t_1\ge t_2\ge\cdots$`（`t_1=\|T\|$`）；无穷体积时为 `[0,t_1]$` 上的连续谱。**

---

## §2 有限格点：`t_1$` 简单、孤立（`[T]$`，跨会话）

**`T_\beta=M_fKM_f$`，`M_f=e^{\beta_sV/2}$`（`V=\sum_p\tfrac12{\rm tr}(UUU^{-1}U^{-1})$`），`K=\prod_\ell t_{j_\ell}$`。**

**（i）`V$` 自伴有界 ⇒ `M_f$` 自伴严格正有界。**

**（ii）`K$` 的群基核（分叉 1/2 第 330–331 轮，`[T]$`）：**

$$K(\{g\},\{g'\})=\prod_\ell e^{\beta_t{\rm tr}(g_\ell^{-1}g_\ell')/2}\ \ge\ e^{-N\beta_t}\ \gt\ 0$$

**（由特征标展开 `\sum_j(2j+1)\frac{2I_{2j+1}(\beta_t)}{\beta_t}\chi_j(g)=e^{\beta_t{\rm tr}(g)/2}$，注意用**真** `I_\nu$`。）**

**（iii）`K$` 紧（`t_j\to0$` 超指数）。**

**⇒ `T$` 紧 + 保正 + 改善 ⇒ Krein–Rutman ⇒ `t_1$` 简单、`\Omega\gt0$`、孤立。**

---

## §3 定理 1（**无穷体积版**：隙 `\iff` 聚类）

### 定理 1

**设 `T$` 自伴、`0\le T\le\mathbb 1$`、`T\Omega=\Omega$`（`\|\Omega\|=1$`）。`O$` 有界自伴。定义**

$$S_O(x)\ :=\ \langle\Omega|OT^xO|\Omega\rangle-\big|\langle\Omega|O|\Omega\rangle\big|^2,\qquad x\ge0 .$$

**由反射正性 + 谱定理，存在**有限正测度** `\nu_O\ge0$` 使**

$$S_O(x)=\int_{[0,\infty)}e^{-\lambda x}\,d\nu_O(\lambda),\qquad \nu_O([0,\infty))\le\|O\|^2 .$$

**记 `\lambda_{\min}(O):=\inf{\rm supp}\,\nu_O$。则**

$$\boxed{\ \exists C\lt\infty:\ |S_O(x)|\le Ce^{-mx}\ \forall x\ge0\quad\Longleftrightarrow\quad\lambda_{\min}(O)\ge m\ }$$

**⚠️ 不需要 `T$` 紧、不需要谱离散。**

### 证明

**(⇐)** **`{\rm supp}\,\nu_O\subset[m,\infty)$` ⇒ `S_O(x)\le e^{-mx}\nu_O(\mathbb R_+)\le e^{-mx}\|O\|^2$。**

**(⇒)** **反设 `\nu_O([0,m))\gt0$`。`\nu_O$` 有限正 ⇒ `\nu_O([0,m-1/k])\nearrow\nu_O([0,m))$`，故 `\exists k$`：**

$$\nu_O\big([0,m-\tfrac1k]\big)\ge\tfrac12\nu_O([0,m))=:c\gt0 .$$

**于是 `S_O(x)\ge c\,e^{-(m-1/k)x}$；与 `\le Ce^{-mx}$` 联立给 `c\,e^{x/k}\le C\ \forall x$` ⇒ `x\to\infty$` 矛盾。** `\blacksquare$`

**（数值验证：见 `docs/INFINITE-VOLUME-EQUIV.md` §3。）**

---

## §4 定理 2 与 3：`(C2)$` 的等价形式

### 定理 2（`(C2)$` 的精确形式）

$$\boxed{\ \textbf{(C2)}:\quad \inf_{O}\ \lambda_{\min}(O)\ \ge\ m_0\ \gt\ 0\qquad(\textbf{与 }a\textbf{ 一致，沿轨迹})\ }$$

**连同定理 1：`(C2)\iff` 一致指数聚类。**

### 定理 3（Poincaré 形式）

**令 `P=D^{-1}TD/t_1$`，`D={\rm diag}(\Omega)$`，`\pi=\Omega^2/\sum\Omega^2$`（Born 测度）。则（`[T]$`，第 5 轮 + 分叉 1/2 的 `\Omega\gt0$`）**

**（i）`P$` 关于 `\pi$` **可逆**（`\pi_iP_{ij}=\pi_jP_{ji}$`），`\pi$` 是平稳分布；**
**（ii）`P$` 在 `\ell^2(\pi)$` 上自伴；**
**（iii）**

$$\frac{\lambda_2}{\lambda_1}=1-\mathrm{Gap}_{\rm Poincar\acute e}(\pi),\qquad
\mathrm{Gap}_{\rm Poincar\acute e}:=\inf_{f\not\equiv\rm const}\frac{\langle f,(I-P)f\rangle_\pi}{{\rm Var}_\pi(f)} .$$

**⇒ `m_{\rm lattice}=\Theta(a)\iff\mathrm{Gap}_{\rm Poincar\acute e}\ge1-e^{-m_0a}=\Theta(a)$。**

**⚠️ 注意：这是**大常数**的 Poincaré 不等式（`C_{\rm P}=1/{\rm Gap}=\Theta(1/a)=\Theta(e^{c\beta})`）；**多项式**的 Poincaré 界不够。**

---

## §5 五条非-RG 进路的**定量**失效（`[T]$`）

| 进路 | 结论 | 定量原因 |
|---|---|---|
**遍历系数 `\tau$`** | **`\lambda_2/\lambda_1\le2\tau$` 成立，但** | **平移不变 + Perron 单重 ⇒ `\tau\ge` 半周期平移差 `\to1$`** |
**Poincaré 变分** | **是恒等式** | **测试函数给 `{\rm Gap}\le E(f,f)/{\rm Var}(f)$`（反方向）** |
**congruence 谱界** | **`m\ge m(K)-\beta_s{\rm range}(V)$**` | **`{\rm range}(V)=O(L^4)$` extensive ⇒ vacuous（且平均损失 8.33）** |
**正性 / Hilbert 度规** | **`\kappa=\tanh(4\beta_tN)\to1$**` | **`N\to\infty$` 或 `\beta_t\to\infty$`** |
**`V$` 不流动的模型类** | **`m\sim c/\beta\Rightarrow m_{\rm phys}\sim e^{c\beta}/\beta\to\infty$**` | **⇒ 连续极限平凡**（Bessel 渐近 `t_j=1-\frac{j^2+2j}{2\beta}+O(\beta^{-2})$）** |

**⇒ 五条独立进路都在连续极限端**结构性**失效。**

---

## §6 精确缺口

$$\boxed{\ \begin{aligned}\textbf{GAP-1}\ (\textbf{UV}) &:\ \big[\text{紧性 (H-conv)}\big]\qquad\text{Balaban 型}\\ \textbf{GAP-2}\ (\textbf{IR}) &:\ \big[\lambda_{\min}\ \text{的 }a\text{-一致下界}\big]\iff\big[m_{\rm lattice}=\Theta(a)\big]\end{aligned}}$$

**⇒ 两者同属一个 RG 框架。**

**（(C1) 的其余公理：OS1/OS2/OS3 在极限下封闭 `[T]$`；OS0 由 `m_{\rm lattice}\ge m_0a$` 给出 `[T]$`；OS4 `=` (C2)。见 `docs/C1-OS-CLOSURE.md`、`docs/REVISED-GAP-LIST.md`。）**

---

## §7 更正台账

| 轮次 | 更正 | 原因 |
|---|---|---|
**6** | **(UG) `m\ge m_0$` → `\ge m_0a$**` | **量纲** |
**9** | **`(9/8)$` 的模型归属** | **同模型推导错误** |
**16** | **`e^{\beta_t}$` 因子** | **`ive$` vs `iv$`** |
**16** | **`\Delta=2\beta_t$ → `16\beta_t$**` | **应用投影直径** |
**18** | **`m(K)=4\ln(I_1/I_2)$ → `-\ln t_1$**` | **一条链激发** |
**20** | **`{\rm range}(V)=O(1/\beta^2)$` 的必要性** | **界的损失伪影** |

---

## §8 结论

**本文没有证明 Clay。它给出：**

$$\boxed{\ \textbf{(C2)}\iff\exists m_0\gt0:\ S_O(x)\le\|O\|^2e^{-m_0x}\ \ \forall x,\forall O\ \ (\textbf{无穷体积})\ }$$

**以及**

$$\boxed{\ \textbf{(C1)}\iff\big[\textbf{OS0–OS3 封闭}\big]+\big[\textbf{紧性 (H-conv)}\big]+\big[\textbf{(C2)}\big]\ }$$

**⇒ 精确地还剩两个缺口，都在同一 RG 框架内。**

---

## 参考文献（本仓库内部）

- `docs/C1-OS-CLOSURE.md` — OS1/OS2/OS3 封闭
- `docs/REVISED-GAP-LIST.md` — OS0 非独立
- `docs/INFINITE-VOLUME-EQUIV.md` — 定理 1（本文）
- `docs/CORRECTION-PI-V-SQUARED.md` — 定理 3
- `docs/CONGRUENCE-BOUND-AND-OBSTRUCTION.md`、`docs/CORRECTION-RANGE-V-ARTIFACT.md`
- `docs/RETRACT-CHAR-EXP-AND-DIAMETER.md`、`docs/RETRACT-MK-FACTOR-4.md`
- `docs/ROUND331–333`（分叉 2）、`docs/ROUND334`（`goal-a3fca033`）

---

## ★★ 第 38 轮更正（分叉 3 指正，`FORK3-R2-OS1-INDEPENDENCE.md` 定理 5）

**本文此前把 **OS1（欧氏 `O(4)` 不变性）** 标为 `[T]`（"在极限下封闭"）。**那是错的。**

**分叉 3 的定理 5（`[T]`）**：存在满足 OS0+OS2+OS3+OS4 且 `H_4`-不变的欧氏理论，但**不满足 OS1**。**

**反例：广义自由场，`\omega^2=\vec k^2+m^2+\frac{\lambda}{m^2}\sum_i k_i^4`**（`\lambda\gt0`）。数值：`t^2+|\vec x|^2=1` 上的三点，`\lambda=0.5$` 给比值 `1.000,\ 1.5211,\ 2.0851$`（`O(4)` 应全为 `1`）；`\lambda=0$` 给 `1.000,\ 0.9933,\ 1.0055$`（对照成立）。`

$$\boxed{\ \textbf{⇒ OS1 不是其余公理 + 格点超立方对称性的推论 ⇒ 必须单列}\ }$$

**正确的缺口清单（三缺口，替换本文旧版）：**

$$\boxed{\ \big[(H\text{-rot})\big]\ \textbf{（即 } c_\mu(a)\to0\big)\ +\ \big[\text{非平凡性}\big]\ +\ \big[(C2)\big]\ }$$

**其中 `c_\mu(a)$` 是**破坏 `O(4)` 的 `\dim`-6 Symanzik artifact** 的系数（`S_W=S_{\rm cont}+a^2\sum_i c_i\int\mathcal O_i+O(a^4)$）。**

**⚠️ 本文其余部分（OS2/OS3/OS4 的封闭性）不受影响；受影响的只有 OS1 那一行。**
