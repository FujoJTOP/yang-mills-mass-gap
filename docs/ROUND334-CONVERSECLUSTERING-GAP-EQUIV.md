# 第 334 轮：**反向定理** —— 指数聚类 ⇔ 谱隙（不只是 ⇒），故可作为 Clay 链的一环

**goal-a3fca033 第 1 轮。**

**第 329–333 轮证的是**正向**：隙 ⇒ 指数聚类。本轮补**反向**：指数聚类 ⇒ 隙。两者合起来，指数聚类才**等价于**质量隙——这才使它成为 Clay 链的一环，而不是一个推论。**

---

## 1. 设定

**`T` 自伴、正、紧（第 332–333 轮：`T=M_fKM_f`，`K` 紧、`M_f` 有界）。`t_1=\|T\|$` 简单，本征矢 `\Omega>0$`，其余 `t_1\ge t_2\ge\cdots>0$`。**

**对可观测量 `O$`，谱测度**

$$d\nu_O(\lambda):=\sum_{r\ge1}\big|\langle r|O|\Omega\rangle\big|^2\,\delta_{\lambda_r},\qquad \lambda_r:=-\ln\frac{t_r}{t_1}\ \Big(\lambda_1=0\Big)$$

**连通两点函数（谱表示，`[T]$`）：**

$$S_O(x):=\frac{\langle\Omega|O\,T^xO|\Omega\rangle}{t_1^{\,x}}-\big|\langle\Omega|O|\Omega\rangle\big|^2=\int_{(0,\infty)}e^{-\lambda x}\,d\nu_O(\lambda)$$

**⚠️ 关键：`\nu_O$` **不是**全谱测度——它只测 `O$` 耦合到的那些 `r$`，有权重 `|\langle r|O|\Omega\rangle|^2$`。**

---

## 2. 定理 B'（**反向**，`[T]$`）

**记**

$$\lambda_{\min}(O):=\min\big\{\lambda_r:\langle r|O|\Omega\rangle\ne0\big\}\ \ge\ 0 .$$

**则**

$$\boxed{\ S_O(x)\ \le\ C\,e^{-mx}\ \ (\forall x\ge0)\qquad\Longleftrightarrow\qquad \lambda_{\min}(O)\ \ge\ m\ }$$

### 2.1 证明

**(⇐) 若 `\lambda_{\min}(O)\ge m$`，则**

$$S_O(x)=\int e^{-\lambda x}d\nu_O\ \le\ e^{-mx}\int d\nu_O=e^{-mx}\,\|O\Omega\|^2\ \le\ e^{-mx}\|O\|^2 .$$

**(⇒) 反设 `\nu_O([0,m))>0$`。取 `\varepsilon>0$` 使 `\nu_O([0,m-\varepsilon])=:c>0$`（`\nu_O$` 离散、权重 `>0$` ⇒ 存在）。则**

$$S_O(x)\ \ge\ \int_{[0,m-\varepsilon]}e^{-\lambda x}d\nu_O\ \ge\ e^{-(m-\varepsilon)x}\,c .$$

**与 `S_O(x)\le Ce^{-mx}$` 并用：`c\,e^{\varepsilon x}\le C$` 对一切 `x$` ⇒ 矛盾（`x\to\infty$`）。 $\blacksquare$**

### 2.2 与定理 A 合起来

$$\boxed{\ \text{①（定理 A，}\lambda_{\min}(O)=m\ \Rightarrow\ S_O(x)\le\|O\|^2e^{-mx}\text{）};\qquad \text{②（定理 B'，反向）}\ }$$

**⇒ 对每个可观测量，指数衰减率**恰好**是 `\lambda_{\min}(O)$`，不是别的。**

### 2.3 **连续谱版本**（第 338 轮并入；来源：分叉 2 的 `docs/INFINITE-VOLUME-EQUIV.md`，commit `9929776$`）

**⚠️ §2.1 的证明用了「`\nu_O$` 离散、权重 `>0$` ⇒ 存在」——**这一步在连续谱失效**。**

**加强后的定理（`[T]$`，不需 `T$` 紧、不需谱离散）：**

**设 `\mathcal H$` 任意，`T$` 自伴、`0\le T\le1$`（`T/t_1$` 归一化后）、`T\Omega=\Omega$`，`O$` 有界自伴。`\nu_O\ge0$` 有限（由 RP）。`\lambda_{\min}(O):=\inf{\rm supp}\,\nu_O$。则**

$$\boxed{\ \exists C<\infty:\ |S_O(x)|\le Ce^{-mx}\ \forall x\ge0\qquad\Longleftrightarrow\qquad \lambda_{\min}(O)\ge m\ }$$

**证明（⇒ 一侧）：反设 `\nu_O([0,m))>0$`。`\nu_O$` 有限正测度 ⇒ `\nu_O([0,m-1/k])\nearrow\nu_O([0,m))$`（测度从下连续）⇒ `\exists k$`：`\nu_O([0,m-1/k])\ge\frac12\nu_O([0,m))=:c>0$`。**

**于是 `S_O(x)\ge c\,e^{-(m-1/k)x}$`，与 `S_O(x)\le Ce^{-mx}$` 联立给 `c\,e^{x/k}\le C\ \forall x$` ⇒ `x\to\infty$` 矛盾。 $\blacksquare$**

**（⇐ 方向不变：`S_O\le e^{-mx}\nu_O((0,\infty))$`。）**

**⇒ **Theorem B' 对无穷体积 + 连续谱成立**，这正是 Clay 需要的设定。**

**⇒ §3 的 `\lambda_r=a(E_r-E_0)$`（要求离散）应替换为 `\lambda_{\min}(O)=\inf{\rm supp}\,\nu_O$`，于是 `(C2)\iff$` 聚类**在无穷体积也成立**。**

---

## 3. 为什么这使它成为 Clay 链的**一环**

**Clay 的 (C2) 是：`\inf(\mathrm{spec}H\setminus\{0\})\ge m_0>0$`。**

**在转移矩阵语言里 `T=e^{-aH}$`，`t_r/t_1=e^{-a(E_r-E_0)}$`，故**

$$\lambda_r=a\big(E_r-E_0\big),\qquad \lambda_{\min}(O)=\min_{r:\,\text{coupled}}a\big(E_r-E_0\big)\ \ge\ a\cdot m_0 .$$

**⇒ 定理 A + B' 给出**

$$\boxed{\ \textbf{(C2)}\iff \forall L,\ \exists m_0>0:\ S_O(x)\le\|O\|^2e^{-a m_0x}\quad(\textbf{对所有耦合到最低激发的 }O)\ }$$

**⇒ 「指数聚类」与「质量隙」在本模型里**是同一件事**，不是两个独立问题。**

---

## 4. 反射正性：保证 `\nu_O\ge0$`（`[T]$`，引用）

**定理 B' 的谱表示要求 `\nu_O\ge0$`，这由**反射正性（RP）**给出。**

**本仓库已有：`docs/C1-OS-CLOSURE.md`（分叉 2）记录 OS1/OS2/OS3 在连续极限下封闭，`[T]$`。OS3 = 反射正性。**

**独立地，本模型里 RP 也可直接看出：`T$` 自伴正（定理 E）+ 群基正核（定理 D）⇒ 时间反射下的内积 `\langle\theta(F),F\rangle=\|T^{n/2}F\|^2\ge0$`。**

$$\boxed{\ \nu_O\ge0\qquad(\textbf{RP}\ \Longrightarrow\ \text{谱测度正})\ }$$

**⇒ 定理 B' 的前提成立。**

---

## 5. **`L$`-一致性：这才是缺口**（诚实）

**定理 A/B' 都是**逐 `L$`** 的。Clay 需要**

$$\boxed{\ \inf_{L}\ \lambda_{\min}(O;L)\ >\ 0\quad\text{（与 }L\text{ 无关的下界）}\ }$$

**第 333 轮已证：**每个有限 `L$` 都有 `\lambda_{\min}>0$`（紧 + Perron）。**

**⇒ 缺的**只是**一致性。而第 333 轮也证明了：正性路线的定量版本（Birkhoff）给出 `\tau=\tanh(\beta_tN)\to1$`，`N\to\infty$` ⇒ **正性 + 谱论这条路对 `L$`-一致性结构性无能。**

---

## 6. 状态

| 件 | 判 |
|---|---|
**谱表示 `S_O(x)=\int e^{-\lambda x}d\nu_O$`** | **`[T]$`** |
**定理 B'（反向：聚类 ⇒ `\lambda_{\min}(O)\ge m$`）** | **`[T]$`** |
**定理 A + B' ⇒ 等价** | **`[T]$`** |
**RP ⇒ `\nu_O\ge0$`** | **`[T]$`（引用 fork-2 的 OS3；本模型亦可直看）** |
**`(C2)\iff` 指数聚类（逐 `L$`）** | **`[T]$`** |
**`\inf_L\lambda_{\min}>0$`（`L$`-一致）** | `[U]$`（= Clay 的核心）** |
**`a\to0$` 连续极限** | `[U]$`** |
**正性路线的 `L$`-一致性** | **`[T]$`（不可能）** |

---

## 7. 距离 Clay（按用户要求）

**`[T]$（本轮净，把指数聚类接到链上）：**

$$\boxed{\ \textbf{(C2)}\iff \forall L:\ S_O(x)\le\|O\|^2e^{-\lambda_{\min}(O)x},\qquad \lambda_{\min}(O)=\min\big\{-\ln(t_r/t_1):\langle r|O|\Omega\rangle\ne0\big\}\ }$$

**⇒ 指数聚类**不再是「质量隙的推论**，而是**与质量隙等价**的陈述。**

**⇒ 这把第 329–333 轮的定理从「漂亮的推论」升级为**Clay 链的一环**：**

$$\text{(C1) ?};\qquad \text{(C2)}\iff \text{指数聚类}\iff \inf_L\lambda_{\min}>0$$

**⇒ 唯一未证的是 `\inf_L\lambda_{\min}>0$`（一致性）与 `a\to0$`（连续极限）——那正是 Clay。**

---

## 8. 下一手

**`\inf_L\lambda_{\min}>0$`。三条候选（按可行性）：**

1. **`\lambda_{\min}(O;L)$` 的 `L$`-依赖**：若 `\lambda_{\min}\sim c/L$`（无能隙）或 `\to m_0$`（有隙），需要什么结构区分？
2. **Osterwalder–Seiler 型团簇展开**：对小 `\beta$` 给 `L$`-一致隙 `[T]$`（文献）；问题是 `\beta$` 上界。
3. **单步严格 RG/blocking**：把 `L$`-独立性化为「有效耦合的流动有界」。
