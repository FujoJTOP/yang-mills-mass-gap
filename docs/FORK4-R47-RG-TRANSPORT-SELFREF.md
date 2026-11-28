# 分叉4 · 第 47 轮（RG 阶段 R2）：**Gaussian 锚点 + 输运方程 + 一个**自指**结构**

> 分叉4，goal 第二阶段。R46 给了 Hessian 恒等式与体积一致性。**本轮补上 R46 缺的**场归一化**，跑通 Gaussian 锚点，并写出正确的输运方程 —— 从而暴露一个**自指**结构。**

---

## §1 `[T]$` 场归一化：`\Phi:=x/b^{d/2}$`

**R46 的 `G''=\mathbb E[\partial^2F]-\mathrm{Var}(\partial F)$` 是在**块平均 `x$`** 的归一化下写的；但 `x$` 的测度与 `\phi$` 的测度差 `b^{d/2}$`。正确做法：**

$$\Phi\ :=\ \frac{x}{b^{d/2}}\qquad(\textbf{保测度})$$

**Gaussian 锚点（`F(\phi)=\tfrac12m^2\sum_{\rm block}\phi_i^2$、`\phi_i=x+y_i$、`\sum y_i=0$`）：**

$$G(x)=\tfrac12m^2b^d x^2\ \Longrightarrow\ G= \tfrac12m^2\Phi^2\quad\Longrightarrow\quad \boxed{\ G''_\Phi=m^2\ }$$

**`[T]$` 数值（`research/fork4/_rg_gaussian.py`，`d=1,2,4$`、`b=2,3$`）：`G''/b^d=0.490000=m^2$` **六组全中** ✓**

$$\boxed{\ \textbf{Gaussian 不动点}:\quad \mathrm{Var}=0,\quad G''_\Phi=m^2\quad(\textbf{Hessian 被块化**不变**})\ }$$

---

## §2 `[T]$ 输运方程

**设第 `j$` 步的块因子 `b$`、该步的比值 `r_j:=\mathrm{Var}_j/\mathbb E[\partial^2F_j]$`。由 R46 的恒等式：**

$$m_j^2\ =\ b^2\,m_{j-1}^2\,(1-r_j)\qquad(\textbf{单位：第 }j\textbf{ 层的格点单位})$$

**⇒ 迭代 `k$` 步（回到第 0 层、即细格单位）：**

$$\boxed{\ m_0^2\ =\ m_k^2\ \frac{\prod_{j=1}^{k}(1-r_j)}{b^{2k}}\ }$$

**`[T]$` Gaussian 检验：`r_j\equiv0$` ⇒ `m_0=m_k/b^k$` ✓ 与 §1 一致（`m$` 在细单位下不变 —— 因为 `m_k$` 是粗单位下的同一个物理质量）。**

---

## §3 ★ `[T]$ 一个**自指**结构（本轮最重要的发现）

**`k$` 不是自由参数：要把细格（`a$`）粗化到**物理关联长度** `\xi=1/m_{\rm phys}$`，需**

$$b^k\ =\ \frac{\xi}{a}\qquad\Longrightarrow\qquad k\ =\ \log_b\frac{\xi}{a}\ =\ \log_b\frac{1}{m_0}$$

**（细格单位取 `a=1$`，故 `\xi=1/m_0$`。）**

**代入 §2：`b^{2k}=(1/m_0)^2$` ⇒**

$$m_0^2\ =\ m_k^2\ \frac{\prod(1-r_j)}{(1/m_0)^2}\ \Longrightarrow\ \boxed{\ m_0^4\ =\ m_k^2\prod_{j=1}^{k}(1-r_j)\ }$$

$$\boxed{\ \textbf{⇒ }m_0\ \textbf{自己出现在 }k\ \textbf{里（}k=\log_b(1/m_0)\textbf{），输运方程是}\textbf{自指的}\ }$$

**⇒ 这**不是**一个「从粗到细」的单向不等式；它是一个**自洽方程**。**

**⇒ 它**不能**直接给 `m_0$` 的下界**（要先知道 `m_0$` 才能定 `k$`）；但它是 `(I3f)$` 的**正确代数形状**。**

---

## §4 `[C]$` 单圈估计（把它变成可判定的）

**单圈：`r_j=O(g_j^2)$`（力的相对方差 = 耦合的幂）。`\beta(g)=-b_0g^3$` ⇒ `g_j^2=\dfrac{1}{2b_0\ln(\mu_j/\Lambda)}$`。**

$$\sum_{j=1}^{k}r_j\ \approx\ \int_0^{\ln(\xi/a)}\frac{dt}{2b_0\ln(\mu/\Lambda)}\ =\ \frac{1}{2b_0}\big[\ln\ln(\xi/\Lambda)-\ln\ln(1)\big]$$

**⇒ 损失因子**

$$\prod_j(1-r_j)\ \approx\ e^{-\sum r_j}\ =\ \big(\ln(\xi/a)\big)^{-\frac{1}{2b_0}}\ =\ \beta^{-\frac{1}{2b_0}}\qquad\left(\frac{1}{2b_0}=10.767\right)$$

$$\boxed{\ \textbf{⇒ 全程损失是「}(\ln\frac1a)^{-10.767}\textbf{」—— \textbf{幂律}，不是指数}\ }$$

**`[C]$` 的含义：幂律损失**远好于**指数损失（后者会把界打到「太弱」区，见 R38 §2 的术语表）。**⇒ 只要 `r_j$` 沿流**有界**（`\le r_\star\lt1$`），损失就是幂律的、可吸收进常数。**

---

## §5 本轮**没有**做的（诚实，也是下一轮靶）

| # | 缺什么 | 为什么关键 |
|---|---|---|
`1$` | **`r_j\le r_\star\lt1$` 沿流一致的证明** | 这是本路线**唯一**的实质输入；`stein-rg` 的「预注册判据」正是问它 |
`2$` | **YM 上测 `r_j$`** | 项目实测 Savvidy 负占比 29–46%，但 `r_j$` 未测（R46 §4 已标） |
`3$` | **§3 的自指方程的解**（存在性 + 是否给 `m_0>0$`） | 它保住了 `(I3f)$` 的代数形状，但还没被解出来 |
`4$` | **一圈系数 `b_0$` 从 RG 步**推出**（而非引用） | R2 的另一半；需要 `Z$` 因子的单圈计算 |

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `\Phi=x/b^{d/2}$` 归一化；Gaussian `G''_\Phi=m^2$`** | **`[T]$`（解析 + 数值六组）** |
**§2 输运方程 `m_j^2=b^2m_{j-1}^2(1-r_j)$** | **`[T]$`** |
**§3 自指结构 `m_0^4=m_k^2\prod(1-r_j)$** | **`[T]$`** |
**§4 单圈损失 `(\ln\frac1a)^{-1/(2b_0)}$`** | **`[C]$`** |
**§5 `r_j\le r_\star\lt1$ 一致** | **`[U]$`（本路线的唯一实质输入）** |
**§5 `b_0$` 从 RG 步推出** | **`[U]$`** |
**(I3f)$** | **`[U]$`** |

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ G''_\Phi=m^2\ \textbf{（Gaussian 锚点，块化不改质量）};\qquad m_j^2=b^2m_{j-1}^2(1-r_j)\ }$$

$$\boxed{\ \textbf{输运是}\textbf{自指的}:\quad m_0^4=m_k^2\prod_{j=1}^{k}(1-r_j),\quad k=\log_b\frac1{m_0}\ }$$

**⇒ 本轮把 RG 步的**场归一化**补齐（R46 缺的那块），跑通 Gaussian 锚点（`[T]$`），并写出正确的**自指**输运方程。**

**⇒ `[C]$` 单圈估计给**幂律**损失 `(\ln\frac1a)^{-10.767}$`（不是指数）⇒ **只要 `r_j$` 有界，损失可吸收。**

$$\boxed{\ \text{Clay 未证。RG 阶段的唯一实质输入现收敛为一条}:\quad \sup_j r_j\ \lt\ 1\ \textbf{（沿流一致）}.\ }$$
