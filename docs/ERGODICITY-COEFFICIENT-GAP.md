# 谱隙的**遍历系数**工具：可证的不等式 + 2×2 精确恒等式

> (C1)+(C2) 攻关第 1 轮（goal `goal-7ad12799`）。本轮产出两件可写的东西：
> **(A) 一个精确恒等式（`[T]`）**：对称正 `2×2` 的 `\tau(P)=\lambda_2/\lambda_1$` 逐位相等；
> **(B) 一个严格不等式（`[T]`）**：一般对称正矩阵 `\lambda_2/\lambda_1\le 2\tau(P)$`。
> 并诚实记录它的**局限**：`\beta\to\infty$` 端 `\tau\to1$`（界变 vacuous）——这正是连续极限端。

---

## §1 设定

**`A$` 为 `n\times n$` 对称正**元**矩阵（`A_{ij}\gt0$`），`v\gt0$` 为其 Perron 向量（`Av=\lambda_1v$`）。定义**

$$D={\rm diag}(v),\qquad B:=D^{-1}AD,\qquad P:=B/\lambda_1 .$$

**基本事实：**

$$\boxed{\ B\mathbf 1=\lambda_1\mathbf 1\quad(\textbf{行和全部}=\lambda_1)\ }$$

$$\boxed{\ P\ \textbf{关于}\ \pi:=v\ \textbf{可逆}\quad(\pi_iP_{ij}=\pi_jP_{ji})\ }$$

**后者的证明：`B_{ij}=A_{ij}v_j/v_i$` ⇒ `v_iB_{ij}=A_{ij}v_j=T_{ji}v_i=v_jB_{ji}$`（用 `A$` 对称）。** `\blacksquare$`

**⇒ `P$` 是 `\ell^2(v)$` 上的自伴 Markov 算子，且**

$$\boxed{\ \lambda_2/\lambda_1\ =\ \big\|P\big|_{\mathbf 1^\perp}\big\|_{\ell^2(v)}\ =\ \textbf{Poincar\'e 常数}\ }$$

---

## §2 (B) 严格不等式：`\lambda_2/\lambda_1\le 2\tau(P)$`（`[T]$`）

**定义遍历系数**

$$\tau(P)\ :=\ \frac12\max_{i,k}\sum_j\big|P_{ij}-P_{kj}\big| .$$

### 定理

**对任意 `x$` 满足 `\sum_i\pi_ix_i=0$`：**

$$\big\|Px\big\|_\infty\ \le\ 2\tau(P)\,\|x\|_\infty .$$

### 证明

**`\sum_i\pi_i(Px)_i=\sum_k\pi_kx_k=0$`（用可逆性/平稳性）⇒ `\max(Px)\ge0\ge\min(Px)$` ⇒ `\|Px\|_\infty\le{\rm osc}(Px)$`。**

**而 `{\rm osc}(Px)=\max_{i,k}|(Px)_i-(Px)_k|$，且**

$$\big|(Px)_i-(Px)_k\big|=\Big|\sum_j(P_{ij}-P_{kj})x_j\Big|\le\|x\|_\infty\sum_j|P_{ij}-P_{kj}|\le2\tau\|x\|_\infty .$$

`\blacksquare$`

**⇒ 推论：**

$$\boxed{\ \frac{\lambda_2}{\lambda_1}\ \le\ 2\tau(P)\ }$$

**数值核验：`6000$` 个随机 `(P,x)$` 上 `\|Px\|_\infty\le2\tau$` **零违反**；而 `\le\tau$` 有 `172$` 个违反 ⇒ **`2\tau$` 是可证的那个常数。**`

---

## §3 (A) 精确恒等式：对称正 `2\times2$` 的 `\tau=\lambda_2/\lambda_1$

### 定理（`[T]$`）

**设 `A=\begin{pmatrix}a&b\\b&c\end{pmatrix}$`，`a,b,c\gt0$`，`\lambda_1\ge\lambda_2$` 为本征值。则**

$$\boxed{\ \tau(P)\ =\ \frac{\lambda_2}{\lambda_1}\qquad\textbf{（精确，非不等式）}\ }$$

### 证明

**`n=2$` 时行和相等 ⇒ `P_{11}+P_{12}=P_{21}+P_{22}=1$` ⇒ `P_{12}-P_{22}=-(P_{11}-P_{21})$` ⇒**

$$\tau=\big|P_{11}-P_{21}\big|=\frac1{\lambda_1}\Big|a-b\frac{v_1}{v_2}\Big| .$$

**由 `Av=\lambda_1v$` 得 `v_1/v_2=b/(\lambda_1-a)$` ⇒**

$$\tau=\frac{\big|a(\lambda_1-a)-b^2\big|}{\lambda_1(\lambda_1-a)} .$$

**用特征多项式 `(\lambda_1-a)(\lambda_1-c)=b^2$`：**

$$a(\lambda_1-a)-b^2=(\lambda_1-a)\big(a-(\lambda_1-c)\big)=(\lambda_1-a)(a+c-\lambda_1)=(\lambda_1-a)\,\lambda_2 .$$

**代入即得 `\tau=\lambda_2/\lambda_1$`。** `\blacksquare$`

### 数值核验（1D Ising 转移矩阵）

**`A=\begin{pmatrix}e^\beta&e^{-\beta}\\e^{-\beta}&e^\beta\end{pmatrix}$`，精确 `\lambda_2/\lambda_1=\tanh\beta$`：**

| `\beta$` | `\lambda_2/\lambda_1$`（精确 `\tanh\beta$`） | **`\tau$`** | 判 |
|---|---|---|---|
`0.1$` | `0.0996679946$` | `0.0996679946$` | **逐位相同** |
`0.5$` | `0.4621171573$` | `0.4621171573$` | **逐位相同** |
`1.0$` | `0.7615941560$` | `0.7615941560$` | **逐位相同** |
`2.0$` | `0.9640275801$` | `0.9640275801$` | **逐位相同** |
`3.0$` | `0.9950547537$` | `0.9950547537$` | **逐位相同** |
`5.0$` | `0.9999092043$` | `0.9999092043$` | **逐位相同** |

$$\boxed{\ \textbf{10 位小数逐位相同} \Longrightarrow \tau\ \textbf{在 } 2\times2\ \textbf{情形是精确的隙泛函}\ }$$

---

## §4 一般 `n$`：`\lambda_2\le\tau$`（经验 400/400，未证）

**在 `400$` 个随机对称正元矩阵（`n=3..8$`，含病态标度）上：**

| 断言 | 违反数 |
|---|---|
`\lambda_2/\lambda_1\le\tau(P)$` | **`0/400$`** |
`\lambda_2/\lambda_1\le2\tau(P)$` | `0/400$`（可证） |
**`\lambda_2/\tau$` 分布** | **min `-0.61$`、median `0.568$`、max `0.992$`** |

**⇒ `\lambda_2\le\tau$` 在数值上稳定成立（且 `2\times2$` 时精确），但**本轮未证**。**

**⇒ 若它一般成立，则 `\tau$` 是比 `2\tau$` 强一倍的隙泛函。**

---

## §5 诚实的局限（这是关键）

**1D Ising 已显示：**

$$\tau=\tanh\beta\ \xrightarrow[\beta\to\infty]{}\ 1 .$$

$$\boxed{\ \textbf{弱耦合（}\beta\to\infty\textbf{）时 }\tau\to1\ \Longrightarrow\ \textbf{界 } \lambda_2\le2\tau\ \textbf{变 vacuous}\ }$$

**⇒ 遍历系数是**强耦合工具**；它**结构上**不能给出连续极限端的隙。**

**这与物理预期一致：`\beta\to\infty$` 时转移矩阵的"相邻层影响"增大 ⇒ `\tau\to1$`。**

---

## §6 本轮在 (C1)+(C2) 链上的位置

| 件 | 判 |
|---|---|
**§1 可逆性 `P$` w.r.t. `\pi=v$`** | **`[T]$`** |
**§1 隙 = Poincaré 常数（精确）** | **`[T]$`** |
**§2 `\|Px\|_\infty\le2\tau$`（严格）** | **`[T]$`**（6000/6000 核验） |
**§2 `\lambda_2/\lambda_1\le2\tau$`** | **`[T]$`** |
**§3 `2\times2$` 的 `\tau=\lambda_2/\lambda_1$`** | **`[T]$`**（精确恒等式） |
**§4 一般 `\lambda_2\le\tau$`** | `[C]$`（400/400 经验） |
**§5 弱耦合端 `\tau\to1$`** | **`[T]$`**（Ising 精确） |
**⇒ (UG) 由 `\tau$` 关闭** | **`[NG]$`（弱耦合端结构上失效）** |

---

## §7 下一手

**`\tau$` 在弱耦合端失效 ⇒ 需要**换物种**。本轮暴露的结构给出一条线索：**

**由 §1，隙等于 `P$` 在 `\ell^2(v)$` 上限制在 `\mathbf 1^\perp$` 的范数，即**精确的 Poincaré 常数**。**

**⇒ 下一手：找 Poincaré 常数的**非-`\tau$` 型**上界——例如**

1. **`\ell^2$` 的 Dobrushin 系数**（`\tau_{2}$` 而非 `\tau_{\infty}$`）；
2. **耦合/流方法（coupling / Li–Yau）**：对可逆链，`\lambda_2/\lambda_1\le1-\rho$` 其中 `\rho$` 是耦合成功概率；
3. **把 `P$` 在 `\ell^2(v)$` 上的自伴性 + STP（第 324 轮的严格全正性）合起来，用第 2 本征矢的单次变号给出**相消量**的显式下界。**

**⇒ 第 3 条最有可能在弱耦合端存活（因为它是**结构性的**，不依赖"影响小"）。**
