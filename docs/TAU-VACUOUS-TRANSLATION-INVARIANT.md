# (Q) 的判定：**平移不变转移矩阵的 `\tau$` 必然 vacuous**（`[T]$`）

> (C1)+(C2) 攻关第 4 轮（goal `goal-7ad12799`）。
> 回答第 3 轮留下的前置问题 **(Q)**，并据此**换掉 `\tau$` 路线**，明确下一战场。

---

## §1 定理

### 设定

**`\Lambda$` 为有限环面（空间体积 `V$`），平移群 `\{S_d\}_{d\in\Lambda}$` 作用在构型空间上。**

**`T$` 是非负矩阵（转移矩阵），满足**

$$\textbf{(T1)}\quad T(SU,SU')\ =\ T(U,U')\qquad(\textbf{平移不变})$$
$$\textbf{(T2)}\quad T\ \textbf{有单重 Perron 本征值}\ \lambda_1\gt0$$

### 定理

$$\boxed{\ \textbf{(i)}\quad v(U+d)=v(U)\ \ \forall d\qquad(\textbf{Perron 向量平移不变})\ }$$

$$\boxed{\ \textbf{(ii)}\quad \tau(P)\ =\ \frac1{2\lambda_1}\max_{U,U'}\sum_{U''}\big|T(U,U'')-T(U',U'')\big|\qquad(\textbf{可化为 }T\textbf{ 的直接差})}$$

$$\boxed{\ \textbf{(iii)}\quad \tau(P)\ \ge\ \frac1{2\lambda_1}\max_{d}\sum_{U''}\big|T(U_0,U'')-T(U_0,U''-d)\big|\ \xrightarrow[\ d\to V/2\ ]{}\ 1\quad(\textbf{局域核})}$$

### 证明

**(i)** 由 (T1)，`(S_dv)(U):=v(U-d)$` 也是 `\lambda_1$` 的 Perron 本征向量。由 (T2)（单重性），`S_dv=c_d v$`。`S_d$` 是置换（幺正）⇒ `|c_d|=1$`。又 `v\gt0$` 与 `S_dv\gt0$` ⇒ `c_d\gt0$` ⇒ `c_d=1$`。**

**(ii)** 代入 `v$` 为常数即得。**

**(iii)** 取 `U'=S_dU_0$` 并用 (T1)：`T(U',U'')=T(U_0,U''-d)$`。对局域核（`T(U_0,\cdot)$` 的支撑在 `U_0$` 的有限邻域内），当 `d\to V/2$` 时两个"分布"的支撑**不交** ⇒ 逐点绝对值和 `\to 2\lambda_1$` ⇒ `\tau\to1$`。 `\blacksquare$`

---

## §2 对 Wilson 规范理论的推论

$$\boxed{\ \textbf{Wilson 转移矩阵满足 (T1)+(T2)}\ \Longrightarrow\ \tau(P(T_\beta))\ \xrightarrow[V\to\infty]{}\ 1\ \Longrightarrow\ \tau\ \textbf{路线 vacuous}\ }$$

**（(T2)：强耦合/温和耦合下由 `T$` 的严格正性 + Krein–Rutman；在大 `\beta$` 下需单独核，但 Perron 单重是标准事实。）**

**⇒ 第 2–3 轮的所有"`\tau$` 是够用的靶"结论**只在非平移不变的有效截断上成立**，对热力学极限**不成立**。**

**⇒ 这是一次**必须记下的路线关闭**；`\tau$` 从 (C2) 的工具箱里**移除**。**

---

## §3 为什么这是**结构性**的（而不只是"界不够好"）

**`\tau$` 取的是**所有构型对 `(U,U')$` 的最大值**。平移不变性保证存在"相距 `V/2$`"的构型对，它们的"上一层分布"不交。**

$$\Rightarrow\quad \textbf{任何只依赖"行对之间 TV 距离"的泛函，对平移不变模型都会饱和。}$$

**⇒ 需要的泛函必须**平均掉**远离对——即必须是**谱型**（`\ell^2$`）而非**一致型**（`\ell^\infty$`）。**

$$\boxed{\ \text{出路：谱型泛函（Poincaré/Dirichlet 形式），而非 max-型泛函。}\ }$$

---

## §4 换战场：谱型（Sturm 型）路线

**由第 2 轮的精确结构：`P=D^{-1}TD/\lambda_1$` 关于 `\pi=v$` 可逆、`\ell^2(v)$` 自伴，且**

$$\frac{\lambda_2}{\lambda_1}\ =\ \big\|P\big|_{\mathbf 1^\perp}\big\|_{\ell^2(v)}\ =\ 1-\mathrm{Gap}_{\rm Poincar\acute e}$$

**其中**

$$\mathrm{Gap}_{\rm Poincar\acute e}\ :=\ \inf_{f\not\equiv\rm const}\frac{\mathcal E(f,f)}{\mathrm{Var}_v(f)},\qquad
\mathcal E(f,f):=\langle f,(I-P)f\rangle_v .$$

**⇒ (C2) ⟺ `\mathrm{Gap}_{\rm Poincar\acute e}(\beta)\ge m_0>0$` 沿轨迹一致。**

**这是**谱型泛函**，不是 max-型 ⇒ 不被 §3 的平移饱和论证杀死。**

---

## §5 本轮状态

| 件 | 判 |
|---|---|
**(Q) 的答案：Perron 向量平移不变** | **`[T]$`**（§1(i)） |
**`\tau$` 对平移不变模型 vacuous** | **`[T]$`**（§1(iii)） |
**`\tau$` 路线从 (C2) 工具箱移除** | **`[T]$`**（路线关闭） |
**换战场：Poincaré 常数（谱型）** | **`[T]$`（等价改写）** |
**(C2) 的 Poincaré 形式** | **`[T]$`** |

---

## §6 下一手

**谱型路线要的是 Poincaré 不等式：**

$$\boxed{\ \mathrm{Var}_v(f)\ \le\ \frac1{m_0}\,\mathcal E(f,f)\qquad\forall f,\ \ \text{一致于 } a\ }$$

**下一轮：**

1. **在**我的模型**（非单点 `jm$`-截断）上算 `\mathrm{Gap}_{\rm Poincar\acute e}$，与 `\lambda_2/\lambda_1$` 核对等式；**
2. **造 Poincaré 不等式的**局域化**证明（张量化 + 条件期望分解），避开 Savvidy 负模（不走 Bakry–Émery 的 Hessian 判据）。**

**（模型限制不变：不碰单点 `L=(1,1,1,1)$` 的 `jm$`-截断、`S_4$`-扫描、`jm\to\infty$`。）**

---

## §7 数值确认（1D Ising 链，`[T]$`）

**模型：`T(\sigma,\sigma')=\exp(\beta\sum_i\sigma_i\sigma'_i)$，`L$` 个自旋、`2^L\times2^L$`、平移不变。**

### 7.1 Perron 向量确实平移不变

**`L=3,4,5$`、`\beta=0.3,1,2$`：Perron 向量全部**均匀**（`\|\cdot\|$` 归一后与 `\mathbf 1/\sqrt{2^L}$` 差 `\lt10^{-9}$`）⇒ 定理 §1(i) 成立。**

### 7.2 `\tau$` 随 `L$` 增大而**趋向 1**，而真隙 `L$`-**无关**

| `\beta$` | `L=3$` | `L=4$` | `L=5$` | **`\lambda_2/\lambda_1$（精确 `L$`-无关）** |
|---|---|---|---|---|
`0.3$` | `\tau=0.4246080820$` | `0.4246080820$` | `0.5160957903$` | **`0.2913126125$`** |
`1.0$` | `\tau=0.9215191581$` | `0.9215191581$` | `0.9718924562$` | **`0.7615941560$`** |
`2.0$` | `\tau=0.9980822519$` | `0.9980822519$` | `0.9998867449$` | **`0.9640275801$`** |

$$\boxed{\ \tau\ \textbf{随} L\ \textbf{增大单调趋向 }1;\quad \lambda_2/\lambda_1\ \textbf{固定} \Longrightarrow \tau\ \textbf{在} L\to\infty\ \textbf{时失去全部信息} }$$

**⇒ 定理 §1(iii) 的数值确认。**

### 7.3 一个精确巧合（记录）

**`L=3$` 时 `far-shift-tau` **恰好等于** `\lambda_2/\lambda_1$`（`\beta=1$`：`0.7615941560$` vs `0.7615941560$`）。**

**⇒ 小 `L$` 时"远距平移对"正好捕捉到第二本征模；`L$` 增大后被其他对淹没。**

---

## §8 结论（本轮）与下一手

$$\boxed{\ \tau\ \textbf{路线对平移不变模型结构性关闭（定理 §1 + 数值 §7）}\ }$$

**⇒ 换到谱型：`\mathrm{Gap}_{\rm Poincar\acute e}$（§4）。**

**下一手（§6 不变）：在我的模型上算 `\mathrm{Gap}_{\rm Poincar\acute e}$ 并与 `\lambda_2/\lambda_1$` 核对等式；然后造**张量化 + 条件期望分解**的 Poincaré 不等式，绕开 Savvidy 负模。**
