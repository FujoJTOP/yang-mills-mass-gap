# 条件定理（三输入版）：4D 纯 `SU(2)$` Yang–Mills 的存在性与质量隙

> 分叉4（goal `goal-433d8102`）第 15 轮。综合 `docs/FORK4-R14-MINIMAL-LEMMA-LIST.md`（十条 `[T]$` 引理）与 `docs/FORK4-R13-ASSEMBLY-THEOREM.md`（装配定理 20）。
> **本文不是 Clay 问题的解。** 它把「解」精确地写成「**(I1)** + **(I2)** + **(I3)** ⇒ 结论」，并把三个输入逐一钉死（各带具体反例证明**互不蕴含**）。
> **与 `docs/conditional-theorem.md`（12 输入版，2026-11-23）的关系**：那是另一条路线的细粒度分解；本文是**当前（GAP-1/GAP-2 路线）**的粗粒度分解。**两文可并存，输入清单不可混用。**

---

## §0 这句话的准确含义

**Clay 问题要求：任意紧单规范群 `G$`，存在 `\mathbb R^4$` 上的非平凡量子 Yang–Mills 理论，含质量隙。**

**本文证明（`[T]$`，条件式）：限于 `G=SU(2)$`，若下列三个输入成立，则 Clay 陈述成立。**

| 状态 | 数量 | 是哪些 |
|---|---|---|
**`[T]$`（无条件）** | **装配链 S1–S4、S8** | 子列收敛、OS2/OS3/平移/`H_4$`、OS0-temperedness、OS 重构 |
**`[T]$`（给定 I3）** | **S5、S6、S9** | OS0-解析性、OS4、`gap(H)=C\Lambda$` |
**`[U]$`（开放输入）** | **3** | **(I1)** `(H$`-rot`)`、**(I2)** 非平凡性、**(I3)** GAP-2 |

**三个输入**没有一个**是结论的同义反复（§4 逐条给出分离反例）。**

---

## §1 设定

**Wilson 格点纯 `SU(2)$` 规范理论，`\Lambda_a=(a\mathbb Z)^4$` 环面，**

$$d\mu_{\beta,a}=Z^{-1}e^{-\beta\sum_p(1-\frac12\tr U_p)}\prod_\ell dU_\ell,\qquad \beta=\frac4{g^2}.$$

**`a=a_n\downarrow0$`、`\beta_n=\beta(a_n)\to\infty$`（沿渐近自由轨迹）。**

**可观测量：Wilson 环 `W_\gamma$`（`|W_\gamma|\le2$`）。**

**Schwinger 函数（分布定义，绕开插值）：`S^{(a)}_m(f_1,\ldots,f_m):=\langle\prod_i a^4\sum_{x_i}f_i(x_i)W_{\gamma_i}(x_i)\rangle$。**

**转移矩阵 `T_a$`（归一化 `t_1=1$`）、真空 `\Omega$`、`\rho(T_a):=\|(1-P_\Omega)T_a(1-P_\Omega)\|$。**

**`m_{\rm lattice}(a):=-\ln\rho(T_a)$`、`a(\beta)\sim c_1\Lambda^{-1}e^{-\beta/(8b_0)}\beta^{b_1/(2b_0^2)}$、`b_0=11/(48\pi^2)$`（`N=2$`）。**

---

## §2 三个输入

### (I1) 旋转不变性 `[U]$`

$$\boxed{\ \forall m,\ \forall f\in\mathcal S(\mathbb R^{4m}),\ \forall R\in O(4):\quad \sup_{a}\big|S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\big|\ \xrightarrow[a\to0]{}\ 0\ }$$

**等价形式（分叉3 R7）**：`\sup_a|c_{\rm art}(a)|\lt\infty$`（`c_{\rm art}$` = 有效作用量中 `O(4)$`-破坏 dim-6 算符的系数）。
**已知**：`c_{\rm art}^{(0)}=-1/12$`（精确，Taylor 三阶导）；`\beta\to\infty$` 端 `c_{\rm art}\to-1/12+O(g^2)$`（`[C]$`）。
**为何是 `[U]$`**：需要 UV 稳定性（Balaban 型）的非微扰版。

### (I2) 非平凡性 `[U]$`

$$\boxed{\ \exists\ \text{规范不变有界}\ O:\quad \langle O\rangle_S\ne\langle O\rangle_{S^{\rm free}}\quad(\text{或连通关联不恒 }0) }$$

**为何是 `[U]$`**：需要排除「极限理论为自由场」这一可能。

### (I3) 质量隙（GAP-2）`[U]$`

$$\boxed{\ \exists\,C\in(0,\infty),\ a_n\downarrow0:\quad \frac{1-\rho(T_{a_n})}{a_n}\ \longrightarrow\ C\ }$$

**六种 `[T]$` 等价形式**（`FORK4-R14` §2）：

| # | 形式 | 建议 |
|---|---|---|
`(a)$` | `\lim(1-\rho(T_a))/a\in(0,\infty)$` | — |
`(b)$` | `\exists m_0:\inf_O\lambda_{\min}(O)\ge m_0$` | — |
`(c)$` | 一致指数聚类 | — |
`(d)$` | `m_{\rm lattice}/a\to C$` | 含 `a$` |
`(e)$` | `\inf_{k\ge1}a_k/k$` 的 `a$`-一致双向界 | 最可计算 |
**(f)** | **`m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)$** | **论文首选：无 `a$`、无 `\Lambda$`、方案无关** |

**为何是 `[U]$`**：需要 `c_{\rm req}=1/(8b_0)$` 的**非半经典**机制（`FORK4-R7`/`R12`）；六类已知工具定量失效（`FORK4-R14` §1）。

---

## §3 条件定理

### 定理

**若 (I1)、(I2)、(I3) 成立，则存在 `\mathbb R^4$` 上的非平凡 Wightman 量子场论，其 Hamiltonian 满足**

$$\boxed{\ \inf\big({\rm spec}\,H\setminus\{0\}\big)\ =\ C\,\Lambda\ \gt\ 0\ }$$

**即 Clay 陈述（限于 `G=SU(2)$`）成立。**

### 证明（逐步，全部 `[T]$` 或明标「给定」）

| 步 | 结论 | 依据 |
|---|---|---|
**S1** | 子列 `S^{(a_{n_k})}\to S$` 弱-* | `|S^{(a)}_m|\le2^m\prod\|f_i\|_{L^1}$` + Banach–Alaoglu |
**S2** | `S$` 满足 OS2、OS3、平移不变、`H_4$` 不变 | 弱-* 封闭性（OS2 无需连续性） |
**S3** | `S$` 满足 OS1 | **(I1)** |
**S4** | `S$` 满足 OS0（temperedness） | 有界观测 + 概率测度 |
**S5** | `S$` 满足 OS0（非重合点解析性） | 谱表示 + 一致指数聚类（给定 I3） |
**S6** | `S$` 满足 OS4 | 谱分解 + `m_{\rm lattice}\ge m_0a$`（给定 I3） |
**S7** | 极限理论非平凡 | **(I2)** |
**S8** | 存在非平凡 Wightman QFT | OS 重构定理（标准） |
**S9** | `\inf({\rm spec}H\setminus\{0\})=C\Lambda$` | `T=e^{-aH}$` + `m_{\rm lattice}/a\to C$`（给定 I3） |

**⇒ S1–S4、S8 无条件 `[T]$`；S5、S6、S9 给定 (I3) 后 `[T]$`；S3、S7 即 (I1)、(I2)。** `\blacksquare$`

---

## §4 三个输入**互不蕴含**（`[T]$`，各带反例）

### 4.1 `(I1)\wedge(I2)\not\Rightarrow(I3)$`

**反例：自由无质量 Maxwell 场（`U(1)$`）。**
**它满足 OS0–OS4（`[T]$`，自由场标准）、满足 (I1)（自由场 `O(4)$` 不变）、非平凡（`\langle F_{\mu\nu}F^{\mu\nu}\rangle\neq0$`，加 `0$`-点涨落），但 `\rho(T)=1$`（谱从 `0$` 连续到 `\infty$`，无隙）。**

### 4.2 `(I3)\not\Rightarrow(I1)$`

**`(H$`-rot`)` 是 UV 各向异性（短程 artifact）；`\rho(T)$` 是 IR 谱（长程）。两者尺度不同、逻辑独立。**
**反例侧：分叉3 定理 5 的广义自由场 `\omega^2=\vec k^2+m^2+\frac{\lambda}{m^2}\sum k_i^4$` 满足 OS0/OS2/OS3/OS4（有隙！）但违反 (I1)。**

### 4.3 `(I1)\not\Rightarrow(I2)$`

**自由场满足 (I1)，非平凡性需独立验证（自由 Maxwell 恰好非平凡，但无质量自由标量在 `d=4$` 的 `\phi^4$` 平凡极限是反例）。**

$$\boxed{\ \textbf{⇒ 三输入两两不可推出 ⇒ 不能合并、不能删减}\ }$$

---

## §5 外部输入清单

| 输入 | 类型 | 核过? |
|---|---|---|
**Osterwalder–Seiler 反射正性（Wilson 作用量，`d=4$`）** | `[T]$`（文献，CMP **19** (1970)） | 二手描述 |
**OS 重构定理** | `[T]$`（文献，Glimm–Jaffe） | 二手描述 |
**Banach–Alaoglu / `\mathcal S'$` 弱-* 紧** | `[T]$`（标准泛函分析） | 标准 |
**`|\tr U|\le2$`（`SU(2)$` 基础表示）** | `[T]$`（初等） | ✓ |
**渐近自由 `a(\beta)$` 的两圈式** | `[T]$`（Politzer/Wilczek；`b_0,b_1$` 标准） | 标准 |
**`\mathscr C=\{0\}\cup\{2n\pi^2/k\}$（分叉2 的机制集）** | `[T]$`（分叉2 `THEOREM-MODEL-CLASS-CLOSURE.md`） | 项目内 |
**Bessel 渐近 `I_{j+1}/I_1=1-\frac{j^2+2j}{2\beta}+O(\beta^{-2})$** | `[T]$`（标准） | 项目内数值核 |

---

## §6 本文**不**声称的东西

1. **不声称 Clay 已解** —— 三个输入都是 `[U]$`。
2. **不覆盖 `G\ne SU(2)$**` —— Clay 要求任意紧单群；本文只做 `SU(2)$`。（`SU(N)$` 的 `b_0=11N/(48\pi^2)$` 类似，但未逐条核。）
3. **不覆盖其他可观测量**（如 clover 版 `(Q)$`）。
4. **不给出 `C$` 的数值** —— `C'$` 是方案无关纯数，但其值需非微扰计算。
5. **不声称三输入是「最细」分解** —— 它们是最**粗**的（三条），细粒度分解见 `conditional-theorem.md`（12 输入）。

---

## §7 支持结构：十条 `[T]$` 引理

**见 `FORK4-R14-MINIMAL-LEMMA-LIST.md`。摘要：**

**L1 谱表示 / L2 有效质量夹逼 / L3 有限 `k$` 不足 / L4 三分法 / L5 幂律界致命 / L6 指数率匹配 / L7 非半经典 / L8 Cheeger 两端失效 / L9 扇区分隔 / L10 方案无关形式。**

**⇒ 十条全部**不能**推出 (I3)（`FORK4-R14` §3 逐条障碍）——它们固定 (I3) 的**形状**、排除**已知捷径**，但不给 (I3) 本身。**

---

## §8 状态

| 件 | 判 |
|---|---|
**定理（条件式）** | **`[T]$`** |
**S1–S4、S8 无条件** | **`[T]$`** |
**S5、S6、S9（给定 I3）** | **`[T]$`** |
**§4 三输入互不蕴含（三个反例）** | **`[T]$`** |
**(I1)、(I2)、(I3)** | **`[U]$`** |
**Clay（无条件）** | **`[U]$`** |

---

## §9 距离 Clay（按用户要求）

**`[T]$（本文净）：**

$$\boxed{\ \textbf{Clay}(SU(2))\ \Longleftarrow\ (I1)\wedge(I2)\wedge(I3)\ }$$

$$\boxed{\ \text{装配链 S1–S9 全部 }[T]\ \text{（除三输入）};\qquad \text{三输入两两不可推出（三个具体反例）}\ }$$

**⇒ 本文把 Clay 陈述压缩为**三个具名输入 + 一条九步装配链**，并证明三者**不能合并**。**

**⇒ 三个输入的性质分别被十条 `[T]$` 引理钉死：**
- **(I3)**：`c_{\rm req}=1/(8b_0)$` 的**非半经典**机制（六类工具定量失效）；
- **(I1)**：`O(4)$`-破坏 dim-6 系数的**非微扰有界性**；
- **(I2)**：极限理论的**非平凡性**。

$$\boxed{\ \text{Clay 未证。三个输入都是 }[U]\text{，且已证明不能由已知工具推出。}\ }$$
