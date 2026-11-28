# (C1)+(C2) 的**完整整合链**（三缺口，逐条分离）

> goal `goal-7ad12799` / 分叉 2，第 42 轮。**本文只做整合，不新造结果。**
> 输入：分叉 3 的 `FORK3-DELIVERABLE-UV-COMPACTNESS.md`（GAP-1）、分叉 4 的 `FORK4-R5-SHARP-FORM-RHO-T.md`（GAP-2）、本分叉第 24–41 轮的模型类终结。
> **产出**：一条**条件定理**，三个 `[U]` 输入**逐个点名、互不重叠**，且其中一个被本分叉的模型类定理**定量约束**。

---

## §1 目标链（条件形式）

$$\boxed{\ \textbf{(C1)+(C2)}\ \Longleftarrow\ \underbrace{\text{(H-UV)}}_{[U]}\ +\ \underbrace{[\text{非平凡性}]}_{[U]}\ +\ \underbrace{\big[\rho(T)\lt1\big]}_{[U]}\ }$$

**三条 `[U]` 之外的一切都是 `[T]`。**

---

## §2 GAP-1 的分解（分叉 3，`[T]$`）

$$\boxed{\ \textbf{GAP-1}\ =\ \underbrace{\text{定理 A}}_{[T],\ \text{无条件}}\ +\ \underbrace{\text{定理 B}}_{[T],\ \text{给定 (H-UV)}}\ +\ \underbrace{\text{(H-UV)}}_{[U]}\ }$$

**定理 A（`[T]`，无条件）**：一致界 `|S^{(a)}_m(f)|\le 2^m\prod\|f_i\|_{L^1}$`；子列弱-* 收敛；**OS2/OS3/平移/`H_4$` 封闭**（OS2 **不需要连续性**）。

**定理 B（`[T]`，给定 (H-UV)）**：`(H-rot)$` 以速率 `a^2$` 成立，因 `O(4)$`-破坏的 dim-6 系数精确为**

$$\boxed{\ c_{\rm art}^{(0)}=-\frac{1}{12}\qquad(\textbf{纯几何，与动力学无关})\ }$$

**⇒ GAP-1 的**唯一** `[U]`：**

$$\boxed{\ \textbf{(H-UV)}:\quad \sup_a\big\|S_{\rm eff}(a)\big\|_{\rm local}\lt\infty\ }$$

**（即 `\beta\to\infty$` 端 `c_{\rm art}$` 的**非微扰有界性**；其极限值 `-1/12$` 已知且精确。）**

---

## §3 GAP-2 的定义与五等价形式（分叉 4，`[T]$`）

**用 GAP-1 的产物 `(\mathcal H,T,\Omega)$`：**

$$\boxed{\ \rho(T):=\big\|(1-P_\Omega)T(1-P_\Omega)\big\|\le1;\qquad \textbf{(C2)}\iff\rho(T)\lt1\ }$$

**五个等价形式（全部 `[T]$`）：**

| 形式 | 内容 | 来源 |
|---|---|---|
**(a)** | `\rho(T)\lt1$` | **分叉 4 R5** |
**(b)** | `\exists m_0\gt0:\inf_O\lambda_{\min}(O)\ge m_0$` | **本分叉 `C1C2-CHAIN.md`** |
**(c)** | **一致指数聚类** | **本分叉 `INFINITE-VOLUME-EQUIV.md`** |
**(d)** | `m_{\rm lattice}/a\to C\in(0,\infty)$` | **分叉 4 R2** |
**(e)** | **有效质量序列的一致下界** | **分叉 4 R4** |

**⇒ 五个形式**互相等价**；选哪个都行。**

---

## §4 三条 `[U]` **互不重叠**（`[T]$`）

| 缺口 | 内容 | 不重叠的理由 |
|---|---|---|
**(H-UV)** | **UV：有效作用量系数对 `a$` 一致有界** | **纯 UV 量（`c_{\rm art}$`），与谱无关** |
**非平凡性** | **极限理论不是自由场/平凡** | **反例（分叉 4 §2.2）：自由 `U(1)$` Maxwell 满足 OS0–OS4 且非平凡，但 `\rho(T)=1$`** |
**`\rho(T)\lt1$** | **IR：谱隙** | **同上反例：非平凡 ⇏ 有隙** |

$$\boxed{\ \textbf{⇒ 三者独立；（H-UV）$\not\Rightarrow$ 非平凡性 $\not\Rightarrow$ }\rho(T)\lt1\ }$$

---

## §5 本分叉对第三条 `[U]` 的**约束**（`[T]$`，第 40–41 轮）

**本分叉的模型类终结定理（`THEOREM-MODEL-CLASS-CLOSURE.md`）：在 `M_fKM_f$` 框架（有限体积）内，能产生 `\rho(T)\lt1$` 的四条机制都被定量排除：**

$$\boxed{\ c_d\in\mathcal C=\{0\}\cup\Big\{\frac{2n\pi^2}{k}\Big\}\qquad\text{而}\qquad c_{\rm req}=\frac{6\pi^2}{11N}\notin\mathcal C\ }$$

**其中 `c_d$` 由 `m_{\rm lattice}\sim e^{-c_d\beta}$` 定义（`c_d=c_{\rm req}\iff` (d) 成立）。**

$$\boxed{\ \textbf{⇒ }[\rho(T)\lt1]\ \textbf{不能用模型类的四条机制达成；必须来自模型类之外}\ }$$

**⇒ 对分叉 4 的直接含义：其 `\rho(T)\lt1$` 的证明**不能**沿用任何「`V$` 的谱 + `K$` 的权重」型论证（那已被覆盖性表排除），必须用 `T_{\rm norm}$` 的**算子/谱**结构本身。**

---

## §6 三条 `[U]` 的**现状与可攻性**

| 缺口 | 现状 | 可攻性 |
|---|---|---|
**(H-UV)** | **极限值 `-1/12$` 精确已知；只缺非微扰达到性；单圈 `c^{(1)}$` 无幂次发散（`[C]$`）** | **非 Balaban 路线存在（单圈显式积分）** |
**非平凡性** | **强耦合 `[T]$`（簇展开）；弱耦合 `[U]$`** | **需 RG** |
**`\rho(T)\lt1$`** | **模型类四条机制全部排除（本分叉）** | **需框架外工具** |

---

## §7 整合链的**一句话**

$$\boxed{\ \begin{aligned}\textbf{(C1)+(C2)}\ \Longleftarrow\ &\big[\sup_a\|S_{\rm eff}(a)\|_{\rm local}\lt\infty\big]\quad\textbf{(UV 稳定性)}\\ +\ &\big[\text{极限理论非平凡}\big]\\ +\ &\big[\rho(T)\lt1\big]\quad\textbf{(IR 谱隙)}\end{aligned}}$$

**⇒ 三条之外，`(C1)$` 的全部 OS 公理封闭性与 `(C2)$` 的全部等价形式都是 `[T]$`。**

---

## §8 状态

| 件 | 判 |
|---|---|
**GAP-1 的定理 A** | **`[T]$`** |
**GAP-1 的定理 B（给定 (H-UV)）** | **`[T]$`** |
**`c_{\rm art}^{(0)}=-1/12$ 精确** | **`[T]$`** |
**(H-UV)** | **`[U]$`** |
**GAP-2 的五等价形式** | **`[T]$`** |
**三缺口独立（自由 Maxwell 反例）** | **`[T]$`** |
**`\rho(T)\lt1$** | **`[U]$`** |
**本分叉的约束（模型类可达集）** | **`[T]$`** |
**非平凡性** | **`[U]$`** |

---

## §9 下一手

**三条 `[U]` 中，(H-UV) 最接近可证**（极限值已知、单圈无发散）。

**⇒ 若分叉 3 攻下 (H-UV)，则 GAP-1 闭合；剩下非平凡性与 `\rho(T)\lt1$`。**

**本分叉可支援：核对分叉 4 的 `\rho(T)\lt1$` 的**算子论证**是否会隐式回到模型类（若是，则被 §5 挡住）。**

**（本文不证 Clay；与各分叉的边界见 `docs/FORK-COORDINATION.md`。）**

---

## ★★ 第 75 轮：本文**已被取代**（superseded）

**本文（第 42 轮）写的三缺口清单 `[(H-conv)] + [非平凡性] + [ρ(T)<1]` 已被后续工作取代：**

| 本文的说法 | **当前（第 74 轮）** | 依据 |
|---|---|---|
**三缺口** | **两缺口** | **分叉 4 R16–R17：非平凡性被 (I3f) 吸收（形式 (f) 的良定义性要求 `σ\gt0$`）** |
**`(H-conv)$`** | **`(I1)\equiv(H\text{-UV})$** | **第 71 轮：`(H-conv)$` 含「子列收敛（`[T]$`）」+ (I1)`[U]` + 非平凡性** |
**`ρ(T)\lt1$`** | **`(I3f):\ m/\sqrt\sigma\to C'$** | **分叉 4 R8/R10：方案无关形式** |

$$\boxed{\ \textbf{当前链}:\quad \textbf{(C1)+(C2)}\ \Longleftarrow\ \underbrace{\textbf{(I1)}\equiv\textbf{(H-UV)}}_{\textbf{UV}}\ +\ \underbrace{\textbf{(I3f)}}_{\textbf{IR}}\ }$$

**⇒ 本文的 S1–S9 装配逻辑**仍有效**（只是缺口名换了）；但其 §2 的**缺口计数**已过时。**

**⇒ 请以 `docs/FORK2-CLEAN-STATE.md` 与 `docs/REVISED-GAP-LIST.md` §74 为准。**
