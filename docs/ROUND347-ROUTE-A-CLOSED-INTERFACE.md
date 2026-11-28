# 第 347 轮：**路线 (a) 定案关闭** + **与 `(C1)(C2)$` 的精确接口**

**goal-a3fca033 第 12 轮。** 本轮关闭 goal 明列的工具 (a)，并把 (C1)(C2) 接口写成可引用的形式。

---

## A. 路线 (a)（RP + 红外界 ⇒ `m$` 下界）**不可能**（`[T]$`）

### A.1 谱表示恒等式

**转移矩阵 `T$` 自伴正、`0\le T\le1$`（`T/t_1$` 归一化），`T\Omega=\Omega$`。两点函数**

$$S_O(x)=\int_{[0,\infty)}e^{-\lambda x}d\nu_O(\lambda),\qquad \nu_O\ge0\ \text{有限（RP）},\quad \lambda_{\min}(O)=\inf{\rm supp}\,\nu_O .$$

**Fourier/Laplace：**

$$\widehat C_O(\kappa)=\int_0^\infty S_O(x)\,e^{-\kappa x}dx=\int\frac{d\nu_O(\lambda)}{\kappa+\lambda}\qquad(\kappa>0).$$

### A.2 方向性（与 [NOGO-spectral-route-cannot-give-gap.md](NOGO-spectral-route-cannot-give-gap.md) 同一机制）

**`\nu_O$` 支撑在 `[\lambda_{\min}(O),\infty)$` ⇒**

$$\widehat C_O(\kappa)\ \ge\ \frac{\nu_O([0,\infty))}{\kappa+\lambda_{\min}(O)}\qquad\Longrightarrow\qquad \boxed{\ \lambda_{\min}(O)\ \le\ \frac{\|\nu_O\|}{\widehat C_O(\kappa)}-\kappa\ }$$

**⇒ 任何形如 `\widehat C_O(\kappa)\le C(\kappa)$`（"红外界"）的界，代入即得**

$$\lambda_{\min}(O)\ \le\ \frac{\|\nu_O\|}{C(\kappa)}-\kappa .$$

$$\boxed{\ \textbf{红外界（无论 FSS / DLS / Fröhlich 型）只能给质量的\textbf{上界}，给不出下界}\ }$$

**⇒ goal 路线 (a)「导出 `\widehat C(k)$` 的红外界、再导出 `m$` 的下界」**在数学上不可能**。若要下界，必须用 `\widehat C_O$` 的**下界**，那需要完全不同的信息（且 `\widehat C$` 下界只能来自对 `\nu_O$` 的**上界**知识）。**

**⚠️ 这条与第 334 轮的定理 B' 一致（B' 用的是 `S_O(x)$` 的**衰减**，不是 `\widehat C$`）。**

---

## B. 与 `(C1)(C2)$` 的精确接口（本 goal 的核心产出）

### B.1 记号

- **`T_{\Lambda,a}$`：有限空间格点 `\Lambda=\mathbb Z_L^3$`、时间步长 `a=a_t$` 的转移矩阵；**
- **`\lambda_{\min}(\Lambda,a):=\inf\{-\ln(t_r/t_1)\}=\inf{\rm supp}\,\nu_\Omega$`（全谱）。**

### B.2 接口陈述（`[T]$`）

$$\boxed{\ \textbf{(C2)}\iff \exists\,m_0>0:\ \forall L,\ \forall a:\quad \lambda_{\min}(\Lambda,a)\ \ge\ a\,m_0\ }$$

**理由：`T=e^{-aH}$` ⇒ `-\ln(t_r/t_1)=a(E_r-E_0)$ ⇒ `\lambda_{\min}=a\cdot\inf{\rm spec}(H\setminus\{0\})=a\,m_{\rm phys}$。**

**（这一步只用 `T$` 自伴正 + 谱表示，不需要紧性——第 338 轮已并。）**

### B.3 与指数聚类（定理 A+B'）的关系

$$\boxed{\ \textbf{(C2)}\iff \forall L,\forall a:\quad \big|S_O(x)\big|\le\|O\|^2e^{-\lambda_{\min}(\Lambda,a)\,x}\ \ (\forall O,\forall x)\ }$$

**⇒ 「指数聚类」与「质量隙」是**同一命题**（第 334 轮已证），**所以本 goal 的产出 = 把 (C2) 精确翻译成 `L$`-一致的指数衰减率下界问题。**

### B.4 与 `(C1)$` 的关系

- **(C1)（连续极限存在）**需要：OS 公理沿 `a\to0$` 封闭（fork-2 的 `C1-OS-CLOSURE.md`：OS1/OS2/OS3 已 `[T]$`）+ `(H-conv)$`（Balaban 型）。
- **本 goal 不碰 (C1)；但 (C2) 的 `L$`-一致性是 (C1) 的**必要**输入（否则极限理论无质量).**

---

## C. 本 goal 的完整成绩单

| 目标条目 | 结果 |
|---|---|
**(a) RP + 红外界 ⇒ `m$` 下界** | **`[T]$` 不可能（§A）** |
**(b) `L$`-一致转移矩阵谱隙** | **电区 `[T]$`（定理 J）；磁区 `[C]$`；中间 `[U]$`** |
**(c) 严格单步 RG/blocking** | `[U]$`（本会话无工具）** |
**指数聚类不等式（连续谱版）** | **`[T]$`（定理 A）** |
**聚类 ⇒ 隙（反向）** | **`[T]$`（定理 B'）** |
**`(C2)\iff` 聚类** | **`[T]$`（§B.3）** |
**连续极限 `m_{\rm phys}>0$**` | **`[U]$`（被 `jm$` 截断挡住）** |

---

## D. 诚实结论：**在给定约束下已达边界**

**三条约束同时作用：**

1. **「不碰 `jm\to\infty$`」** ⇒ 无法验证 `V$` 的二重简并是否解除 ⇒ 连续极限不可判定；
2. **「不依赖 `jm$` 截断的数值」** ⇒ 只有 `jm=6$` 可用（`\beta\le3$` 可靠）；
3. **算力上限 10 分钟** ⇒ `L\ge2$` 的 4D 格点（`64$` 链、`d^{64}$` 态）不可算。

**⇒ 这不是「没找到」，而是**缺口被精确化为两个具体对象**：**

$$\boxed{\ \textbf{缺口 1}:\ \text{谷区（}\beta_s\approx6\text{）的非微扰控制};\qquad \textbf{缺口 2}:\ jm\to\infty\ \text{的谱结构（本 goal 排除）}$$
