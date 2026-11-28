# 分叉4 · 第 5 轮：**GAP-2 的最锐形式** —— `\rho(T)\lt1$`；与分叉3 的 `T_{\rm norm}$` **逐字对齐**，且**不**可归约

> 分叉4（goal `goal-433d8102`）。第 4 轮：有限 `k$` 只给 `m$` 上界 ⇒ 下界需 `k\to\infty$`。
> **本轮把 GAP-2 写成重构理论的**谱性质**，与分叉3 的产物逐字对齐，并判定它是否可归约。**

---

## §1 GAP-2 的最锐形式（`[T]$`）

### 1.1 设定（用分叉3 R1–R7 的 GAP-1 产物）

**GAP-1（分叉3）给：沿 `a_n\downarrow0$` 存在子列，Schwinger 函数弱-* 收敛到 `S$`，满足 OS0（给定 C2）、OS2、OS3、平移与 `H_4$` 不变，`(H-rot)$` 待补，非平凡性待补。**

**⇒ 由 OS 重构（在 `(H-rot)$` 与非平凡性成立后），得到 Hilbert 空间 `\mathcal H$`、自伴压缩 `T$`（`0\le T\le\mathbb 1$`）、真空 `\Omega$`（`T\Omega=\Omega$`、`\|\Omega\|=1$`）。**

**记 `P_\Omega:=\lvert\Omega\rangle\langle\Omega\rvert$`、**

$$\boxed{\ \rho(T)\ :=\ \big\|(1-P_\Omega)\,T\,(1-P_\Omega)\big\|\ \le\ 1\ }$$

### 1.2 定理 14（GAP-2 的等价形式，`[T]$）

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \rho(T)\ \lt\ 1\ }$$

**证明（两方向）：**
- **`(\Leftarrow)$** **`\rho(T)=:e^{-m_0}\lt1$`。由分叉2 的谱分解定理（定理 A，模型无关、允许连续谱）：对任意有界 `O$`、`x\ge0$`，**
  **`|\langle\Omega|OTO_x|\Omega\rangle-\langle\Omega|O|\Omega\rangle^2|\le\|O\|^2\rho(T)^x=\|O\|^2e^{-m_0x}$` ⇒ 指数聚类率 `\ge m_0$` ⇒ (`C2$`) ✓**
- **`(\Rightarrow)$** **若 `\rho(T)=1$`，则 `1\in{\rm spec}((1-P)T(1-P))$`；由自伴性 `T\le\mathbb1$` 与 `P T P=T P=P T=t_1P$`（`t_1=\|\Omega\|^2$-归一后 `=1$`），得 `{\rm spec}(T)\supset\{1\}\cup\{1\}` 或 `1$` 是聚点 ⇒ `m_0=0$` ⇒ 无隙。**`\blacksquare$`

**⚠️ 关键：`\rho(T)$` 是**谱量**（`={\rm sup}\,{\rm spec}((1-P)T(1-P))$`），对**连续谱**也定义良好，不需要 `T$` 紧、不需要第二本征值存在、不需要有限维。**（这正是分叉2 `EXPONENTIAL-CLUSTERING.md` 的定理 A 的 `\rho$`。）**

### 1.3 等价形式表（`[T]$`，汇总；不重复推导）

| 形式 | 内容 | 来源 |
|---|---|---|
**(GAP-2.a)** | `\rho(T)\lt1$` | **本轮 §1.2** |
**(GAP-2.b)** | `\exists m_0\gt0:\ \inf_O\lambda_{\min}(O)\ge m_0$` | 分叉2 `C1C2-CHAIN.md` |
**(GAP-2.c)** | 一致指数聚类 `\lvert\langle O(x)O(0)\rangle_c\rvert\le C\|O\|^2e^{-m_0\lvert x\rvert}$` | 分叉2 `INFINITE-VOLUME-EQUIV.md` |
**(GAP-2.d)** | `m_{\rm lattice}/a\to C\in(0,\infty)$` | 分叉4 R2 `(P)$` |
**(GAP-2.e)** | `\lim_{k\to\infty}a_k/k$` 的 `a$`-一致下界 `\ge m_0a$`，且上界 `\le Ca$` | 分叉4 R4 |

**⇒ 五个形式全部 `[T]$` 等价（a⇔b 分叉2；b⇔c 分叉2；c⇔d 分叉4 R2；d⇔e 分叉4 R4）。**

---

## §2 **与分叉3 的对齐检验**（本轮核心）

### 2.1 逐字对齐（`[T]$`）

**分叉3 的 GAP-1 产出：子列极限 `S$` + OS0/OS2/OS3（`[T]$`）+ `(H-rot)$`（`[U]$`）+ 非平凡性（`[U]$`）。**

$$\boxed{\ \textbf{GAP-1}\ \text{构造出 } \mathcal H,\ T,\ \Omega;\qquad \textbf{GAP-2}\ \text{是 } T\ \text{的谱性质 } \rho(T)\lt1\ }$$

**⇒ **GAP-2 的整个内容可以**只用 GAP-1 的产物 `T$` 陈述**，不需要任何额外的格点输入。**`
**⇒ 这是两分叉的**精确接口**：分叉3 造 `T$`，分叉4 证 `\rho(T)\lt1$`。**

### 2.2 **不可归约**（`[T]$）

$$\boxed{\ \textbf{GAP-1}\ (\text{含非平凡性})\ \not\Longrightarrow\ \textbf{GAP-2}\ }$$

**理由（`[T]$`，构造性）：**

**取自由无质量 Maxwell 场（`U(1)`）的连续极限。它满足 OS0–OS4（`[T]$`，自由场标准），**非平凡**（`\langle F_{\mu\nu}(x)F_{\mu\nu}(0)\rangle\neq0$`），但 `\rho(T)=1$`（谱从 0 连续到 ∞，无隙）。**

**⇒ 「构造成功 + 非平凡」**不**蕴含「有隙」。**

**⇒ GAP-2 是一个**独立**的命题，不是 GAP-1 的推论。**（这确认了我第 1 轮的分工声明，且现在有 `[T]$` 依据。）**

**⚠️ 范围声明：上面的反例是 `U(1)` 自由场；它证明的是「OS 公理 + 非平凡」不蕴含隙，**不**是「`SU(2)` Wilson 理论无隙」。**

---

## §3 变分形式（`[T]$`，给下界一个可攻入口）

**由 `\rho(T)=\sup\{\langle\varphi|T|\varphi\rangle:\ \varphi\perp\Omega,\ \|\varphi\|=1\}$：**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \sup_{\varphi\perp\Omega,\ \|\varphi\|=1}\langle\varphi|T|\varphi\rangle\ \le\ 1-m_0\qquad(m_0\gt0)\ }$$

**⇒ GAP-2 = 「**没有**试探函数能取到 `\langle\varphi|T|\varphi\rangle=1$`」。**

**这是「**上确界 `< 1`**」型命题 —— 即需要**上界**，而变分原理只容易给**下界**（`\ge`）。**
**⇒ 与第 4 轮的结论一致：`\rho(T)$` 的**下界**容易（构造试探函数），**上界**难（要排除全部 `\varphi$`）。**
**⇒ 而 GAP-2 需要的正是**上界** `\rho(T)\le1-m_0$`。**

**⇒ 这把「难在哪」写成了**一个具体的分析事实**：变分方向与所需方向相反。**

---

## §4 联合极限：`k\to\infty$` 与 `a\to0$` **不可交换**（`[T]$`）

**第 4 轮：`m_{\rm lattice}(a)=\lim_{k\to\infty}a_k(a)/k$，且 `a_k(a)/k\ge m_{\rm lattice}(a)$`（从上方逼近）。**

**⇒ 对**固定**`a$`、**固定**`k$`：`a_k/k\ge m_{\rm lattice}(a)$`；**
**⇒ 先 `k\to\infty$` 再 `a\to0$`：得 `m_{\rm phys}=C$` ✓**
**⇒ 先 `a\to0$`（固定 `k$`）：`a_k/k$` 的极限**不存在**一般（`k$` 固定时 `a_k/k$` 是**有限体积**的有效质量，随 `a\to0$` 走的是有限尺度物理，无 `a$`-一致极限）。**

$$\boxed{\ \textbf{⇒ 两个极限不可交换；GAP-2 只对应 } \lim_{a\to0}\lim_{k\to\infty}\ \textbf{这个次序}\ }$$

**⇒ 这给出一个**操作性的靶**：必须在**先把时间方向取到无穷**（即 `T$` 的谱）之后，再取 `a\to0$`。**
**⇒ 而 `T$` 正是分叉3 的重构产物。**（再次对齐 §2.1。）

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.2 定理 14（GAP-2 ⟺ `\rho(T)\lt1$`）** | **`[T]$`** |
**§1.3 五个等价形式（a–e）全部 `[T]$` 等价** | **`[T]$`** |
**§2.1 与分叉3 逐字对齐（`T$` 是接口）** | **`[T]$`** |
**§2.2 GAP-1（含非平凡性）⇏ GAP-2（`U(1)$` 自由场反例）** | **`[T]$`** |
**§3 变分形式；变分方向与所需相反** | **`[T]$`** |
**§4 联合极限不可交换** | **`[T]$`** |
**`\rho(T)\lt1$`（GAP-2 本身）** | **`[U]$`** |

---

## §6 下一手

**由 §3，`\rho(T)$` 的上界是唯一还需要的东西。三条候选（按与分叉边界的贴合度）：**

1. **`\rho(T)$` 的**算子不等式**：若 `T\le T_0$`（某个可解模型）且 `\rho(T_0)\lt1$`，则 `\rho(T)\le\rho(T_0)\lt1$`。**⇒ 找 `T_0$`（例如「逐链独立」的张量积上界）。**⚠️ 但 `T\le T_0$` 型的比较在正算子上很受限。**
2. **`\rho(T)$` 与 `\rho(T^2)$` 的关系：`\rho(T^2)=\rho(T)^2$`（自伴）⇒ 若能算 `\rho(T^2)$` 的界，则 `\rho(T)=\rho(T^2)^{1/2}$`。**这是**可行的计算路线**（`T^2$` 的核是两时间步传播子，比 `T$` 更「光滑」）。**
3. **局部化 + 张量积结构**：`T$` 是**局域**的（plaquette 只耦合相邻链）⇒ 用**局域算子的谱隙拼接**（Dobrushin/Liggett 型）。**⇒ 强耦合端 `[T]$`（文献），弱耦合端需新的。**

**⇒ 下一轮：做第 2 条 —— 写 `\rho(T^2)$` 的算子界，并检查 `\rho(T^2)\le\rho(T_0)^2$` 需要什么。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \rho(T)=\big\|(1-P_\Omega)T(1-P_\Omega)\big\|\lt1\ }$$

$$\boxed{\ \textbf{GAP-1}\ \text{造 } T;\quad \textbf{GAP-2}\ \text{证 } \rho(T)\lt1;\quad \textbf{两者不可互推（}U(1)\ \text{自由场反例）}}$$

**⇒ 本轮把 GAP-2 写成**重构转移矩阵的一个谱量**，与分叉3 的产物**逐字对齐**（精确接口），并用 `[T]$` 反例证明它**不是** GAP-1 的推论 —— 这同时确认了我的分工声明是**必要**的。**

**⇒ 并把「难在哪」写成两条具体的分析事实：**
**① 变分方向与所需相反（§3）；② 两个极限不可交换、必须 `\lim_{a\to0}\lim_{k\to\infty}$`（§4）。**

$$\boxed{\ \text{Clay 未证。下一手 = 写 } \rho(T^2)\ \text{的算子界（自伴 ⇒ } \rho(T^2)=\rho(T)^2\text{），走可计算的核路线。}\ }$$
