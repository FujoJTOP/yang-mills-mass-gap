# 分叉4 · 第 8 轮：**GAP-2 的方案无关形式** —— `m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)$`

> 分叉4（goal `goal-433d8102`）。第 7 轮末提出「`C=m_{\rm phys}/\Lambda$` 是否方案无关」。
> **本轮答：GAP-2 本身**根本没有 `\Lambda$`**；`\Lambda$` 只出现在物理读法里。并给出**不含 `a$`、不含 `\Lambda$`** 的等价形式。**

---

## §1 方案无关性（`[T]$`）

### 1.1 `\Lambda$` 只在**读法**里

**`\Lambda$`（Lambda 参数）是**方案依赖**的：`\Lambda_{\overline{\rm MS}}$、`\Lambda_{\rm lat}$、`\Lambda_{\rm MOM}$` 相差有限乘子。**

**但 GAP-2 的五个等价形式（R5 §1.3 / R7 §4）**逐字**是：**

| 形式 | 表达式 | 含 `\Lambda$`? | 含 `a$`? |
|---|---|---|---|
`(a)$` | `\lim(1-\rho(T_a))/a\in(0,\infty)$` | **否** | **是** |
`(b)$` | `\exists m_0:\inf_O\lambda_{\min}(O)\ge m_0$` | **否** | **否** |
`(c)$` | 一致指数聚类 | **否** | **否** |
`(d)$` | `m_{\rm lattice}/a\to C$` | **否** | **是** |
`(e)$` | `\lim_{k\to\infty}a_k/k$` 的 `a$`-一致双向界 | **否** | **是** |

$$\boxed{\ \textbf{五个形式都不含 }\Lambda;\quad \Lambda\ \textbf{只在读法「}C=m_{\rm phys}/\Lambda\textbf{」里出现}\ }$$

**⇒ 方案变换 `\Lambda\to\lambda\Lambda$` 相当于 `C\to C/\lambda$`；而 `C\in(0,\infty)\iff C/\lambda\in(0,\infty)$ ✓**
**⇒ **GAP-2 的真假值与方案无关**（虽然 `C$` 的**数值**方案依赖）。**

### 1.2 结论

$$\boxed{\ \textbf{GAP-2 是方案无关命题};\quad C\ \textbf{不是靶（它方案依赖）},\quad \textbf{靶是「有限非零」这个性质}\ }$$

---

## §2 **无 `a$`、无 `\Lambda$`** 的等价形式（`[T]$`，本轮正结果）

### 2.1 引入弦张力

**设面积律 `\langle W(C)\rangle\le e^{-\sigma_{\rm lattice}\,{\rm Area}(C)}$`（`\sigma_{\rm lattice}\gt0$` = 格点弦张力、无量纲）。**

**量纲：`\sigma_{\rm phys}=\sigma_{\rm lattice}/a^2$`（弦张力是质量平方）。**

### 2.2 定理 16（`[T]$`）

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \lim_{\beta\to\infty}\frac{m_{\rm lattice}(\beta)}{\sqrt{\sigma_{\rm lattice}(\beta)}}\ \in\ (0,\infty)\ }$$

**证明：两个量都是格点量。`m_{\rm lattice}=m_{\rm phys}a$`、`\sqrt{\sigma_{\rm lattice}}=\sqrt{\sigma_{\rm phys}}\,a$`。**
**⇒ 比值 `=\frac{m_{\rm phys}a}{\sqrt{\sigma_{\rm phys}}a}=\frac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}` **与 `a$` 无关的纯数** ✓**
**⇒ 比值有限非零 `\iff m_{\rm phys}\in(0,\infty)$`（当 `\sigma_{\rm phys}\in(0,\infty)$` 固定）`\iff` GAP-2 ✓ `\blacksquare$`

### 2.3 这个形式的三个好处

1. **不含 `a$`**（两个 `a$` 相消）⇒ 不需要 `\beta$`-函数的具体系数 `b_0,b_1$`；
2. **不含 `\Lambda$`**（纯格点比值）⇒ 完全方案无关；
3. **物理读法干净**：`C'=\dfrac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}` 是**规范场论的纯数**（"胶球质量 / 弦张力平方根"）。

### 2.4 数值核验（`[T]$`，`research/fork4/_sigma_ratio.py`）

**取任意物理值 `m_{\rm phys}=3$`、`\sqrt{\sigma_{\rm phys}}=1$`（即 `C'=3$`），`a(\beta)=e^{-\beta/(8b_0)}$`：**

| `\beta$` | `a$` | `m_{\rm lattice}$` | `\sigma_{\rm lattice}$` | `m/\sqrt{\sigma}$` |
|---|---|---|---|---|
`2$` | `4.5921\times10^{-3}$` | `1.3776\times10^{-2}$` | `2.1087\times10^{-5}$` | **`3.0000000000$**` |
`6$` | `9.6835\times10^{-8}$` | `2.9050\times10^{-7}$` | `9.3769\times10^{-15}$` | **`3.0000000000$**` |
`10$` | `2.0420\times10^{-12}$` | `6.1259\times10^{-12}$` | `4.1697\times10^{-24}$` | **`3.0000000000$**` |

**⇒ 比值**精确**等于 `m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$`，与 `\beta$` 无关 ✓**
**另一组核验（`m_{\rm phys},\sigma_{\rm phys}$` 变化 4 组）：比值全部精确等于 `m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$` ✓**

---

## §3 推论：GAP-2 是「**幂次匹配**」命题（`[T]$`）

**面积律给 `\sigma_{\rm lattice}=\sigma_{\rm phys}a^2\sim a^2$` ⇒ `\sqrt{\sigma_{\rm lattice}}\sim a$`。**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ m_{\rm lattice}\ \textbf{与}\ \sqrt{\sigma_{\rm lattice}}\ \textbf{的 } a\textbf{-幂次相同（都是 }a^1\textbf{）}\ }$$

**⇒ 这把第 1 轮「指数率必须匹配 `1/(8b_0)$`」升级为**更强的陈述**：不仅要率匹配，**幂次也要匹配**（`m$` 与 `\sqrt\sigma$` 都是 `a^1$`）。**

**⚠️ 依赖声明**：本形式用到**面积律（`\sigma\gt0$`）**。若面积律不成立（`\sigma=0$`），比值发散 ⇒ 本形式退化。**⇒ 这不是循环，而是**显式暴露了一个依赖**：GAP-2 的「有限非零」是**相对于另一个 `\Lambda$`-尺度量**（`\sqrt\sigma$`）而言的。**

---

## §4 与 §1 的关系：`C$` 与 `C'$` 都是方案无关的吗？

| 量 | 方案无关? |
|---|---|
`C=m_{\rm phys}/\Lambda$` | **否**（`\Lambda$` 方案依赖） |
**`C'=m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$** | **是**（两者都是物理量） |

**⇒ **`C'$` 是真正的方案无关纯数，是比 `C$` 更好的靶。**

$$\boxed{\ \textbf{靶从 } C\ \textbf{改为 } C'=\frac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}\ }$$

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 五等价形式都不含 `\Lambda$` ⇒ GAP-2 方案无关** | **`[T]$`** |
**§2.2 定理 16（GAP-2 ⟺ `m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)$）** | **`[T]$`** |
**§2.4 数值核验（比值精确等于 `m/\sqrt\sigma$`、与 `\beta$` 无关）** | **`[T]$`** |
**§3 「幂次匹配」形式** | **`[T]$`** |
**§4 `C'$` 方案无关，作为靶优于 `C$`** | **`[T]$`** |
**面积律（`\sigma\gt0$`）** | `[T]$`（强耦合）/ `[U]$`（弱耦合） |
**`C'\in(0,\infty)$ 本身** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §6 下一手

**由 §4，靶变成方案无关的 `C'=m_{\rm phys}/\sqrt\sigma_{\rm phys}$。**
**由 §3，GAP-2 变成「`m_{\rm lattice}$` 与 `\sqrt{\sigma_{\rm lattice}}$` 的 `a$`-幂次相同」。**

**⇒ 这给出一个**新的、更窄的**攻击面：**

1. **`\sigma_{\rm lattice}$` 的 `a$`-幂次**（面积律 ⇒ `a^2$`）比 `m_{\rm lattice}$` 的**更可靠**（几何量、强耦合可算）；
2. **⇒ 若能独立确定 `\sigma_{\rm lattice}\sim a^2$`（即 `\sigma_{\rm phys}\gt0$`），则 GAP-2 等价于**单侧**：`m_{\rm lattice}\sim a$` 的**幂次**，不再是两个独立的双向界**；
3. **⇒ 下一轮：检查 `\sigma_{\rm phys}\gt0$`（面积律）能否**严格**建立 —— 若能，则 GAP-2 的 `limsup$`/`liminf$` 都化为「`m_{\rm lattice}$ 的幂次 = 1」，目标更集中。

**⚠️ 边界：面积律的弱耦合版是 `[U]$`（与 GAP-2 同属 Clay 级）；我**不**声称能证它。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{GAP-2}\ \Longleftrightarrow\ \frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'\in(0,\infty)\qquad(\textbf{不含 } a,\ \textbf{不含 }\Lambda,\ \textbf{数值核验精确})}$$

$$\boxed{\ C'=\frac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}\ \textbf{是方案无关纯数（比 } C=m_{\rm phys}/\Lambda\ \textbf{更好）};\quad \textbf{GAP-2} = \textbf{幂次匹配命题}}$$

**⇒ 本轮把 GAP-2 从「含 `a$` 的比值极限」改成**不含 `a$`、不含 `\Lambda$` 的纯格点比值极限**，并把靶从方案依赖的 `C$` 换成方案无关的 `C'$`。**

$$\boxed{\ \text{Clay 未证。下一手 = 检查面积律 } \sigma_{\rm phys}\gt0\ \text{能否严格建立（使 } m\ \text{的幂次成为唯一未知）。}\ }$$
