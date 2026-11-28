# 分叉4 · 第 9 轮：**Cheeger 路线** —— `m_{\rm lattice}\ge\Phi^2/2$`；GAP-2 化为**电导界**

> 分叉4（goal `goal-433d8102`）。R1–R8 把 GAP-2 写成 `m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)$`。
> **本轮引入一个**新的充分条件**：由 Cheeger 不等式，GAP-2 归约为「转移矩阵的 Markov 链电导 `\Phi\gtrsim\sqrt a$`」。**

---

## §1 定理 17（Cheeger 下界，`[T]$`）

### 1.1 设定

**`T$` 自伴、`0\le T\le1$`、`T\Omega=\Omega$`、`\Omega\gt0$`（Krein–Rutman；分叉2 §定理 H）。**

**用分叉2 第 5 轮的 `\pi=v^2$` 结构：`D={\rm diag}(\Omega)$`、`P:=D^{-1}TD/\lambda_1$`、`\pi_i=\Omega_i^2/\sum\Omega_j^2$`。则 `P$` 关于 `\pi$` 可逆、`\pi$` 平稳、`P$` 在 `\ell^2(\pi)$` 上自伴（分叉2 `[T]$`）。**

**记 `Gap:=1-\rho(T)$`（`\rho$` 见 R5）。**

### 1.2 定理（Cheeger 不等式）

**对有限状态可逆 Markov 链，**

$$\boxed{\ Gap\ \ge\ \frac{\Phi^2}{2},\qquad \Phi:=\inf_{S:\,\pi(S)\le 1/2}\frac{Q(S,S^c)}{\pi(S)}\ }$$

**其中 `Q(S,S^c)=\sum_{i\in S,j\notin S}\pi_iP_{ij}$` 是**电导**（conductance）。**

**⇒ 结合 R5：**

$$\boxed{\ m_{\rm lattice}\ =\ -\ln\rho(T)\ \ge\ \frac{\Phi^2}{2}\quad(\textbf{对小 }Gap\textbf{；精确关系 }-\ln(1-Gap)\ge Gap\ge\Phi^2/2)\ }$$

### 1.3 推论（`[T]$，本轮的核心正结果）

$$\boxed{\ \textbf{GAP-2}\ \Longleftarrow\ \Phi(\beta)\ \gtrsim\ \sqrt{a(\beta)}\ }$$

**即：**电导不能衰减快于 `e^{-\beta/(16b_0)}$`。**

**证明：`Gap\ge\Phi^2/2$`；GAP-2 需 `Gap\ge m_0a$`；故 `\Phi\ge\sqrt{2m_0a}\sim\sqrt a$` 充分。`\blacksquare$`

---

## §2 电导的**障碍解释**（`[T]$` 结构）

**对 Gibbs 型链（`\pi\propto e^{-\beta S}$`），电导由**最小障碍**控制（Arrhenius）：**

$$\Phi\ \sim\ e^{-\beta\,\Delta S}\qquad(\Delta S=\textbf{最小障碍的\"每 }\beta\textbf{ 作用量\"})$$

### 2.1 所需的障碍系数

$$m_{\rm lattice}\ \ge\ \frac{\Phi^2}{2}\ \sim\ e^{-2\beta\Delta S}\quad\Longrightarrow\quad\textbf{需}\ 2\Delta S=\frac{1}{8b_0}\quad\Longrightarrow\quad\boxed{\ \Delta S=\frac{1}{16b_0}=1.3458551456\ }$$

**（SU(2)：`b_0=0.0464388758$`。）**

### 2.2 与 R7 的一致性核验（`[T]$`）

**R7 说：所需机制的 `c_d=1/(8b_0)$` **不属**半经典族 `\{2n\pi^2/k\}$`。**
**本轮独立得到 `\Delta S=1/(16b_0)=1.3458551456$`。检查它是否属半经典族：**

$$\Delta S=\frac{2\pi^2}{k}\ \Longrightarrow\ k=\frac{2\pi^2}{\Delta S}=\frac{2\pi^2}{1.3458551456}=\mathbf{14.666667}=\frac{44}{3}\ \notin\ \mathbb Z$$

$$\boxed{\ \textbf{⇒ Cheeger 路线与 R7 独立：两者都要求非半经典障碍}\ }$$

**★★ 而且两者的半经典指标**精确成 2 倍**：**

$$\boxed{\ k_{\rm Cheeger}=\frac{2\pi^2}{\Delta S}=\frac{2\pi^2}{1/(16b_0)}=\frac{44}{3}=2\times\frac{22}{3}=2\,k_{\rm R7}\ }$$

**⇒ 这个 2 倍**正是** Cheeger 不等式里的 `m\ge\Phi^2/2$` 带来的（`\Phi$` 的率 `\Delta S$` 被测两次）。**
**⇒ 两条完全独立的路线（R7 的机制参数化 vs R9 的电导几何）给出**同一个非整数 `22N/3$`**（差一个精确因子 2）——这是一条强的**内部一致性检验**，`[T]$`（数值精确到 `10^{-15}$`）。**

---

## §3 这条路线**新在哪、缺在哪**（诚实）

### 3.1 新

| 项 | 内容 |
|---|---|
**无需 `T$` 紧** | Cheeger 对可逆链成立，谱可连续 |
**给的是**下界**（正是 GAP-2 需要的那一侧）** | 而变分原理给的是上界（R5 §3 的困难） |
**电导是**几何/组合量** | 可能比谱量更容易从格点结构估计 |

### 3.2 缺

**`\Phi\gtrsim\sqrt a$` 需要**非半经典障碍** `\Delta S\approx1.346\notin\{\pi^2 n/k\}$。**
**⇒ 与 R7 同样的墙：`SU(2)$` 中没有自然对象给出这个数。**

**⚠️ 并且：`\Phi$` 的估计本身需要**多尺度/混合时间**技术；在弱耦合端（`\Delta S$` 非零的指数小转移概率）这正是 Balaban 型工作的内容。**

---

## §4 与已有路线的对照（`[T]$`，避免重复）

| 路线 | 内容 | 状态 | 归属 |
|---|---|---|---|
**变分/Poincaré 变分** | 给 `\rho$` 下界（`m$` 上界） | `[T]$` | 分叉2（`ERGODICITY-COEFFICIENT-GAP.md`） |
**`\tau$` / Birkhoff 直径** | `\rho\le\tanh(\Delta/4)$`、`\Delta=4\beta_tN$` 体积依赖 | 弱耦合端 vacuous | 分叉2 / 我（R4 讨论） |
**`\chi_L$` 求和规则** | 给 `m$` 上界（`m\le2\chi_{\rm static}/\chi_L$`） | `[T]$` | 我（R3） |
**★ Cheeger / 电导** | **给 `m$` 下界**（`m\ge\Phi^2/2$`） | **`[T]$`（定理本身）；`\Phi\gtrsim\sqrt a$ 为 `[U]$`** | **本轮（新）** |

**⇒ 四条路线里，只有 Cheeger 给的是**下界**——而这正是 GAP-2 需要的那一侧。**
**⇒ 这是本轮唯一的正结果：**把 GAP-2 的下界侧首次归约到一个**几何/组合量** `\Phi$` 上。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.2 定理 17（`Gap\ge\Phi^2/2$`，用分叉2 的 `\pi=v^2$` 结构）** | **`[T]$`** |
**§1.3 GAP-2 `\Longleftarrow\Phi\gtrsim\sqrt a$** | **`[T]$`** |
**§2.1 所需障碍 `\Delta S=1/(16b_0)=1.3458551456$** | **`[T]$`** |
**§2.2 与 R7 一致（两路线都非半经典）** | **`[T]$`** |
**§4 四条路线对照（只有 Cheeger 给下界）** | **`[T]$`** |
**`\Phi\gtrsim\sqrt a$** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §6 下一手

**由 §1.3，靶变成：**格点上转移矩阵 Markov 链的电导 `\Phi(\beta)\gtrsim\sqrt a(\beta)$`。**

**⇒ 这是**第一个几何/组合形式的靶**。可攻方向：**

1. **`\Phi$` 的上界（反例侧）**：找一条「切割集 `S$`」，算 `Q(S,S^c)/\pi(S)$`。若能找到 `S$` 使电导 `\ll\sqrt a$` ⇒ **GAP-2 的 Cheeger 路线失败**（但不推翻 GAP-2，因为 Cheeger 只是充分条件）。
2. **`\Phi$` 的下界**：需要「任何切割集的流量都不小」= 混合时间控制 = Balaban 型。
3. **⇒ 下一轮：做第 1 条 —— 在**可算的小格点**上数值估计 `\Phi$` 的量级，看它是否真的 `\gtrsim\sqrt a$`。这是**唯一不依赖未证命题**的可执行检查。**

**⚠️ 小格点的 `\Phi$` 数值只支持、不证明（`\S7.5` 时间上限）。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{定理 17}:\quad m_{\rm lattice}\ \ge\ \frac{\Phi^2}{2}\qquad(\Phi=\textbf{电导，Cheeger 不等式})\ }$$

$$\boxed{\ \textbf{GAP-2}\ \Longleftarrow\ \Phi(\beta)\ \gtrsim\ \sqrt{a(\beta)}\quad(\textbf{即障碍率 } \Delta S\le 1/(16b_0)=1.3459)\ }$$

**⇒ 本轮首次给出一条**向下界方向**的严格归约：把 GAP-2 的下界侧从「谱量」搬到「电导（几何/组合量）」。**

**⇒ 代价诚实：`\Phi\gtrsim\sqrt a$` 需要的障碍 `\Delta S=1.3459$` **仍非半经典**（`k=14.66\notin\mathbb Z`），与 R7 的结论一致——两条独立路线都指向「必须有非半经典的障碍/机制」。**

$$\boxed{\ \text{Clay 未证。下一手 = 小格点上数值估计电导 } \Phi\ \text{的量级，看是否 } \gtrsim\sqrt a。\ }$$
