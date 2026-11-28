# 分叉4 · 第 57 轮：**两族分类 + `(I3f)$` 的 `limsup$` 侧归约到**面积律**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 57 轮 · 2026-11-28
> 状态: `[T]`（两族分类）+ `[T]`（`limsup$` 侧归约） · 前置: `FORK4-R37`（L14）、`FORK4-R38`（体积）、`FORK4-R16`（L11）、`FORK4-R31`（limsup 必要性）
> 若推翻某结论：无（新分类 + 归约）；**不涉及**已撤回命题

---

## §1 本轮试的**新**路线：**算子层正性改进（Harnack）**，并做一次**两族分类**

### 1.1 `[T]$ Harnack/收缩常数是**体积指数**的

**`T=M_fKM_f$`、`K(g,g')=\prod_{\ell=1}^{N}e^{\beta_tc_\ell}$`、`c_\ell\in[-1,1]$`。**

$$\operatorname{osc}(K)\ :=\ \frac{\sup K}{\inf K}\ =\ e^{2\beta_tN}\qquad(N=4L^4\ \textbf{条链})$$

**`[T]$ 数值（`research/fork4/_harnack_volume.py`）**：

| `L$` | `N=4L^4$` | `2\beta_tN$`（`\beta_t=2$`） | `\operatorname{osc}$` |
|---|---|---|---|
`1$` | `4$` | `16$` | `e^{16}=8.9\times10^{6}$` |
`2$` | `64$` | `256$` | `10^{111}$` |
`3$` | `324$` | `1296$` | `10^{563}$` |
`4$` | `1024$` | `4096$` | `10^{1779}$` |

$$\boxed{\ \textbf{⇒ Harnack / Birkhoff / Krein–Rutman 常数皆为 }e^{+O(N)}\ \textbf{（体积指数）};\quad \textbf{弱耦合端全部空洞}\ }$$

---

## §2 `[T]$ 两族分类（本轮的结构结论）

$$\boxed{\ \begin{aligned}
&\textbf{A 族：线性泛函 / 测试对象（含所有「算一个量」）}&\Longrightarrow\ \textbf{只给 }m\ \textbf{的上界}&\textbf{(L14)}\\
&\textbf{B 族：正性/收缩范数（Krein–Rutman, Birkhoff, Harnack, Doeblin）}&\Longrightarrow\ \textbf{体积指数 }e^{O(N)}&\textbf{(本轮)}
\end{aligned}\ }$$

**⇒ **A 族方向错**（`m$` 是极大值）、**B 族量级错**（体积指数）。两族**互补地**失效。**

**⚠️ 项目 Q1（红外界）/Q4（Bakry–Émery）/Q7 已从别的角度判过 B 族；本轮给的是**统一的体积理由**。**

---

## §3 ★ `[T]$ `(I3f)$` 的 `limsup$` 侧**归约到面积律**（本轮的**正**结果）

### 3.1 链条

$$\boxed{\ \textbf{面积律}\ (\sigma\gt0)\ \xrightarrow{\ \textbf{L11}\ }\ \textbf{非平凡}\ \xrightarrow{\ \textbf{R31}\ }\ \limsup_{a\to0}\frac{m}{a}\ \lt\ \infty\ }$$

**逐步（均已落文档）：**
1. **L11（`FORK4-R16` 定理 21）**：面积律 ⇒ 非平凡（自由 Gaussian 是周长律，与面积律不相容）。
2. **R31（第 31 轮）**：`m/a\to\infty$`（即 `m_{\rm phys}=\infty$`）⇒ `{\rm spec}H=\{0\}$` ⇒ 只有真空、`n$`-点函数因子化 ⇒ **平凡**。
   **⇒ 逆否：非平凡 ⇒ `\limsup m/a\lt\infty$`。**

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{的 } \limsup\ \textbf{侧} = \textbf{L11 的结论};\quad \textbf{它只依赖一个输入}:\ \sigma\gt0\ }$$

### 3.2 这把 `(I3f)$` **劈成两半**

$$\boxed{\ (I3f)\ =\ \underbrace{\big[\sigma\gt0\big]}_{\textbf{面积律}}\ +\ \underbrace{\Big[\liminf\frac{m}{a}\gt0\Big]}_{\textbf{Clay 质量隙}} }$$

| 半边 | 归约到 | 状态 |
|---|---|---|
**`\limsup m/a\lt\infty$** | **面积律 `\sigma\gt0$`** | **`[T]$`（L11+R31）；面积律本身弱耦合 `[U]$`** |
**`\liminf m/a\gt0$** | **Clay 质量隙** | **`[U]$`** |

**⚠️ 这不缩小 `(I3f)$` 的实质（`\liminf$` 侧是 Clay 本身），但它把**两个不同性质的半边分开**，且证明 `\limsup$` 半边**不是** Clay 级的（它只差面积律）。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 Harnack 常数 `e^{2\beta_tN}$`（体积指数）** | **`[T]$`** |
**§2 两族分类（A 族方向错 / B 族量级错）** | **`[T]$`（结构）** |
**§3 面积律 ⇒ `\limsup m/a\lt\infty$** | **`[T]$`（L11 + R31）** |
**§3 `(I3f)$` 劈成 `[\sigma\gt0] + [\liminf\gt0]$** | **`[T]$`** |
**§3 面积律（弱耦合）** | **`[U]$`** |
**§3 `\liminf$` 侧** | **`[U]$`（Clay）** |

---

## §5 下一手

**由 §3，`(I3f)$` 的一半已归约。剩下的 `\liminf$` 侧是 Clay 本身。**

**⇒ 下一轮试**新的一类**：既非 A 族（线性泛函）、也非 B 族（收缩范数）——**

**候选：「**非线性能量 / 输运**」**：在 `T$` 的**谱测度空间**上做一个**变分**（例如 Wasserstein 梯度流、或 `T$` 的 Bakry–Émery **在谱测度上**而非在配置空间上）。**

**⚠️ 项目已试过 OT/Wasserstein（Q7 的 Fisher–Rao 给的是同方向 `Var\ge1/I$`）。**⇒ 若又撞同一方向，则明确记录「第三族也失效」。

**另一候选（更具体）：把 `L14$` 的 `\sup_{A,B}$` 换成 `\sup$` 在**算子单调凸函数**上（如 `\log\det$`、`{\rm Tr}$`），看能否避开「给一个 `A,B$`」的陷阱。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{两族分类}:\ A\ \textbf{族（线性泛函）= 只得上界（L14）};\ B\ \textbf{族（正性范数）= 体积指数 }e^{O(N)}\ }$$

$$\boxed{\ \textbf{面积律}\Rightarrow\limsup\frac{m}{a}\lt\infty;\qquad (I3f)=\big[\sigma\gt0\big]+\Big[\liminf\frac{m}{a}\gt0\Big]\ }$$

**⇒ 本轮把 `(I3f)$` **劈成两半**：`\limsup$` 半边只差**面积律**（不是 Clay 级），`\liminf$` 半边是 Clay 本身。**

**⇒ 并给出**两族分类**：A 族方向错、B 族量级错。**

$$\boxed{\ \text{Clay 未证。}\ \liminf\ \text{侧仍 }[U].\quad \textbf{下一手}:\ \textbf{第三族（非线性/算子单调凸）}.\ }$$
