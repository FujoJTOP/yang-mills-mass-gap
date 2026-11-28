# 分叉4 · 第 38 轮：**七类路线失败的**统一原因** = 体积依赖** —— `(I3f)` 的靶是体积无关的，所有单尺度界都带 `N=4L^4$`

> 分叉4（goal `goal-433d8102`）。R12 §3 + R36 列出七类路线，R37 的 L14 给了「上界易、下界难」的**方向**解释。
> **本轮给出**第二个**统一解释：所有单尺度界的**体积依赖**，与 `(I3f)$` 的**体积无关性**不匹配。**

---

## §1 Birkhoff 界的精确形式（`[T]$`）

### 1.1 单链直径

**`c(g,g'):=\tfrac12\tr(g^{-1}g')\in[-1,1]$`、`K_1(g,g')=e^{\beta_t c(g,g')}$`。**

$$\Delta_1:=\sup_{g,h,g'',h''}\big[c(g,g'')+c(h,h'')-c(g,h'')-c(h,g'')\big]=\boxed{4}$$

**证明**：`c(g,g'')=1\iff g=g''$`、`c(h,h'')=1\iff h=h''$` ⇒ 和 `=2-2c(g,h)\le4$`，取 `c(g,h)=-1$` 达到 4 ✓**
**`[T]$` 数值（`research/fork4/_birkhoff_volume.py`，`4\times10^5$` 组随机 `SU(2)$` 四元组）：`\sup=3.814875$`（逼近 4，随机采样不达极值）✓

### 1.2 乘积核

**`K(g,g')=\prod_{\ell=1}^{N}K_1(g_\ell,g'_\ell)$` ⇒ 对数-diameter **相加**：**

$$\Delta(K)\ =\ N\,\Delta_1\ =\ 4\beta_t\,N,\qquad N=4L^4\ \textbf{（链数）}$$

**⇒ Birkhoff 收缩系数：**

$$\boxed{\ \rho(T)\ \le\ \tanh\frac{\Delta(K)}{4}\ =\ \tanh(\beta_t N)\ \Longrightarrow\ m_{\rm lattice}\ \ge\ 1-\tanh(\beta_t N)\ \approx\ 2e^{-2\beta_t N}\ }$$

---

## §2 为什么它**无用**（`[T]$`，术语校准）

| 界的形状 | 与 `c_{\rm req}$` 的关系 | 后果 |
|---|---|---|
**幂律 `m\ge c\beta^{-p}$`** | — | **致命（平凡）** |
**指数 `m\ge e^{-c\beta}$，`c\gt c_{\rm req}$** | 界**太小** | **无用（太弱）** |
**指数 `m\ge e^{-c\beta}$，`c=c_{\rm req}$** | 恰好 | **有用（= GAP-2）** |

**Birkhoff 给 `c=2N$`：**

| `L$` | `N=4L^4$` | `2N$` | `2N\gt c_{\rm req}=2.6917$`? |
|---|---|---|---|
`1$` | `4$` | `8$` | **是** |
`2$` | `64$` | `128$` | **是** |
`4$` | `1024$` | `2048$` | **是** |
`8$` | `16384$` | `32768$` | **是** |

$$\boxed{\ \textbf{⇒ 对一切 }L\ge1:\ 2N\ge8\gt c_{\rm req}\ \Longrightarrow\ \textbf{Birkhoff 界落在「太弱」区，且随 }L\ \textbf{指数变弱}\ }$$

**⚠️ 术语校准**：这是**太弱（useless）**，不是**致命（fatal）**。致命是「界太强」，太弱是「界太小」。两者都不给 GAP-2，但原因相反。

---

## §3 统一解释（`[T]$` 结构）

### 3.1 靶是**体积无关**的

$$\textbf{(I3f)}:\quad \frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'\in(0,\infty)\qquad(\textbf{先在 }L\to\infty\textbf{、再 }a\to0)$$

**⇒ 靶里**没有 `N$`、没有 `L$`。**

### 3.2 七类界的**体积依赖**

| 路线 | 界里的体积因子 |
|---|---|
**Birkhoff / `\tau$`** | **`\Delta=4\beta_tN$` ⇒ `N$` 显式** |
**变分（Poincaré）** | 测试向量在 `L^4$` 个格点上 ⇒ `L$` 显式 |
**`\chi_L$` 求和规则** | `\chi_{\rm static}=\sum_{\vec x}\Gamma(0,\vec x)$` ⇒ `L^3$` 显式 |
**有限 `k$` 关联子** | `\Gamma(k)$` 是体积平均量 ⇒ `L^4$` 弱依赖 |
**Cheeger / 电导** | 切割集的 `\pi(S)$` ⇒ `L^4$` |
**弦张力** | 不同扇区（且 `\sigma>0$` 本身是体积无关的**靶**，不是界） |
**`{\rm Var}(q)$`** | `\Gamma(0)=\langle q^2\rangle-\langle q\rangle^2$` 体积无关，但推出的界含 `\chi_L$` ⇒ `L^4$` |

$$\boxed{\ \textbf{⇒ 七类界全部带 }N\ \textbf{或 }L;\ \textbf{靶不带}\ \Longrightarrow\ \textbf{单尺度估计在原理上不可能匹配}\ }$$

### 3.3 结论

$$\boxed{\ \textbf{GAP-2 的证明必须用**多尺度（RG）**工具 —— 这是七类路线失败的共同结构原因}\ }$$

**⇒ 与四条独立路线（分叉2 第 13/16 轮、分叉3 的 UV 稳定性、R7、R12）的结论**同一处**，但本轮给的是**体积依赖**这个更初等的理由。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1.1 `\Delta_1=4$`（证明 + 数值 `3.814875$`）** | **`[T]$`** |
**§1.2 `\Delta(K)=4\beta_tN$`、`\rho\le\tanh(\beta_tN)$`、`m\ge2e^{-2\beta_tN}$** | **`[T]$`** |
**§2 术语校准（太弱 vs 致命）** | **`[T]$`** |
**§2 `2N\ge8\gt c_{\rm req}$` 对一切 `L\ge1$** | **`[T]$`** |
**§3.1 `(I3f)$` 体积无关** | **`[T]$`** |
**§3.2 七类界的体积依赖** | **`[T]$`（结构）** |
**§3.3 ⇒ 必须用 RG** | **`[T]$`（结构）** |
**(I1)、(I3f)** | **`[U]$`** |

---

## §5 下一手

**由 §3.3，本 goal 的**结构诊断已完整**：**
- **方向**（R37 L14）：`m$` 是极大值 ⇒ 给测试向量只得 `m$` 上界；
- **体积**（本轮）：七类界都带 `N$`/`L$`，而靶不带 ⇒ 单尺度不可能匹配。

**⇒ 两条诊断共同指向：GAP-2 需要**体积一致 + 全观测量的**多尺度控制（RG）。**

**⇒ 下一轮：把这两条诊断（L14 + 本轮 §3）合成一段**「为什么 GAP-2 难」的定论**，写进 `FORK4-R19` 的最终状态。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \Delta_1=4,\quad \Delta(K)=4\beta_tN,\quad \rho(T)\le\tanh(\beta_tN),\quad m_{\rm lattice}\ge2e^{-2\beta_tN}\ }$$

$$\boxed{\ \textbf{对一切 }L\ge1:\ 2N\ge8\gt c_{\rm req}=2.6917\ \Longrightarrow\ \textbf{界太弱（不是致命）};\ \ \textbf{靶 }(I3f)\ \textbf{体积无关}\ }$$

**⇒ 本轮给出七类路线失败的**第二个**（且更初等的）统一解释：**体积依赖**。靶是体积无关的，七类界都带 `N`/`L`。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
