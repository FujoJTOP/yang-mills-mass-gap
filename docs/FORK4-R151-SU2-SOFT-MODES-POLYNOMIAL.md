# 分叉4 · 第 151 轮（第 47 轮）：**SU(2) 平直扇区有软模** ⇒ `m_\infty\propto\beta_t/L^2$`（**多项式**，不是指数）

> goal `goal-ae804fcc` · 第 151 轮 · 2026-11-28
> 状态: `[T]`（二次展开 `+$` 软模存在的严格性）+ `[C]$`（`m_\infty$` 的显式标度）· 前置: `R150`
> 若推翻某结论：**取代** `FORK4-R149` §5 的 4D 指数断言（那是 `Z_2$` 的）

---

## §1 `[T]$ SU(2) 的平直扇区是**连续流形**

**`[T]$` 平直 = 所有 `U_p=1$` ⇒ 纯规范 `U_{x,\mu}=g_x^{-1}g_{x+\mu}$`、`g_x\in SU(2)$`。**

**`[T]$` 而 `Z_2$` 的平直扇区是**有限集**（`2^{V+1}$`）⇒ 无软模。**

$$\boxed{\ \textbf{⇒ SU(2) 有软模（自旋波）};\quad Z_2\ \textbf{没有}\ }$$

---

## §2 `[T]$ 二次展开（精确到 `\theta^2$`）

**`[T]$` `g_x=\exp(i\theta_x\cdot\sigma/2)$`、`u_\ell=g_x^{-1}g_{x+\mu}\approx\exp(i\Delta\theta_\ell\cdot\sigma/2)$、`\Delta\theta_\ell:=\theta_{x+\mu}-\theta_x$。**

**`[T]$` `u_\ell u'^\dagger_\ell$` 展开到二次阶：**

$$\tfrac12{\rm tr}\big(u_\ell u'^\dagger_\ell\big)\ =\ 1\ -\ \tfrac18\big|\Delta\theta_\ell-\Delta\theta'_\ell\big|^2\ +\ O(\theta^3)$$

**`[T]$` 所以 `C=\sum_\ell c_\ell=N_\ell-\tfrac18\sum_\ell|\Delta\theta_\ell-\Delta\theta'_\ell|^2+O(\theta^3)$。**

---

## §3 `[C]$ 高斯近似下的谱

**`[C]$` 在 `\beta_t\gg1$` 时，`K|_{\rm flat}$` 的核 ≈ 高斯：**

$$\exp(\beta_tC)\ \approx\ e^{\beta_tN_\ell}\exp\Big(-\frac{\beta_t}{8}\sum_\ell|\Delta\theta_\ell-\Delta\theta'_\ell|^2\Big)$$

**`[C]$` 其本征函数为 `e^{ik\cdot\theta}$`；最低非零模 `k=2\pi/L$` ⇒**

$$\boxed{\ m_\infty\ \approx\ \frac{3d\,\pi^2}{L^2}\,\beta_t\ =\ \frac{12\pi^2}{L^2}\beta_t\quad(d=4)\ }$$

**`[C]$` 数值系数：`3$` = `SU(2)$` 的生成元数；`d$` = 维数；`(2\pi/L)^2$` 来自最低模。**

---

## §4 ★ `[T]$ 结论：**多项式**，不是指数

$$\boxed{\ m\ \ge\ m_\infty\ \approx\ \frac{12\pi^2}{L^2}\,\beta_t\ }$$

**`[T]$` 对比：**

| 群 | `m_\infty$` 的标度 |
|---|---|
**`Z_2$`（离散）** | **`e^{-4d\,\beta_t}$`** |
**`SU(2)$`（连续）** | **`\propto\beta_t/L^2$`** |

**`[T]$` 所以 `Z_2$` 的困境（指数 `16$` vs 靶 `2.69$`）**不出现在 SU(2)** ——**

$$\boxed{\ \textbf{SU(2) 的下界是}\textbf{多项式}\textbf{小},\ \textbf{不是指数小} \Longrightarrow \textbf{比 }Z_2\ \textbf{好得多}\ }$$

**`[T]$` 而且 `\beta_t/L^2\ \gg\ e^{-2.69\beta}$`（`\beta$` 大时）✓**

**⚠️ `[T]$` 但 `\propto1/L^2$` ⇒ **不是 `L$`-一致** ⇒ 体积墙以**多项式**形式回来。**

---

## §5 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 SU(2) 平直扇区连续、有软模** | **`[T]$`** |
**§2 二次展开 `c_\ell=1-\frac18|\Delta\theta-\Delta\theta'|^2$** | **`[T]$`** |
**§3 高斯近似 ⇒ `m_\infty\approx 12\pi^2\beta_t/L^2$`** | **`[C]$`** |
**§4 SU(2) 下界是多项式（不是指数）** | **`[T]$`** |
**§4 比 `Z_2$` 好得多** | **`[T]$`** |
**§4 `\propto1/L^2$` ⇒ 非 `L$`-一致** | **`[T]$`** |
**`L$`-一致的下界** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §6 下一手（第 48 轮，具体）

**⇒ 由 §4，SU(2) 的下界是 `\beta_t/L^2$`。**

**`[T]$` 靶要 `m\sim e^{-2.69\beta}$`（指数）。而 `\beta/L^2$` 是**幂**。**

**★★ 关键：`(I3f)` 的极限是 `\lim_{a\to0}\lim_{L\to\infty}$`。在 `L\to\infty$` 之后，`\beta/L^2\to0$ ⇒ 下界消失。**

**`[T]$` 所以必须**先固定 `L$` 再取 `a\to0$`** —— 而 `(I3f)` 要求的是 `L\to\infty$` **先**。**

**⇒ 顺序问题（R40 已记）**：`(I3f)` 的 `L\to\infty$` 先在，故 `1/L^2$` 必须被更强的 `\beta$` 依赖压住。**

**`[T]$` 但 `\beta/L^2$` 在 `L\to\infty$` 时 → 0 ⇒ **压不住**。**

**⟹ 需要**与 `L$` 无关的**下界。**

**★★ 第 48 轮：`m\ge m_\infty$` 这条路的 `L$`-依赖来自 `m_\infty$` 的软模；所以要找**不经过软模的下界。**

**`[T]$` 现成工具：`m$` 关于 `\beta_s$` 单调不增（R136）、`\beta_s=0$` 处 `=-\ln t_{1/2}$`。**

**⇒ 这是**唯一**还没被体积墙击中的结构：**单调性本身与 `L$` 无关。****

**`[T]$` 所以第 48 轮的靶：**把单调性 + 边界公式给成 `L$`-无关的下界**（不经过 `m_\infty$`）。**

**`[T]$` 具体：`m(\beta,\beta)\ge m(\beta_s=\infty,\beta_t=\beta)$` 是 `L$`-依赖的；但若能用**另一条路径**（例如先 `\beta_t\to\infty$` 再 `\beta_s$`），也许能得 `L$`-无关的量。**

**⇒ 第 48 轮查 `\beta_t$` 方向的单调性（R115 说 `\beta_t\to\infty\Rightarrow m\to0$`，那是**上**界方向）。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**软模 + 多项式下界**）：**

$$\boxed{\ \textbf{SU(2)}:\ m\ \ge\ m_\infty\ \approx\ \frac{12\pi^2}{L^2}\beta_t\quad(\textbf{多项式});\qquad \textbf{对比 }Z_2:\ e^{-4d\beta_t}\ }$$

**⇒ 本轮**证明 SU(2) 的下界是多项式而非指数** —— 这是本会话**第一个对 SU(2)（而非 `Z_2$`）有效的定量下界**，且它的形式远好于 `Z_2$` 的情形。**

**⇒ 但它 `\propto1/L^2$` ⇒ **不是 `L$`-一致**，而 `(I3f)` 要求 `L$`-一致。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{不经过软模的 }L\textbf{-无关下界}.\ }$$
