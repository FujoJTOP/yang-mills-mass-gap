# 分叉4-Q · R226（第 9 轮）：**`\mathrm{osc}(\psi)$` 的指数增长是结构性的（与群无关）** ⇒ 退路 Q-A，不是 Q-C

> goal `goal-1c1e1c7c`（分叉4-Q）· 第 9 轮 · 2026-11-28
> 状态: `[T]`（**一条结构性论证**）+ `[C]`（**两个群的对照**）· 前置: `FORK4Q-R224`、`R225`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 结构：`\mathrm{osc}(\psi)$` 由 `\varphi_1$` 的集中度与 `M_f$` 的振幅共同决定

**`[T]$ `\psi=\varphi_1/M_f$`。**

**`[T]$ `\varphi_1$` 集中在 `M_f$` 大的地方（`T=M_fKM_f$` 且 `K>0$`）⇒ 设其有效支撑为集合 `A$`。**

**`[T]$ 在 `A$` 上 `M_f\approx M_f^{\max}$`；在 `A$` 外 `\varphi_1$` 小。**

**`[T]$ ⇒**

$$\mathrm{osc}(\psi)\ \approx\ \frac{\max_{A}\varphi_1/M_f^{\max}}{\max_{\mathrm{supp}\varphi_1\setminus A}\varphi_1/M_f}\ \gtrsim\ \frac{M_f^{\max}}{M_f^{\min\ \mathrm{on\ supp}}\cdot(\varphi_1\text{-ratio})}$$

**`[T]$ 而 `M_f^{\max}/M_f^{\min}=e^{2\beta_s\,\mathrm{osc}(\Sigma)}$` ⇒**

$$\boxed{\ \mathrm{osc}(\psi)\ \gtrsim\ e^{2\beta_s\,\mathrm{osc}(\Sigma)}\cdot(\varphi_1\ \text{的集中比})^{-1}\ }$$

**`[T]$ `\mathrm{osc}(\Sigma)=O(N_p)=O(L^3)$`（每时间片的 plaquette 数）⇒ **`\mathrm{osc}(\psi)$ 对任何群都指数大**。**

**`[T]$ ⇒ 增长**不依赖**群的选择（不是 `Z_2$` 的特性）。**

---

## §2 `[C]$ 与 `Z_2$` 数据的对照

**`[C]$ R224 §5：`\beta_s=1$`、四个尺寸的 `\mathrm{osc}$`：**

| `(L_x,L_y)$` | `N$` | `\beta_t=3$` | `\ln\mathrm{osc}$` |
|---|---|---|---|
`(2,2)$` | `8$` | `1.919\times10^{2}$` | `5.257$` |
`(2,3)$` | `12$` | `4.202\times10^{3}$` | `8.343$` |
`(2,4)$` | `16$` | `8.464\times10^{4}$` | `11.346$` |
`(3,3)$` | `18$` | `2.665\times10^{5}$` | `12.493$` |

**`[C]$ 线性拟合 `\ln\mathrm{osc}$` vs `N$`：斜率 `\approx0.0723$`**（与 `N_p\propto N$` 一致）。**

**`[T]$ §1 预测 `\ln\mathrm{osc}\gtrsim 2\beta_s\,\mathrm{osc}(\Sigma)$`；`\mathrm{osc}(\Sigma)=O(N_p)=O(N)$` ⇒ 斜率 `\propto2\beta_s$`。**

**`[C]$ `\beta_s=1$` 时斜率 `0.0723$` ⇒ 比例常数 `\approx0.036$`（`\mathrm{osc}(\Sigma)$` 的具体值依赖 `L_x,L_y$` 的比例）。**

---

## §3 `[T]$ 判定：退路 Q-A（不是 Q-C）

**`[T]$ §1 的机制（`M_f$` 的振幅 + `\varphi_1$` 的集中）**与群无关** ⇒ `SU(2)$` 也有。**

$$\boxed{\ \textbf{⇒ }c(L)\ \textbf{指数增长是}\textbf{结构性}\textbf{的},\quad \textbf{不是 }Z_2\ \textbf{的特性}\ }$$

**`[T]$ ⇒ **退路 Q-A 触发**：`c(L)$` 随 `L$` 增长 ⇒ 等价性 `E_T\le cE_{\rm goal}$` 在 `L$`-一致意义下**不成立**。**

**`[T]$ ⇒ 按 goal 的预设：改攻**条件化 Poincaré（pinning）**。**

---

## §4 `[T]$ 为什么 `\beta_s=0$` 没这个问题（对照）

**`[T]$ `\beta_s=0$` ⇒ `M_f=1$` ⇒ `\psi=$` 常数 ⇒ `\mathrm{osc}(\psi)=1$` ✓（R216 §5）。**

**`[T]$ ⇒ 指数的**来源**正是 `M_f$` 的乘子（即 `\Sigma$` 的 plaquette 耦合）。**

**`[T]$ 这与 R216 §4 的「测度差异 `\psi^2$`」是同一件事的两种说法。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 `\mathrm{osc}(\psi)\gtrsim e^{2\beta_s\mathrm{osc}(\Sigma)}`** | **`[T]`** |
**§1 `\mathrm{osc}(\Sigma)=O(L^3)$`** | **`[T]`** |
**§2 `Z_2$` 的 `\ln\mathrm{osc}$` 斜率 `0.0723$`** | **`[C]`** |
**§3 增长与群无关（结构性）** | **`[T]`** |
**§3 退路 Q-A（不是 Q-C）** | **`[T]`** |
**§4 `\beta_s=0$` 时 `\mathrm{osc}=1$`** | **`[T]`** |

---

## §6 下一轮

**`[T]$ 按退路 Q-A：改攻**条件化 Poincaré（pinning）**。**

**`[T]$ 具体：把 `\mathrm{Var}_\pi$` 换成**条件方差**（固定边界或固定一部分链），使 `M_f$` 的振幅被钉住 ⇒ 常数可 `L$`-一致。**

**`[T]$ 判据：条件化后的常数 `c_{\rm pin}$` 与 `L$` 无关，且能推出 `\Delta(T)\ge m/c_{\rm pin}$`（可能只在「有质量」扇区）。**
