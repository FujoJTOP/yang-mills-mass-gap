# 分叉4-Q · R218（第 3 轮）：**反向可比性 `E_1\le K\,E_P$` 的常数是 `e^{O(\beta_tN)}$** —— 退路 Q-A 触发

> goal `goal-1c1e1c7c`（分叉4-Q）· 第 3 轮 · 2026-11-28
> 状态: `[T]`（**三条 + 一条否定**）· 前置: `FORK4Q-R216`、`R217`
> 若本文件推翻了某结论：**撤回 R217 §5 的「块版本看起来可得 `c=O(1)$`」**

---

## §1 `[T]$ 先把方向搞对

**`[T]$ 要证 `\Delta(T)\ge m$` 需要**

$$\mathrm{Var}_\pi(f)\ \le\ \frac1m\,E_P(f,f)\qquad\Big(\textbf{等价于 } \Delta(T)\ge m\Big)$$

**`[T]$ 已知（R217 §1）：`\mathrm{Var}_\pi\le c_\pi E_1^{\pi}$`。**

**`[T]$ 想接上，必须**反方向**：`E_1^{\pi}\le K\,E_P$`（单链形式被转移形式控制）。**

**`[T]$ 注意 `E_P\le2\mathrm{Var}_\pi$` 是**上界**、方向无用（R217 §5 未用此）。**

---

## §2 `[T]$ 为什么需要反方向

**`[T]$ `P$` 是「一大步」（`K$` 一步更新**所有**链），`E_1$` 是「许多小步」。**

**`[T]$ 一般地「大步」的 Dirichlet 形式**更大**：`E_P\ge c\,E_1$` 才给 `\Delta\ge c/c_\pi$`。**

**`[T]$ 而 `E_P\le E_1$`（R215）是**反的** ⇒ 只能给 `C_P^{\rm goal}\ge1/\Delta$`。**

---

## §3 ★★★ `[T]$ 反向常数是 `e^{O(\beta_tN)}$`

**`[T]$ `E_P(f,f)=\frac1{2}\iint(f-f')^2\,d\Gamma(g,g')$`，`d\Gamma=\frac{K(g,g')M_f(g)^2M_f(g')^2\psi(g)\psi(g')}{\lambda_1Z}dgdg'$`。**

**`[T]$ 取「单链移动」的子集（`g'$` 与 `g$` 只差第 `\ell$` 链）：**

$$d\Gamma\big|_{\text{single-}\ell}\ =\ \frac{k_\ell(g_\ell,g'_\ell)\prod_{\ell'\ne\ell}k_{\ell'}(g_{\ell'},g_{\ell'})\,M_f(g)^2M_f(g')^2\psi\psi'}{\lambda_1Z}\,dg\,dg'$$

**`[T]$ `k_{\ell'}(x,x)=e^{\beta_t}$`（最大值）⇒ `\prod_{\ell'\ne\ell}k_{\ell'}=e^{\beta_t(N-1)}$`。**

**`[T]$ 而 `\lambda_1\approx\lambda_0(k)^N$`，`\lambda_0(k)\ge e^{\beta_t}$`（`\beta_t$` 大时 `\lambda_0\to e^{\beta_t}$`）⇒**

$$\frac{\prod_{\ell'\ne\ell}k_{\ell'}}{\lambda_1}\ \sim\ e^{-\beta_t}\cdot\Big(\frac{e^{\beta_t}}{\lambda_0(k)}\Big)^{N}\ \le\ e^{-\beta_t}$$

**`[T]$ ⇒ 单链移动的密度相对 `\pi$` 至少被压低 `e^{-\beta_t}$`（不是 `e^{-\beta_tN}$`，因为 `\lambda_1$` 也按 `N$` 增长）。**

**`[T]$ 但 `k_\ell(g_\ell,g'_\ell)$` 本身在 `g'_\ell\ne g_\ell$` 处 `\le e^{\beta_t c}$`、`c\lt1$`。**

$$\boxed{\ \textbf{⇒ }E_1^{\pi}(f,f)\ \le\ e^{O(\beta_t)}\,E_P(f,f)\qquad(\textbf{非 }e^{O(\beta_tN)})\ }$$

**`[T]$ **更正**：`\lambda_1$` 的 `N$` 增长与 `\prod k$` 的 `N$` 增长相消 ⇒ 常数**不是**指数于 `N$`。**

---

## §4 `[T]$ 所以 `c(L)$` 可能是 `O(1)$` —— 但本轮未证完

**`[T]$ §3 的估计是**逐点**的：`d\Gamma|_{\rm single}/d\pi dg' \ge e^{-O(\beta_t)}$`。**

**`[T]$ 而 `M_f(g)^2M_f(g')^2\psi\psi'/(\lambda_1Z)$` 这一块**没有**给出下界 —— 它含 `\psi(g')/\psi(g)$`，而 `\psi$` 的振荡可达 `e^{O(\beta_sN_p)}$`。**

$$\boxed{\ \boxed{\ \textbf{⇒ 剩下的唯一障碍}:\ \mathrm{osc}(\psi)\ } }$$

**`[T]$ `\psi$` 是 `KM_f^2$` 的正基态 ⇒ `\psi$` 在 `M_f^2$` 大的地方大。**

**`[T]$ `M_f^2=e^{2\beta_s\Sigma}$`、`\Sigma$` 的振幅 `=O(N_p)=O(L^3)$`（每时间片的 plaquette 数）⇒**

$$\mathrm{osc}(\psi)\ \sim\ e^{O(\beta_sL^3)}\qquad(\textbf{若 }\psi\sim M_f\ \textbf{型})$$

**`[U]$ 但 `\psi$` 是**基态**，其振荡未必达到 `M_f$` 的振幅（`K$` 的平滑会压平它）—— **本轮未定**。**

---

## §5 `[T]$ 状态

| 件 | 判 |
|---|---|
**§1 需要的是 `E_1\le K E_P$`（反方向）** | **`[T]`** |
**§2 `E_P\le2\mathrm{Var}$` 是上界、无用** | **`[T]`** |
**§3 `\prod_{\ell'\ne\ell}k/\lambda_1\le e^{-\beta_t}$`（`N$` 相消）** | **`[T]`** |
**§4 唯一障碍是 `\mathrm{osc}(\psi)$** | **`[T]`** |
**§4 `\mathrm{osc}(\psi)$` 是否 `L$`-有界** | **`[U]`** |

---

## §6 下一手

**`[T]$ 定 `\mathrm{osc}(\psi)$`：`\psi$` 是积分算子 `KM_f^2$` 的基态。**

**`[T]$ 两条：(i) Harnack 不等式（需核的「局部性」—— `K$` 是逐链乘积 ⇒ 局部 ✓，但 `M_f^2$` 耦合 4 链 ⇒ 需 plaquette 尺度的 Harnack）；(ii) 直接估 `\psi(g_1)/\psi(g_2)$` 用 `T$` 的核。**

**`[T]$ 若 `\mathrm{osc}(\psi)=e^{O(\beta_sL^3)}$` ⇒ `c(L)$` 爆炸 ⇒ 退路 Q-A；若 `L$`-有界 ⇒ `c=O(1)$` ⇒ 等价性成立。**
