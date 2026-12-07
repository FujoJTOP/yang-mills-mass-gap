> goal `2B-B` · 第 551 轮 · 2026-12-07
> 状态: `[T]` (Lean 4 `0 sorry`, standard axioms only) · 前置: `docs/R550-M4-7F-INHOMOGENEOUS-4D-KW-DUALITY-AND-RIGID-WALL.md`
> 本文件无撤回结论；在任意有限对偶复形上从零机证 4D $\mathbb{Z}_2$ 对偶 Fortuin–Kasteleyn 随机团簇表示、仿射陪集二分法 $N_{\mathrm{tw}}(\omega) \in \{0, N_0(\omega)\}$、单格面精确减半界 $N_0(\omega) \in \{N_0(\omega \cup \{p\}), 2 N_0(\omega \cup \{p\})\}$ 及单格面 Holley–Bernoulli 条件渗流下界 $\mathbb{P}_{\mathrm{FK}}(p \mid \omega_{-p}) \ge \frac{1-|r_p|}{1+|r_p|}$。

# R551 (`M4-7g [T]`): 对偶 Fortuin–Kasteleyn 随机团簇表示、仿射陪集二分法与 `(1 - |r_p|)/(1 + |r_p|)` Bernoulli 渗流随机支配定理

## 1. 核心定理 (`M4-7g [T]`)

- **Lean 4 定理**：`Pillar2.UnconditionalNonPerturbativeClosure.fk_dual_random_cluster_affine_dichotomy_and_bernoulli_bounds_m4_7g`
  ([UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean))
- **验证脚本**：[p2_r551_m47g_fk_dual_random_cluster_and_bernoulli_domination_cert.py](file:///d:/Dev/math/research/c2attack/p2_r551_m47g_fk_dual_random_cluster_and_bernoulli_domination_cert.py)（`mem_guard`: `peak=0MB, elapsed=0.3s, EXIT=0, VIOLATIONS=0`）。

对任意有限对偶复形 $(V^*, P, \delta^*)$、任意张成曲面 $S_A \subseteq P$ 及任意严格正对偶耦合 $K^*(p) > 0$（记 $q^*(p) := e^{-2 K^*(p)} = \tanh K(p) = |r_\beta(\bar{U}_p)| \in (0,1)$，$p^*(p) := 1 - q^*(p)$）：

1. **精确仿射陪集二分法**：对任意开对偶格面子集 $\omega \subseteq P$，
   $$N_{\mathrm{tw}}(\omega) = 0 \quad \vee \quad N_{\mathrm{tw}}(\omega) = N_0(\omega)$$
   （若存在一个相容对偶自旋 $\tau_0$，则 $\tau \mapsto \tau_0 \oplus \tau$ 建立无扭核与有扭陪集的精确双射），且事件 $\{N_{\mathrm{tw}}(\omega) > 0\}$ 关于 $\omega$ 严格单调递减（$\omega_1 \subseteq \omega_2 \wedge N_{\mathrm{tw}}(\omega_2) > 0 \Rightarrow N_{\mathrm{tw}}(\omega_1) > 0$）。
2. **单格面精确减半界**：对任意 $\omega \subseteq P$ 与 $p \in P$，
   $$N_0(\omega) = N_0(\omega \cup \{p\}) \quad \vee \quad N_0(\omega) = 2\,N_0(\omega \cup \{p\}),$$
   从而恒有 $N_0(\omega \cup \{p\}) \le N_0(\omega) \le 2\,N_0(\omega \cup \{p\})$。
3. **精确 Fortuin–Kasteleyn 对偶随机团簇恒等式与单格面 Bernoulli 支配界**：
   $$Z_{\mathrm{dual}}(K^*) = \left(\prod_p e^{K^*(p)}\right)\sum_{\omega \subseteq P} N_0(\omega)\prod_{p\in\omega} p^*(p)\prod_{p\notin\omega} q^*(p),$$
   $$Z_{\mathrm{dual}}^{\mathrm{tw}(S_A)}(K^*) = \left(\prod_p e^{K^*(p)}\right)\sum_{\omega \subseteq P} \mathbf{1}_{\{N_{\mathrm{tw}}(\omega)>0\}}\,N_0(\omega)\prod_{p\in\omega} p^*(p)\prod_{p\notin\omega} q^*(p),$$
   且对任意 $p \notin \omega$，单格面条件 FK 开概率严格夹于
   $$\frac{1 - q^*(p)}{1 + q^*(p)} \;=\; \frac{p^*(p)}{p^*(p) + 2 q^*(p)} \;\le\; \mathbb{P}_{\mathrm{FK}}(p \in \cdot \mid \omega) \;\le\; p^*(p) \;=\; 1 - q^*(p).$$

## 2. 数值核验与卷 I 热核 4D 自对偶 Bernoulli 渗流阈值 (`p_c = 1/2`) 剖析

- **双立方格穷举核验（`11` 格面、`2,048` 开子集、`400` 组随机非均匀耦合 × 4 类圈）**：
  - `11,264` 对减半检 `0` 违例；仿射陪集二分 `0` 违例；单调递减事件 `0` 违例；
  - $Z_{\mathrm{dual}} \leftrightarrow Z_{\mathrm{FK}}$ 误差 **`1.241e-15`**，$\langle W_A\rangle \leftrightarrow \mathbb{P}_{\mathrm{FK}}(N_{\mathrm{tw}}>0)$ 误差 **`7.772e-16`**；
  - 条件概率夹逼违例 $\le 8.88\text{e-16}$；Holley–Bernoulli 随机支配 $\mathbb{P}_{\mathrm{FK}}(N_{\mathrm{tw}}>0) \le \mathbb{P}_{\mathrm{Bern}(\{(1-t)/(1+t)\})}(N_{\mathrm{tw}}>0)$ 违例 **`+0.000e+00`**！
- **卷 I 统一热核 $K_\beta^+$ 下 Bernoulli 支配概率 $p_p^{\mathrm{Bern}} = \frac{1-|r_\beta|}{1+|r_\beta|}$ 对比 4D 自对偶 2-格面渗流阈值 $p_c = 1/2$**：

| $\beta$ | $\mathbb{E}_{K^+}[1 - |r_\beta|]$ ($p^*$) | $\mathbb{E}_{K^+}\bigl[\frac{1-|r_\beta|}{1+|r_\beta|}\bigr]$ ($p^{\mathrm{Bern}}$) | 相对 $1/2$ 余量 | $P_{K^+}(p^{\mathrm{Bern}} > 1/2)$ |
|---|---:|---:|---:|---:|
| `0.7218` | `0.787600` | **`0.668542`** | **`+0.168542`** | `78.20%` |
| `0.8000` | `0.739822` | **`0.611886`** | **`+0.111886`** | `65.08%` |
| `0.8595` | `0.703851` | **`0.572036`** | **`+0.072036`** | `57.18%` |
| `0.9000` | `0.679743` | **`0.546491`** | **`+0.046491`** | `52.63%` |
| `0.9500` | `0.650530` | **`0.516644`** | **`+0.016644`** | `47.76%` |
| `1.0085` | `0.617255` | `0.483957` | `-0.016043` | `42.91%` |

## 3. 诚实状态与下一靶

- **意义**：`M4-7g` 将含符号、强关联的 4D $\mathbb{Z}_2$ 规范场 Wilson 圈期待完全解耦为独立 Bernoulli 2-格面渗流问题，且在 `M4-7b` 纯 $\mathrm{SO}(3)$ 有隙窗 `(0, 1.0085]` 内直至 $\beta \approx 0.979$ 其期望开概率仍严格高于 4D 自对偶渗流临界值 $1/2$！
- **诚实状态**：全 4D $\mathrm{SU}(2)$ 无条件红外地板仍为 `(0, 0.7218]`，核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 **`[C]`**。
