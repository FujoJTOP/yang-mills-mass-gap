> goal `2B-B` · 第 546 轮 · 2026-12-07
> 状态: `[T]` (Lean 4 `0 sorry`, standard axioms only) · 前置: `docs/R545-M4-7A-GEORGII-TV-SO3-DOBRUSHIN-AND-KW-SELF-DUALITY.md`, `docs/R544-M4-6Z-VOL1-HK-SO3-Z2-FACTORIZATION-AND-MONOPOLE.md`
> 本文件无撤回结论；将纯 4D $\mathrm{SO}(3)$ Vol I 热核无条件质量间隙下界从 `M4-7a` 的 $\beta \le 0.8595$ 大幅推进至 **$\beta \in (0, 1.0085]$**（一举跨过 $\beta = 1.000$，超全 $\mathrm{SU}(2)$ 下界 `0.7218` 达 $1.397\times$）。

# R546 (`M4-7b [T]`): 普适单片 Holley–Stroock `g_{1P} ≥ m/M` + Birkhoff–Hopf / Georgii `ρ_1 ≤ (M-m)/(M+m)` ⇒ 纯 4D `SO(3)` Vol I 热核质量间隙突破 `β = 1.0085`

## 1. 核心定理 (`M4-7b [T]`)

- **Lean 4 定理**：`Pillar2.UnconditionalNonPerturbativeClosure.universal_1p_holley_stroock_birkhoff_so3_mass_gap_1008_m4_7b`
  ([UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean))
- **验证脚本**：[p2_r546_m47b_universal_1p_holley_stroock_so3_mass_gap_101_cert.py](file:///d:/Dev/math/research/c2attack/p2_r546_m47b_universal_1p_holley_stroock_so3_mass_gap_101_cert.py)（`mem_guard`: `peak=35MB, elapsed=0.7s, EXIT=0, VIOLATIONS=0`）。

### 1.1 普适单片 Holley–Stroock 谱隙下界（零外部钉权重惩罚）

设单片四边条件测度 $\mu_P(U) \propto \bigl(\prod_{e \in \partial P} \varphi_e(U_e)\bigr) K(U_P)$，其中外部 5-staple 边缘权重 $\varphi(U) = \prod_{e=1}^4 \varphi_e(U_e) > 0$ **完全任意**，单片热核权重满足 $0 < m \le K(U_P) \le M$，令 $r := m/M = e^{-\mathrm{osc}(\ln K)}$。

1. **条件方差与边缘配分精确抵消**：对每条边 $e \in \partial P$，条件测度 $\mu_e(\cdot \mid U_{-e})$ 的归一化因子 $Z_e(U_{-e})$ 与 $U_{-e}$ 的边缘密度权重精确抵消：
   $$\mathbb{E}_{\mu_P}\bigl[\mathrm{Var}_{\mu_e}(f)\bigr] = \frac{1}{Z_\mu}\sum_U \varphi(U) K(U)\bigl(f(U) - c_e(U_{-e})\bigr)^2 \ge \frac{m}{Z_\mu}\sum_U \varphi(U)\bigl(f(U) - \mathbb{E}_{\nu_e}[f \mid U_{-e}]\bigr)^2 = \frac{m Z_\varphi}{Z_\mu}\,\mathbb{E}_{\nu_{\mathrm{prod}}}\bigl[\mathrm{Var}_{\nu_e}(f)\bigr].$$
2. **总方差上界**：$\mathrm{Var}_{\mu_P}(f) \le \mathbb{E}_{\mu_P}[(f - c_\varphi)^2] \le \frac{M Z_\varphi}{Z_\mu}\mathrm{Var}_{\nu_{\mathrm{prod}}}(f)$。
3. **张量积谱隙 $g(\nu_{\mathrm{prod}}) = 1$**：两式相除，$Z_\varphi / Z_\mu$ 精确抵消，给出 **与所有外部 5-staple 权重 $\varphi_e$ 无关** 的普适下界：
   $$g_{1P}(\mu_P) \;\ge\; \frac{m}{M} \;=\; e^{-\mathrm{osc}(\ln K)} \qquad [T].$$

### 1.2 普适两链相关收缩 `ρ_1 ≤ (M - m)/(M + m)` 与精确代数 `WB-1++` 判据

由 `M4-7a [T]` 的 Georgii TV 收缩定理（$\|\nu_1 - \nu_2\|_{\mathrm{TV}} \le \tanh(D/4)$），对共享一片 $P$ 的两链 $e, e'$（固定其余格点），转移核对数振荡 $D \le 2\,\mathrm{osc}(\ln K)$，故
$$\rho_1 = \|(P_e - E)(P_{e'} - E)\|_{L^2(\mu)} \le \sqrt{\|T\|_{\mathrm{TV}}\|T^*\|_{\mathrm{TV}}} \le \tanh\!\left(\frac{\mathrm{osc}}{2}\right) = \frac{M - m}{M + m} = \frac{1 - r}{1 + r}.$$
代入 `WB-1++` 判据，无需任何指数或对数，得到**精确有理恒等式**：
$$4 g_{1P} - 2\rho_1 - 3 \;\ge\; 4 r - 2\,\frac{1 - r}{1 + r} - 3 \;=\; \frac{4 r^2 + 3 r - 5}{1 + r} \;>\; 0 \;\Longleftrightarrow\; 4 r^2 + 3 r > 5 \;\Longleftrightarrow\; r > \frac{\sqrt{89}-3}{8} \approx 0.804248.$$

### 1.3 纯 4D `SO(3)` Vol I 热核 30 位无 MC 认证（跨过 `β = 1.000` 至 `1.0085`）

对 Vol I 统一热核的纯 $\mathrm{SO}(3)$ 偶表示层 $K_\beta^+(\theta) = 1 + \sum_{k=1}^\infty (2k+1)\chi_{2k+1}(\theta) e^{-2k(k+1)/\beta}$，利用完全逐点下界 $\chi_3(\theta) = 1 + 2\cos(2\theta) \ge -1$ 及 $|\chi_{2k+1}(\theta)| \le 2k+1$（**零求导**），$K_{\max}(\beta)$ 严格递增而 $K_{\min}^{\mathrm{rig}}(\beta) = 1 - 3u_3 - \sum_{k\ge 2}(2k+1)^2 u_{2k+1}$ 严格递减，故单点认证 $\beta = 1.0085$ 即一次性覆盖 **全部实数 $\beta \in (0, 1.0085]$**：

| $\beta$ | $K_{\max}^+ \le$ | $K_{\min}^{\mathrm{rig}} \ge$ | $\mathrm{osc} \le$ | $g_{1P} \ge$ | $\rho_1 \le$ | `WB-1++` $\ge$ | 结论 |
|---|---:|---:|---:|---:|---:|---:|---|
| `0.7218` | `1.035280` | `0.988239` | `0.046503` | `0.954562` | `0.023247` | `+0.771753` | **CERTIFIED `[T]`** |
| `0.8595` | `1.085744` | `0.971404` | `0.111278` | `0.894690` | `0.055582` | `+0.467598` | **CERTIFIED `[T]`** |
| `0.9500` | `1.133629` | `0.955403` | `0.171046` | `0.842783` | `0.085315` | `+0.200500` | **CERTIFIED `[T]`** |
| `1.0000` | `1.164994` | `0.944899` | `0.209393` | `0.811076` | `0.104316` | `+0.035675` | **CERTIFIED `[T]`** |
| `1.0085` | `1.170663` | `0.942999` | `0.216260` | `0.805526` | `0.107711` | `+0.006682` | **CERTIFIED `[T]`** |

数值自检（`p2_r546_m47b`）：
- `3,000` 个随机二部正核 $K \in [m, M]$ + 任意外部权重 $\varphi_1, \varphi_2$：$\max(s_1 / \tanh(\mathrm{osc}/2)) = 0.68885 \le 1$，**0 违例**。
- `300` 个随机 `81×81` 4-链单片精确 Gibbs 生成元 + 任意外部 staples：$\min(g_{1P}/e^{-\mathrm{osc}}) = 1.04410 \ge 1$，**0 违例**。

## 2. 四模型试金石与下一步

- **纯 4D $\mathrm{SO}(3)$ Vol I HK**：无条件质量间隙下界已达 **$\beta \in (0, 1.0085]$**（`[T]`）。
- **全 4D $\mathrm{SU}(2)$ Vol I HK**：当前全 $\mathrm{SU}(2)$ 无条件 IR 下界仍为 `(0, 0.7218]`（`OBS2-30 [T]`），交叉窗 `(0.7218, 7)` 仍为 **`[C]`**。
- **下一靶（R547 `M4-7c`）**：利用纯 $\mathrm{SO}(3)$ 层已无条件有隙至 $\beta = 1.0085$（`M4-7b [T]`）且淬火 $\mathbb{Z}_2$ 层保持 Kramers–Wannier 对偶有序至 $\beta = 1.1311$（`M4-7a [T]`），检验**耦合 $\mathrm{SO}(3) \times \mathbb{Z}_2$ 块-Gibbs / 链-块 Dobrushin 与条件 $\mathbb{Z}_2$ 谱隙**能否直接将**全 4D $\mathrm{SU}(2)$ 无条件质量间隙下界**推过 `0.7218`！
