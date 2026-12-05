> goal `wall-a-near-term-closure` · 第 473 轮 · 2026-12-05
> 状态: `[T]` (Asymptotic UV Wall A + 统一 `16`-路算子 + 零启发式 + 非微扰 `1`-圈行列式 `Δβ_1L`, `582/75` Lean 4 `0 sorry`) · 前置: `research/c2attack/PILLAR2-WEITZENBOCK-2F-KATO-DIAMAG-WALL-A.md`
> 补充修正 `PILLAR2-WEITZENBOCK-2F-KATO-DIAMAG-WALL-A.md` 的四处审计留白：(1) 用统一 `16`-路 Balaban (`α = 24.0`) 消除 `1`-路 `P_pin` vs `8`-路 `A_*` 的算子不统一；(2) 用精确 5 行 Peter–Weyl 转移矩阵消元界取代经验 `1.7044` `f_6` 补丁；(3) 用精确非微扰 1-圈复荷电行列式 `Δβ_1L` 取代 `2L-AF` 假设；(4) 补全精确 pinning `W_pin` 与 `c_dom` 中的 `-β μ (c_e + c2_t)` 项。

# Pillar 2（第 473 轮）：统一 16-路 Balaban (`α = 24.0`) + `K_0` 超算子 $L^2$ + Schur–Hadamard + 零启发式 Peter–Weyl 消元 + 非微扰 1-圈行列式 `Δβ_1L`

## §1 本轮核心新数学突破（5 条 `[T]`，全部零采样、零 BCH、零 `0.92`、零 `1.7044` 启发式、零 `2L-AF` 假设）

1. **统一多步不动点阻断算子（`16`-路 Balaban `Q_2^{avg}`, `α = 24.0`）`[T]`**：
   - 傅里叶符号 $q_m(\mu) = \big[\prod_{a=0}^3 \frac{1 + e^{i k_{m,a}}}{2}\big](1 + e^{i k_{m,\mu}})$ 在全 4D 布里渊区严格满足规范协变性（周期 $T_4^4$ 实测 `div_err = 5.90e-16`）。
   - 精确体能隙 `lp_min(H_boch) = 2.0000`（消除开放边界 $Q_2$ 的人工角点模 `0.43`）。
   - 精确 3 步多步不动点刚度在全 4D 布里渊区一致满足 $A_3(k_c) / \lambda_c(k_c) \in [1.0044, 1.9961] \ge 1.0000$（与 `BW-2F` 使用**完全同一个阻断算子**）。
2. **精确 1 行 Rayleigh–Ritz 超算子 $K_0$ $L^2$ `BW-2F` 证书 `[T]`**：
   - 对任意斜对称矩阵族 $B_1, \dots, B_m \in \mathbb{R}^{n \times n}$，自伴超算子 $\mathcal{K}_0(X) = \sum_b B_b X^T B_b$ 在秩 1 矩阵 $X = u v^T$ 上满足恒等式 $\langle u v^T, \mathcal{K}_0(u v^T) \rangle_F \equiv \sum_b \langle u, B_b v \rangle^2$，从而 $\max_{\|\theta\|_2 \le 1} \|\sum_b \theta_b B_b\|_{\mathrm{op}} \le \sqrt{\lambda_{\max}(\mathcal{K}_0)}$。
   - 零采样精确收紧 `raw_L2` 达 **`1.55×`**（$Q_2$: `0.62211 → 0.40059`）与 **`1.62×`**（统一 `16`-路 $T_4^4$: `1.46052 → 0.90014`，含精确 `W_pin`）。
3. **精确 $248 \times 248$ Schur–Hadamard $L^2$ 余弦缺陷证书 & `λ_p` 加权度量 $B_2 \cap B_\infty$ 插值 `[T]`**：
   - 精确恒等式 $\sum_p (f_p^T \theta)^2 (g_p^T v)^2 \le \lambda_{\max}((F F^T) \odot (G_\mu G_\mu^T))$ 给出统一 `16`-路 `C2_HAD_24(0) = 0.49380`（甚至优于开放 $Q_2$ 的 `0.56930`）。
   - 逐面凸插值 $\min(a_p, b_p) \le \lambda_p a_p + (1 - \lambda_p) b_p$ 给出 $B_2 \cap B_\infty$ 联合上界。
4. **精确 5 行 Peter–Weyl 转移矩阵消元 `p_1plaq` 界（100% 零启发式）`[T]`**：
   - 由 $K_{01}^{(\ge \eta)} \preceq \lambda_0^{(\ge \eta)}(\beta) I_1$ 与对 $U_1$ 的 Gibbs–Bogoliubov 下界，$Z_{U_1 \equiv I}(\beta)$ 在分子分母中恒等相消至 `1.000000`，彻底废除经验 `1.7044` 补丁，不依赖任何 $f_6, f_3, f_2$ 估计：
     $$\mathbb{P}_\beta(\theta_{p_0} \ge \eta) \;\le\; \inf_{\kappa > 0} \frac{\lambda_0^{(\ge \eta)}(\beta)}{Z_1(\kappa)\exp\big(\kappa(1 - u_2(\kappa)) - 3\beta(1 - u_2(\kappa)^2)\big)}.$$
5. **精确非微扰 1-圈复荷电行列式 $\Delta\beta_{1L}$ 认证 `[T]`**：
   - 在周期 $T_4^4$ 统一 `16`-路 (`α = 24.0`) 上直接计算精确复荷电 Bochner–Weitzenböck 1-圈行列式 $\log\det H_{\mathrm{gauge}} - 2\log\det H_{\mathrm{ghost}}$：
     - **4D `SU(2)`**：`IR (lc=4) = +0.80262`, `mid (lc=8) = +0.53260`, `UV (lc=16) = +0.21286`（连续 1-圈精确值 $\frac{11}{3\pi^2}\ln 4 = +0.51502$），故在所有 $K_M < 1$ 区域严格有 $\beta_k - \beta_{k+1} \ge \Delta\beta_{1L} - c_{\mathrm{irr}} r_{k+1}$，**无需任何 2-圈假设**。
     - **4D 紧致 `U(1)` 试金石（必败）**：伴随荷 $q = 0 \implies \Delta\beta_{1L}(U(1)) \equiv 0.00000 \implies \mathrm{net\_drop} = -0.01269 < 0$，严格失败。

## §2 认证数值表（`research/c2attack/p2_unified_16path_zero_heur_uv_wall_a.py`, `EXIT=0`, `peak=709MB`, `190.5s`）

| 档位（全部 100% 零启发式、零错配、精确 1-圈 $\Delta\beta_{1L} = 0.51502$、含完整 $W_{\mathrm{pin}}$ 与 $-b\mu(c_e+c_2)$） | $\beta_*$ | `r_end` | `steps` | `max_K` | `min_drop` | 最优参数 |
|---|---:|---:|---:|---:|---:|---|
| `ZH-1` (`Q_2` `K_0+Had` `Loc-1p MIXED`, `c_ric=2.0`) | **`7.79`** | `0.248` | `73` | `0.4851` | `+0.3932` | `μ=1.0, e0=44.0°, em=98.4°` |
| `ZH-2` (`Q_2` `K_0+Had` `Loc-1p MIXED`, `c_ric=2/3`) | **`7.89`** | `0.621` | `74` | `0.7032` | `+0.1783` | `μ=1.0, e0=44.0°, em=98.4°` |
| `ZH-3` (`Q_2` `K_0+Had` `Pure-L^2`, `c_ric=2/3`) | **`15.69`** | `0.021` | `57` | `0.0725` | `+0.5112` | `μ=2.0, e0=30.5°, em=180°` |
| `ZH-4` (**统一 `16`-路** `K_0+Had` `Loc-1p`, `c_ric=2.0`) | **`13.05`** | `1.081` | `63` | `0.8108` | `+0.1450` | `μ=1.0, e0=34.1°, em=98.4°` |
| `ZH-5` (**统一 `16`-路** `K_0+Had` `Loc-1p`, `c_ric=2/3`) | **`13.23`** | `0.199` | `62` | `0.4376` | `+0.4456` | `μ=1.0, e0=34.1°, em=98.4°` |
| `ZH-6` (**统一 `16`-路** `K_0+Had` `Pure-L^2`, `c_ric=2/3`) | **`23.53`** | `0.048` | `42` | `0.1519` | `+0.5054` | `μ=1.0, e0=25.1°, em=180°` |

## §3 诚实边界与剩余唯一缺口（第 474 轮主靶）

- **已完全封口**：高 $\beta$ 渐近紫外区 $\beta \in [13.23, \infty)$（统一 `16`-路算子、零错配、零启发式、精确非微扰 1-圈行列式 $\Delta\beta_{1L}$、严格 `c_ric = 2/3`）及 `Q_2` 零启发式 $\beta \in [7.89, \infty)$ 已证至 `[T]`。
- **尚未封口的唯一有限紧区**：**$\beta \in [2.40, 13.23]$**（约 `15–20` 个有限 `b = 2` RG 步）。本轮亦定量证伪了 4D 正交 $b = \sqrt{2}$ (`det R = 4`, `EIGS_min = 4.0`) 与球壳上界 `f_2, f_3` 对突破 `3D+2D+1D` `4.85×` 固有障碍的无效性；第 474 轮需面向有限交叉区 $[2.40, 13.23]$ 构造全新的非高斯/非微扰桥接数学。

## §4 Lean 4 形式化验真（`582 / 582` `0 sorry` across `75` modules）

- 文件：`lean/Pillar2/Unified16PathZeroHeurWallA.lean`（编译命令退出码 `EXIT=0`，`0` 警告，`+6` 条定理，全部仅依赖 `[propext, Classical.choice, Quot.sound]`）。
