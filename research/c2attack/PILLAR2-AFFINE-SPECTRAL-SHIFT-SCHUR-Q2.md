> goal `pillar2-c2-master` · 第 467 轮 · 2026-12-05
> 状态: [T]（代数/解析结构、6 条 Lean 4 `0 sorry` 定理与确定性零采样 `Q_2` 算子界：`2ℤ⁴` `[12.04, ∞)` / 纯 `2L-AF` `[12.40, ∞)`、零错配混合 `L^2+L^∞` `[53.07, ∞)`、严格 24-面 `L^∞` `[61.15, ∞)`；紧致核心 `[0.65, 12.04]` 仍为 `[U]`） · 前置: `research/c2attack/PILLAR2-RIEMANNIAN-SCHUR-BIANCHI-Q2.md` · `lean/Pillar2/RiemannianSchurBianchiQ2.lean`
> 若本文件推翻了某结论：无撤回；将零重置 `β_nonW` 从 `15.40` 推至 `12.04`（纯 `2L-AF` `12.40`），严格 24-面 `L^∞` 从 `73.32` 推至 `61.15`，零错配混合从 `56.11` 推至 `53.07`。

# Round 467：保 UV 仿射谱移位 Schur–Bianchi 对偶（`H_0 + μ I`，`15.40 → 12.04`）

## 1. 新数学定理（`AS-1..AS-4`）

此前第 465–466 轮采用纯乘法算子界 $|\Delta H(V)| \preceq C_{\mathrm{schur}}\eta_0 H_0$，导致两个人为瓶颈：① 对高频 UV 模（$\lambda \in [8, 20]$）人为施加与 IR 模相同的 `80%` 软化，将 $w_4$ 放大 `~16×`；② 一旦 $1 - C_{\mathrm{schur}}\eta_0 \le 0$ 就会在 $\lambda_{\max}$ 处反转算子序，锁死 `S^3` Ricci `+2` 吸收。

本轮引入**保 UV 仿射谱移位度量** $H_0 + \mu I$（$\mu \ge 0$），将 24 粗格面微扰按 $(H_0 + \mu I)^{-1/2}$ 预白化后应用黎曼矩阵 Schur–Bianchi 极对偶 SDP（脚本 [p2_affine_spectral_shift_schur_q2.py](file:///d:/Dev/math/research/c2attack/p2_affine_spectral_shift_schur_q2.py)，`102.7s / 158 MB`），确定性零采样证得：
$$|\Delta H(V)| \;\preceq\; C_{\mathrm{schur}}(\mu)\,\eta_0\,(H_0 + \mu I) \quad \Longrightarrow \quad H_{\mathrm{bl}}(U_{\mathrm{bg}}(V)) \;\succeq\; \big(1 - C_{\mathrm{schur}}(\mu)\eta_0 - 0.13\eta_0^2\big) H_0 - C_{\mathrm{schur}}(\mu)\mu\eta_0\, I.$$
- 只要 $s_H = 1 - C_{\mathrm{schur}}(\mu)\eta_0 - 0.13\eta_0^2 > 0$ 且最低模 $\lambda_{\min} = 2$ 满足 $\beta s_H \cdot 2 + c_{\mathrm{ric}} - \frac{r}{2} - \beta C_{\mathrm{schur}}(\mu)\mu\eta_0 > 0$，则**全 BZ 谱 $\lambda \in [2, 20]$ 严格正定且绝不发生 $\lambda_{\max}$ 反转**（即使常数移位 $c_{\mathrm{dom}} < 0$）；
- UV 模软化比 $C_{\mathrm{schur}}(\mu)(1 + \mu/\lambda)$ 严格递减（$\mu = 2.0$: $C_{\mathrm{schur}} = 0.83126$，$\lambda = 10$ 处仅 `0.9975` vs 原 `1.3630`；$\min \lambda(S_P) \ge 1.10\times 10^{-3} > 0$）。

## 2. 零重置非 Wilson 归纳实测（`AS-1..AS-7`）

| 层级 | $\beta_{\mathrm{nonW}}$ | $r_{\mathrm{end}}$ | 步数 | $\max K_M$ | 较第 466 轮增益 |
|---|---:|---:|---:|---:|---:|
| `AS-1` Strict 24-plaq $L^\infty$ RP, QUAT 1/4, `2L` | `61.48` | `1.204` | `270` | `0.8238` | `1.20×` ($\mu=1.0$) |
| `AS-2` Strict 24-plaq $L^\infty$ RP, QUAT 1/4, `Q_2` | `61.15` | `0.741` | `192` | `0.7405` | `1.20×` ($\mu=1.0$) |
| `AS-3` Zero-Mismatch Mixed `L^2+L^∞`, QUAT 1/4, `2L` | `53.46` | `0.375` | `285` | `0.5933` | `1.06×` ($\mu=1.0$) |
| `AS-4` Zero-Mismatch Mixed `L^2+L^∞`, QUAT 1/4, `Q_2` | `53.07` | `1.075` | `203` | `0.8097` | `1.06×` ($\mu=1.0$) |
| `AS-5` `2ℤ⁴` Cell RP, FULL 1.0, `Q_2` | `13.15` | `1.840` | `261` | `0.6357` | `1.28×` ($\mu=2.0$) |
| **`AS-6` `2ℤ⁴` Cell RP, QUAT 1/4, Pure `2L-AF`** | **`12.40`** | `1.432` | `367` | `0.8448` | **`1.26×`** ($\mu=2.0$) |
| **`AS-7` `2ℤ⁴` Cell RP, QUAT 1/4, `Q_2-NA`** | **`12.04`** | `2.046` | `261` | `0.8882` | **`1.28×`** ($\mu=2.0$) |

- 五模型酸测全过；Lean 4 形式化：[AffineSpectralShiftSchurQ2.lean](file:///d:/Dev/math/lean/Pillar2/AffineSpectralShiftSchurQ2.lean)（6 条 `0 sorry` 定理 `AS-1..AS-6`，累计 `552 / 70`）。
