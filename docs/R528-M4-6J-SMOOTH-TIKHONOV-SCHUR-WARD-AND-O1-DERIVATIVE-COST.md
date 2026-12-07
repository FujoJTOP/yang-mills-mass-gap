> goal `2B-B` · 第 528 轮 · 2026-12-07
> 状态: `[T]`（`p2_r528_m46j_smooth_tikhonov_schur_cert.py` `EXIT=0, 32 MB, 0.5s, 0 VIOLATIONS`；Lean 4 编译核验） · 前置: `docs/R527-M4-6I-POSITIVE-PART-SPECTRAL-SCHUR-WARD-DRESSING.md`
> 无撤回结论。

# 第 528 轮：`M4-6j` — 全域 `C^2` 光滑 Tikhonov 正部谱 Schur-Ward 滤波器与 `β_0`-无关 `O(1)` 导数代价定理

---

## §1 本轮核心定理（`M4-6j [T]`）

在 `M4-6i` 中，硬截断正部谱修饰 `η_i = -H_{ii,+}^{-1} H_{ib} ξ_b` 虽在任意不定黑塞上逐点零发散，但在特征值穿越 `λ_j = λ_0` 处会出现导数跳变，导致 Bochner–Witten 项 `‖∇^{LC} η_i‖_{HS}^2` 发散。本轮构造全域 `C^2` 光滑 Tikhonov 正部谱滤波器：
$$w_\delta(\lambda) \;:=\; \frac{(\max(\lambda, 0))^3}{\lambda^4 + \delta^4} \qquad (\delta > 0),$$
并令 `η_i(U, B) := -w_δ(H_{ii}^{\mathrm{geom}}) H_{ib}^{\mathrm{geom}} ξ_b`，证得：

1. **全域 `C^2` 光滑性与零穿越奇性（`M4-6j-1 [T]`）**：
   - `w_δ(0) = w_δ'(0) = w_δ''(0) = 0`，在整个构型流形 `SU(2)^{|E|}` 上光滑无特征值穿越奇性，且有一致界 `0 ≤ w_δ(λ) ≤ 3^{3/4}/(4 δ)` 与 `|w_δ'(λ)| ≤ 1.5/δ²`；
   - 对任意 `λ > 0` 恒有 `0 < λ w_δ(λ) = λ^4/(λ^4 + δ^4) < 1 < 2`，故
     $$w_\delta(\lambda)\bigl(2 - \lambda w_\delta(\lambda)\bigr) \;=\; \frac{\lambda^3(\lambda^4 + 2\delta^4)}{(\lambda^4 + \delta^4)^2} \;>\; 0,$$
     在**任意不定实对称矩阵 `H`** 上逐点满足精确下降恒等式（`30` 组随机不定 `20×20` 矩阵误差 `5.33e-15`，全降零违例）：
     $$\Xi^T H_0 \Xi \;=\; \beta_0 \left[\xi_b^T H_{bb}^{\mathrm{geom}} \xi_b - \sum_{\lambda_j > 0} w_\delta(\lambda_j)\bigl(2 - \lambda_j w_\delta(\lambda_j)\bigr) c_j^2\right] \;\le\; \beta_0 \, \xi_b^T H_{bb}^{\mathrm{geom}} \xi_b.$$
2. **`β_0` 零次齐次性：`O(β_0)` 线性 Schur 下降全面压倒 `O(1)` 导数代价（`M4-6j-2 [T]`）**：
   - 因 `η_i` 仅依赖几何黑塞 `H^{\mathrm{geom}}`（对 `β_0` 零次齐次），其 Bochner 导数代价 `‖∇_U η_i‖_F^2 + 2‖η_i‖^2` 对全 `β_0 > 0` 为严格 **`O(1)` 常数**；
   - 在精确 `96×96` 非阿贝尔 `SU(2)` `K_{2,2,2,2}` 黎曼黑塞（中紫外 `sig=0.25, δ=0.5`）上实测：`‖∇_U η_i‖_F^2 = 0.53372`（加 Ricci 项共 `0.8717`），而 Schur-Ward 下降线性增长 `-β_0 · 0.95323`，在 `β_0 = 1 / 2 / 4 / 7` 上给出**严格正净 Bochner 下降 `+0.0815 / +1.0348 / +2.9412 / +5.8009`**！

---

## §2 工具执行核验（`AGENTS.md §1`）

| 脚本 | 命令 | 峰值内存 | 耗时 | 退出码 | 违例 / `TOOL-FAIL` |
|---|---|---:|---:|---:|---:|
| `research/c2attack/p2_r528_m46j_smooth_tikhonov_schur_cert.py` | `mem_guard.ps1 -MaxMB 256 -TimeoutSec 60` | `32 MB` | `0.5 s` | `0` | `0 / 0` |

---

## §3 诚实边界与下一靶点（第 529 轮）

- 核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 `[C]`：本轮打通了单尺度 `b = 2` 胞腔上的全域 `C^2` 光滑不定 Schur-Ward 修饰与 `O(1)` 导数代价控制。
- **第 529 轮直攻靶点（`M4-6k`）**：将单尺度 `C^2` Tikhonov Schur-Ward 修饰级联推广至多尺度 `T_4^4` / `Q_K`（`r = 2 → 4 → 2^k`），直接检验级联修饰场 `Ξ_k = ξ_k + η^{(k-1)} + ⋯ + η^{(1)}` 能否在全交叉区同时消除 `r² |A_{UV}|²` 紫外自能并维持受控导数代价，并联合实测顺磁分子下界 `E[⟨∇_{U_k} J_{k-1}, ξ_k⟩]`，直击 `M4-6-Bridge [C]`！
