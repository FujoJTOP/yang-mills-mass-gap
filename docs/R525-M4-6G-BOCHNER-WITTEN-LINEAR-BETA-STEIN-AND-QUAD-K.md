> goal `2B-B` · 第 525 轮 · 2026-12-07
> 状态: `[T]`（`p2_r525_m46g_bochner_cert.py` `EXIT=0, 0.03s, 0 VIOLATIONS`；待 Lean 4 编译） · 前置: `docs/R524-M4-6-MASTER-CONSOLIDATION-AND-2BB-REDUCTION.md`
> 无撤回结论。

# 第 525 轮：`M4-6g` — 黎曼 Bochner–Witten 恒等式 + `M4-6c-4` 线性-`β_0` 全尺度 Stein 分母塌缩与二次矛盾尺度 `K > β_0² / (c_0 β_{IR})`

---

## §1 本轮核心定理（`M4-6g [T]`）

1. **精确 `SU(2) = S³` 黎曼 Bochner–Witten 恒等式（`Ric_{S³} = +2 I_3`）**：
   对任意光滑向量场 `ξ` 与 Gibbs 测度 `dμ ∝ e^{-S} dU`：
   $$\mathbb{E}_{\mu}\!\big[(\mathcal{D}^* \xi)^2\big] = \mathbb{E}_{\mu}\!\Big[\operatorname{Tr}\!\big((\nabla^{\mathrm{LC}} \xi)^2\big) + \langle \xi, (\operatorname{Hess}^{\mathrm{LC}} S + 2 I)\xi \rangle\Big] \;\le\; \mathbb{E}_{\mu}\!\Big[\|\nabla^{\mathrm{LC}} \xi\|_{\mathrm{HS}}^2 + \langle \xi, (\operatorname{Hess}^{\mathrm{LC}} S + 2 I)\xi \rangle\Big].$$
   在 `β = 0.7, 2.0, 7.0, 15.0` 的 `S³` 精确积分上误差 `≤ 2.94e-12`（`β = 0.7` 为 `9.24e-14`），`100` 组随机矩阵验证 `Tr(M²) ≤ ‖M‖_F²` 零违例。

2. **Bochner + `M4-6c-4` 线性-`β_0` 全尺度 Stein 分母塌缩（消除 `∇ S_{k-1}`）**：
   将 `M4-6c-4`（`Hess_{U_k} S_{k-1} ⪯ E[Hess_{U_k} S_0 | ℱ_{k-1}]`）直接代入 Bochner–Witten 恒等式，**彻底消去 `∇ S_{k-1}`**，使全尺度 Stein 分母上界从 `M4-6e-2` 的 `O(β_0²)` 降至 **`O(β_0)`**：
   - 在精确 `S_1` vs `S_0` 积分上，`Bochner(S_0)` 较 `M4-6e-2` 严格收紧 **`2.02×..3.18×`**（`β = 0.7..15.0`）；
   - 将 `M4-6e` 的有限矛盾尺度从立方 `K > β_0³ / (c_0 β_{IR}²)` 降至**二次 `K > β_0² / (c_0 β_{IR})`**，在 `β_0 = 7.0, β_{IR} = 0.7218` 处将矛盾尺度压缩 **`9.68×`**（`2797 → 289` 个二进尺度！）。

---

## §2 工具执行核验（`AGENTS.md §1`）

| 脚本 | 命令 | 峰值内存 | 耗时 | 退出码 | 违例 / `TOOL-FAIL` |
|---|---|---:|---:|---:|---:|
| `research/c2attack/p2_r525_m46g_bochner_cert.py` | `mem_guard.ps1 -MaxMB 256 -TimeoutSec 60` | `<1 MB` | `0.2 s` | `0` | `0 / 0` |
| `research/c2attack/p2_r525_a0a1_mu1_exact_reach_test.py` | `mem_guard.ps1 -MaxMB 512 -TimeoutSec 120` | `44 MB` | `2.4 s` | `0` | `0 / 0` |
