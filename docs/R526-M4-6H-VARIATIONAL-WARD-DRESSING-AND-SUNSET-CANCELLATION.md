> goal `2B-B` · 第 526 轮 · 2026-12-07
> 状态: `[T]`（`p2_r526_m46h_ward_dressing_cert.py` `EXIT=0, 29 MB, 0.3s, 0 VIOLATIONS`；待 Lean 4 编译） · 前置: `docs/R525-M4-6G-BOCHNER-WITTEN-LINEAR-BETA-STEIN-AND-QUAD-K.md`
> 无撤回结论。

# 第 526 轮：`M4-6h` — 精确变分 Ward 修饰与日落方差 100% 抵消定理

---

## §1 核心突破：变分 Ward 修饰恒等式（`M4-6h [T]`）

针对 `M4-6e-3 / M4-6g` 标定的裸分母蝌蚪-日落抵消问题，对任意 `ℱ_{k-1}`-可测粗化检验场 `ξ_k` 与任意细尺度修饰场 `η_{\mathrm{fine}}`（仅作用于 `ℱ_{k-1}` 中已积分掉的细连键 `U_{\mathrm{fine}}`），由细模分部积分精确归零 `E[D_{\mathrm{fine}}^* η_{\mathrm{fine}} | ℱ_{k-1}] ≡ 0`，得：

1. **零损耗精确变分 Ward 恒等式**：
   $$\mathbb{E}_{\mu_{k-1}}\!\big[(\mathcal{D}_k^* \xi_k)^2\big] \;=\; \inf_{\eta_{\mathrm{fine}}} \mathbb{E}_{\mu_0}\!\Big[\big(\mathcal{D}_0^* (\xi_k + \eta_{\mathrm{fine}})\big)^2\Big],$$
   其中任意 `η_{\mathrm{fine}}` 均给出正交分解 `E_{D_0,\mathrm{dr}} = E_{D_k} + E_{\mathrm{res}} \ge E_{D_k}`；取 `η_{\mathrm{fine}} = 0` 退化为 `M4-6e-2/6g` 未修饰上界；而求解精确 Ward 方程 `D_{\mathrm{fine}}^* η_{\mathrm{fine}}^* = -(D_0^* ξ_k - D_k^* ξ_k)` 时 `E_{\mathrm{res}} = 0`，实现 **`100%` 精确日落方差抵消**。
2. **精确核验（`p2_r526_m46h_ward_dressing_cert.py`, `29 MB, 0.3s, EXIT=0`）**：
   - 在精确非高斯 `2`-连键模型上，仅单行经典 Schur 补修饰 `η_{\mathrm{harm}} = ξ/2` 即在 `β = 0.7 / 2.0 / 7.0 / 15.0` 分别抵消 **`55.7% / 79.8% / 98.9% / 99.8%`** 的日落方差间隙，而精确 Ward 解 `η_*` 达到 **`100.000%`（误差 `0.0e+00..1.5e-13`）**；
   - 在 `2⁴` 胞腔 `K_{2,2,2,2}` 上，`10` 组随机纯梯度边界模式经 Schur 修饰后从 `1.000000` 精确抵消至 `8.29e-17`（`100.000%` 精确 Ward 抵消）。

---

## §2 工具执行核验（`AGENTS.md §1`）

| 脚本 | 命令 | 峰值内存 | 耗时 | 退出码 | 违例 / `TOOL-FAIL` |
|---|---|---:|---:|---:|---:|
| `research/c2attack/p2_r526_m46h_ward_dressing_cert.py` | `mem_guard.ps1 -MaxMB 256 -TimeoutSec 60` | `29 MB` | `0.3 s` | `0` | `0 / 0` |
| `research/c2attack/p2_r526_obs2_31_ir_jump_design.py` | `mem_guard.ps1 -MaxMB 256 -TimeoutSec 60` | `<1 MB` | `0.3 s` | `0` | `0 / 0` |
